"""All-country analysis from the single isolate-level source. Usage: python3 analysis_v2.py <counts dir> <out dir> [part ...]
Parts: main spec boot sim (default all). Detector settings are those of amr_ews.py and exploratory_ecoff.py, unchanged."""
import sys, zlib, itertools
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
import numpy as np, pandas as pd
from scipy import stats
import amr_ews as m, exploratory_ecoff as ex

DEV = ("Israel", "South Africa"); HIST = 5; W = (1, 3); RHO = ex.RHO; NBOOT = 2000
METH = {"P75": ("P75", "PELT"), "P90": ("P90", "PELT"), "R": ("R", "PELT"), "NWT_LR": ("NWT", "LR"), "R_LR": ("R", "LR")}

def longest_run(y):
    best, cur = [], []
    for v in sorted(y):
        cur = cur + [v] if cur and v == cur[-1] + 1 else [v]
        if len(cur) >= len(best): best = cur
    return best
def tier(n): return 1 if n >= 10 else 2 if n >= 6 else 3 if n else 4

def series(c):
    """{(species, drug, country): (yearly MIC table over the longest usable run, tier)}; harmonised unless raw=True."""
    out = {}
    for (co, sp, a), g in c.groupby(["country", "pathogen", "antimicrobial"]):
        n = g.groupby("year").isolate_count_absolute.sum(); run = longest_run(n.index[n >= m.MIN_ISOLATES])
        piv = lambda x: x.pivot_table(index="year", columns="mic", values="isolate_count_absolute", aggfunc="sum", fill_value=0).sort_index(axis=1)
        h = piv(g.assign(mic=g.mic_value_mg_per_L.clip(*m.HARMONISE[a]))); r = piv(g.assign(mic=g.mic_value_mg_per_L))
        out[sp, a, co] = (h.loc[run], r.loc[run], tier(len(run)), int(n.sum()), len(n))
    return out
def rng_for(key, *s): return np.random.default_rng([m.SEED, zlib.crc32("|".join(key).encode()), *s])
def lr(x, n, years, rng, B):
    ex.Y = list(years); return ex.lr_alarms(x, n, RHO, rng, B)
def alarms(t, key, meth, rng, B=20000, cfg=m.PRIMARY_CONFIG):
    f, det = METH[meth]
    if det == "PELT": return m.prospective_alarms(t, f, cfg, rng)
    return lr(t.loc[:, ex.is_hit(t.columns, key, f)].sum(axis=1).values, t.sum(axis=1).values, t.index, rng, B)
def truth(t, scheme="milestone"):
    r = m.resistance_rate(t); ev = m.milestone_events(r) if scheme == "milestone" else m.v1_events(r)
    return r, ev, m.at_risk_years(r, ev, scheme)
def score(al, ev, risk, t, hist=HIST, window=W):
    return m.evaluate(al, ev, list(t.index), risk, window, hist, last_year=t.index[-1])

def one(a):
    key, t, raw, tr = a; r, ev, risk = truth(t); M, A, S = [], [], []
    base = {"country": key[2], "species": key[0], "drug": key[1], "tier": tr}
    for i, k in enumerate(METH):
        al = alarms(t, key, k, rng_for(key, i)); e, s, neg, tn = score(al, ev, risk, t)
        st = {q["alarm_year"]: q["status"] for q in s}
        M += [{**base, "method": k, "threshold": v["threshold"], **q} for v, q in zip(ev, e)]
        A += [{**base, "method": k, "alarm_year": q["alarm_year"], "cp_year": q["cp_year"], "p": q.get("p", q.get("gate_p")), "status": st[q["alarm_year"]]} for q in al]
        S.append({**base, "method": k, "years": len(t), "neg_years": neg, "tn": tn, "fp": sum(q["status"] == "FP" for q in s)})
    x = np.log2(t.columns.values.astype(float)); f = lambda p: 2 ** m.feature_values(t.values, x, p)
    Y = pd.DataFrame({**base, "year": t.index, "n": t.sum(axis=1).values, "pct_R": r.values, "P75": f("P75"), "P90": f("P90"),
                      "pct_NWT": 100 * (t.loc[:, ex.is_hit(t.columns, key, "NWT")].sum(axis=1) / t.sum(axis=1)).values})
    return M, A, S, Y

def performance(M, S, rng, nb=NBOOT):
    """Pooled sensitivity, specificity and false alarms; 95% intervals resample countries."""
    C = sorted(S.country.unique()); ix = rng.integers(0, len(C), (nb, len(C))); out = []
    for k in METH:
        a = M[(M.method == k) & M.assessable.astype(bool)]; s = S[S.method == k]
        col = lambda g, c: g.groupby("country")[c].sum().reindex(C, fill_value=0).values.astype(float)
        n = a.groupby("country").size().reindex(C, fill_value=0).values.astype(float); d = col(a, "detected") if len(a) else n
        neg, tn, fp = (col(s, c) for c in ("neg_years", "tn", "fp"))
        q = lambda x, y: np.nanpercentile(np.where(y[ix].sum(1) > 0, x[ix].sum(1) / np.maximum(y[ix].sum(1), 1), np.nan), [2.5, 97.5]) * 100
        dv = lambda x, y: 100 * x.sum() / y.sum() if y.sum() else np.nan
        out.append({"method": k, "series": s.shape[0], "countries": len(C), "milestones": int(n.sum()), "detected": int(d.sum()), "sens": dv(d, n), **dict(zip(("sens_lo", "sens_hi"), q(d, n))),
                    "neg_years": int(neg.sum()), "false_alarms": int(fp.sum()), "fa100": dv(fp, neg), **dict(zip(("fa_lo", "fa_hi"), q(fp, neg))), "spec": dv(tn, neg), **dict(zip(("spec_lo", "spec_hi"), q(tn, neg))),
                    "median_lead": a.loc[a.detected.astype(bool), "lead"].median()})
    return pd.DataFrame(out)

def paired(M, S, a, b, rng, nb=NBOOT):
    M = M[M.assessable.astype(bool)]; C = sorted(S.country.unique()); ix = rng.integers(0, len(C), (nb, len(C)))
    P = M.pivot_table(index=["country", "species", "drug", "threshold"], columns="method", values="detected", aggfunc="first").astype(bool)
    d = P.groupby("country")[[a, b]].sum(); d = (d[a] - d[b]); up, dn = int((d > 0).sum()), int((d < 0).sum())
    x, y = int((P[a] & ~P[b]).sum()), int((~P[a] & P[b]).sum()); g = lambda k, c: S[S.method == k].groupby("country")[c].sum().reindex(C).values.astype(float)
    f = g(a, "fp") - g(b, "fp"); n = g(a, "neg_years"); s = P.groupby("country")[a].sum().reindex(C, fill_value=0).values - P.groupby("country")[b].sum().reindex(C, fill_value=0).values
    e = P.groupby("country").size().reindex(C, fill_value=0).values
    ci = lambda u, v: np.nanpercentile(100 * u[ix].sum(1) / np.where(v[ix].sum(1) > 0, v[ix].sum(1), np.nan), [2.5, 97.5])
    return {"a": a, "b": b, "only_a": x, "only_b": y, "both": int((P[a] & P[b]).sum()), "mcnemar_p": stats.binomtest(x, x + y).pvalue if x + y else 1, "countries_a": up, "countries_b": dn, "tied": int((d == 0).sum()),
            "sign_p": stats.binomtest(up, up + dn).pvalue if up + dn else 1, "sens_diff": 100 * s.sum() / e.sum(), "sens_diff_lo": ci(s, e)[0], "sens_diff_hi": ci(s, e)[1],
            "fa_diff": 100 * f.sum() / n.sum(), "fa_diff_lo": ci(f, n)[0], "fa_diff_hi": ci(f, n)[1]}

SPECS = list(itertools.product(("interpolated", "step"), (True, False), (1., 2., 3.), (.05, None), ("milestone", "v1"), (4, 5)))
def spec_one(a):
    key, t, raw, tr = a; out = []
    for i, (q, h, c, g, e, hist) in enumerate(SPECS):
        cfg = replace(m.PRIMARY_CONFIG, quantile=q, harmonise=h, pen_c=c, gate_alpha=g, events=e, min_history=hist); r, ev, risk = truth(t, e); x = t if h else raw
        for k in ("P75", "P90", "R"):
            E, s, neg, tn = score(alarms(x, key, k, rng_for(key, 50, i), cfg=cfg), ev, risk, t, hist); E = [z for z in E if z["assessable"]]
            out.append({"spec": i, "gate": g is not None, "method": k, "country": key[2], "ev": len(E), "det": sum(z["detected"] for z in E), "neg": neg, "tn": tn, "fp": sum(z["status"] == "FP" for z in s)})
    return pd.DataFrame(out)
def boot_one(a):
    key, t, raw, tr, reps = a; r, ev, risk = truth(t); out = []; rng = rng_for(key, 60)
    for b in range(reps):
        s = pd.DataFrame([rng.multinomial(v.sum(), v / v.sum()) for v in t.values], index=t.index, columns=t.columns)
        for k in METH:
            E, st, neg, tn = score(alarms(s, key, k, rng, 2000), ev, risk, t); E = [z for z in E if z["assessable"]]
            out.append({"rep": b, "method": k, "ev": len(E), "det": sum(z["detected"] for z in E), "neg": neg, "fp": sum(z["status"] == "FP" for z in st)})
    return pd.DataFrame(out)
def sim_one(a):
    key, t, raw, tr, reps = a; out = []; q = t.sum().values / t.values.sum(); pos = q > 0; n = t.sum(axis=1).values
    for rho in (0, .005, .01):
        rng = rng_for(key, 70, int(rho * 1e4))
        for b in range(reps):
            P = np.tile(q, (len(n), 1))
            if rho: P[:, pos] = rng.dirichlet(q[pos] * (1 / rho - 1), size=len(n))
            s = pd.DataFrame([rng.multinomial(i, j) for i, j in zip(n, P)], index=t.index, columns=t.columns)
            out.append({"rho": rho, "species": key[0], **{k: bool(alarms(s, key, k, rng, 2000)) for k in METH}})
    return pd.DataFrame(out)

if __name__ == "__main__":
    src, out = sys.argv[1:3]; parts = sys.argv[3:] or ["main", "spec", "boot", "sim"]
    c = pd.read_csv(f"{src}/atlas_counts_main.csv"); Z = series(c); T1 = [(k, *v[:3]) for k, v in Z.items() if v[2] == 1]
    with ProcessPoolExecutor(8) as pool:
        if "main" in parts:
            def go(todo, tag):
                R = list(pool.map(one, todo)); M, A, S = (pd.DataFrame(sum((r[i] for r in R), [])) for i in range(3)); Y = pd.concat([r[3] for r in R])
                for n, x in (("milestones", M), ("alarms", A), ("series", S), ("yearly", Y)): x.to_csv(f"{out}/{tag}{n}.csv", index=False)
                return M, A, S
            pd.DataFrame([{"country": k[2], "species": k[0], "drug": k[1], "tier": v[2], "isolates": v[3], "years_with_data": v[4], "run_years": len(v[0]), "first": v[0].index.min(), "last": v[0].index.max(),
                           "isolates_in_run": int(v[0].values.sum())} for k, v in Z.items()]).to_csv(f"{out}/tiers.csv", index=False)
            M, A, S = go([(k, *v[:3]) for k, v in Z.items() if v[2] <= 2], "")
            sub = {"Tier 1": lambda x: x.tier == 1, "Tier 1, without Israel and South Africa": lambda x: (x.tier == 1) & ~x.country.isin(DEV), "Tier 1, K. pneumoniae": lambda x: (x.tier == 1) & (x.species == "Klebsiella pneumoniae"),
                   "Tier 1, E. coli": lambda x: (x.tier == 1) & (x.species == "Escherichia coli"), "Tier 1, imipenem": lambda x: (x.tier == 1) & (x.drug == "Imipenem"), "Tier 1, meropenem": lambda x: (x.tier == 1) & (x.drug == "Meropenem"),
                   "Tier 1, 5% milestones": lambda x: (x.tier == 1) & ((x.threshold == 5) if "threshold" in x else True), "Tier 2": lambda x: x.tier == 2}
            P, D = [], []
            def summarise(M, S, name, f):
                g = np.random.default_rng(m.SEED); P.append(performance(M[f(M)], S[f(S)], g).assign(subset=name))
                if M[f(M)].assessable.any(): D.extend({"subset": name, **paired(M[f(M)], S[f(S)], a, b, np.random.default_rng(m.SEED))} for a, b in (("P90", "R"), ("P75", "R"), ("NWT_LR", "R_LR")))
            for n, f in sub.items(): summarise(M, S, n, f)
            Zp = series(pd.read_csv(f"{src}/atlas_counts_all.csv")); M2, A2, S2 = go([(k, *v[:3]) for k, v in Zp.items() if v[2] == 1], "allprog_"); summarise(M2, S2, "All programmes pooled, 10+ years", lambda x: x.tier == 1)
            pd.concat(P).to_csv(f"{out}/performance.csv", index=False); pd.DataFrame(D).to_csv(f"{out}/paired.csv", index=False)
        if "spec" in parts: pd.concat(pool.map(spec_one, T1)).groupby(["spec", "gate", "method"])[["ev", "det", "neg", "tn", "fp"]].sum().reset_index().to_csv(f"{out}/specifications.csv", index=False)
        if "boot" in parts: pd.concat(pool.map(boot_one, [(*x, 100) for x in T1])).groupby(["rep", "method"])[["ev", "det", "neg", "fp"]].sum().reset_index().to_csv(f"{out}/bootstrap.csv", index=False)
        if "sim" in parts: pd.concat(pool.map(sim_one, [(*x, 40) for x in T1])).groupby(["rho", "species"]).agg(["mean", "size"]).pipe(lambda d: d.set_axis([f"{a}_{b}" for a, b in d.columns], axis=1)).reset_index().to_csv(f"{out}/simulation.csv", index=False)
