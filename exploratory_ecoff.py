"""EXPLORATORY analysis, specified after the primary results were known.
(1) Measure: % non-wild-type (NWT; MIC above the EUCAST ECOFF) beside % resistant (R; MIC >= 4 mg/L).
(2) Detector: binomial likelihood-ratio (LR) change detection on isolate counts. p-values come from simulation
    under no change with between-year overdispersion rho; alpha = 0.05 is split equally over the yearly looks.
    After an alarm, monitoring restarts at the change point.
(3) False alarms of the primary and exploratory procedures in simulated series with no trend.
Usage: python3 exploratory_ecoff.py <data.csv> <output_dir> [n_boot] [n_sim]"""
import sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np, pandas as pd
from scipy.optimize import minimize_scalar
from scipy.stats import betabinom
import amr_ews as m

# EUCAST ECOFFs, mg/L (mic.eucast.org, accessed 25 December 2026)
ECOFF = {("Escherichia coli", "Imipenem"): .5, ("Escherichia coli", "Meropenem"): .06,
         ("Klebsiella pneumoniae", "Imipenem"): 1., ("Klebsiella pneumoniae", "Meropenem"): .125}
Y = list(range(m.YEARS[0], m.YEARS[1] + 1)); HIST, ALPHA = 5, .05
RHO = .005                                   # near the upper 95% limit estimated from series without a rise
RHO_GRID = (0, .0025, .005, .01, .02)
RISING = [("Klebsiella pneumoniae", a, "South Africa") for a in ("Imipenem", "Meropenem")]


def table(df, key):
    return m.count_table(df[(df.pathogen == key[0]) & (df.antimicrobial == key[1]) & (df.country == key[2])], key[1])

def is_hit(cols, key, meas):
    c = np.asarray(cols, float)
    return c > ECOFF[key[:2]] + 1e-9 if meas == "NWT" else c >= m.R_BREAKPOINT

def loglik(x, n):
    p = np.clip(x / n, 1e-12, 1 - 1e-12)
    return x * np.log(p) + (n - x) * np.log1p(-p)

def glr(X, n):
    """Largest LR statistic for one upward change, over every possible position; and that position."""
    X = np.atleast_2d(X); cx, cn = np.cumsum(X, 1), np.cumsum(n); T, N = cx[:, -1:], cn[-1]
    a, na = cx[:, :-1], cn[:-1]; b, nb = T - a, N - na
    s = np.where(b / nb > a / na, 2 * (loglik(a, na) + loglik(b, nb) - loglik(T, N)), 0)
    return s.max(1), s.argmax(1) + 1

def lr_alarms(x, n, rho, rng, B=20000):
    out, start = [], 0; looks = len(x) - HIST + 1
    for t in range(HIST, len(x) + 1):
        if t - start < 2: continue
        X, N = x[start:t], n[start:t]; s, k = glr(X, N)
        if s[0] <= 0: continue
        p0 = X.sum() / N.sum()
        P = p0 if rho == 0 else rng.beta(p0 * (1 / rho - 1), (1 - p0) * (1 / rho - 1), size=(B, len(N)))
        p = (1 + (glr(rng.binomial(N, P, size=(B, len(N))), N)[0] >= s[0] - 1e-9).sum()) / (B + 1)
        if p < ALPHA / looks:
            out.append({"alarm_year": Y[t - 1], "cp_year": Y[start + k[0]], "p": p}); start += k[0]
    return out

def estimate_rho(tabs, meas):
    """Common beta-binomial overdispersion, each series with its own mean; excludes the rising series and
    Israel K. pneumoniae 2012 (tail of the earlier outbreak)."""
    def nll(rho):
        tot = 0
        for key, t in tabs.items():
            if key in RISING: continue
            x, n = t.loc[:, is_hit(t.columns, key, meas)].sum(axis=1).values, t.sum(axis=1).values
            if key[0][0] == "K": x, n = x[1:], n[1:]
            f = lambda q: -betabinom.logpmf(x, n, np.exp(q) * (1 / rho - 1), (1 - np.exp(q)) * (1 / rho - 1)).sum()
            tot += minimize_scalar(f, bounds=(-9, -1), method="bounded").fun
        return tot
    g = np.r_[1e-5, np.arange(.0005, .03, .0005)]; v = np.array([nll(r) for r in g]); k = g[v <= v.min() + 1.92]
    return {"measure": meas, "rho": g[v.argmin()], "lo": k.min(), "hi": k.max()}

def boot_one(a):
    tabs, seed = a; rng = np.random.default_rng([m.SEED, 1, seed]); out = []
    for key in RISING:
        t = tabs[key]; s = np.array([rng.multinomial(r.sum(), r / r.sum()) for r in t.values]); n = s.sum(1)
        for meas in ("NWT", "R"):
            al = lr_alarms(s[:, is_hit(t.columns, key, meas)].sum(1), n, RHO, rng, 4000)
            out.append({"rep": seed, "drug": key[1], "measure": meas, "first": al[0]["alarm_year"] if al else np.nan})
    return out

def sim_one(a):
    """One no-trend dataset per series: a constant MIC distribution with between-year overdispersion rho."""
    tabs, rho, seed = a; rng = np.random.default_rng([m.SEED, 2, int(rho * 1e5), seed]); out = []
    for key, t in tabs.items():
        base = t.loc[:2015] if key in RISING else t                   # rising series: distribution before the rise
        q = base.sum().values / base.values.sum(); n = t.sum(axis=1).values; pos = q > 0
        P = np.tile(q, (len(n), 1))
        if rho: P[:, pos] = rng.dirichlet(q[pos] * (1 / rho - 1), size=len(n))
        s = pd.DataFrame([rng.multinomial(a_, b_) for a_, b_ in zip(n, P)], index=t.index, columns=t.columns)
        r = {f"primary_{f}": bool(m.prospective_alarms(s, f, m.PRIMARY_CONFIG, rng)) for f in ("P75", "P90", "R")}
        for meas in ("NWT", "R"):
            r[f"LR_{meas}"] = bool(lr_alarms(s.values[:, is_hit(t.columns, key, meas)].sum(1), n, RHO, rng, 4000))
        out.append({"true_rho": rho, "series": m.short(key), "rep": seed, **r})
    return out


if __name__ == "__main__":
    out = sys.argv[2]; NB = int(sys.argv[3]) if len(sys.argv) > 3 else 200; NS = int(sys.argv[4]) if len(sys.argv) > 4 else 300
    df = m.load(sys.argv[1]); tabs = {k: table(df, k) for k in m.combos()}
    pd.DataFrame([{"series": m.short(k), "year": y, "isolates": int(t.loc[y].sum()),
                   **{f"pct_{q}": 100 * t.loc[y, is_hit(t.columns, k, q)].sum() / t.loc[y].sum() for q in ("NWT", "R")}}
                  for k, t in tabs.items() for y in t.index]).to_csv(f"{out}/exploratory_series.csv", index=False)
    pd.DataFrame([estimate_rho(tabs, q) for q in ("NWT", "R")]).to_csv(f"{out}/exploratory_overdispersion.csv", index=False)
    perf, alarms = [], []
    for rho in RHO_GRID:
        for meas in ("NWT", "R"):
            rng = np.random.default_rng(m.SEED); ev_all, st_all, neg, tn = [], [], 0, 0
            for key, t in tabs.items():
                r = m.resistance_rate(t); ev = m.milestone_events(r)
                al = lr_alarms(t.loc[:, is_hit(t.columns, key, meas)].sum(axis=1).values, t.sum(axis=1).values, rho, rng, 100000)
                e, s, g, c = m.evaluate(al, ev, Y, m.at_risk_years(r, ev, "milestone"), m.WINDOWS["predictive"], HIST)
                ev_all += e; st_all += s; neg += g; tn += c
                alarms += [{"rho": rho, "measure": meas, "series": m.short(key), **z} for z in al]
            hit = [z["lead"] for z in ev_all if z["detected"]]; se = m.clopper_pearson(len(hit), len(ev_all)); sp = m.clopper_pearson(tn, neg)
            perf.append({"rho": rho, "measure": meas, "detected": len(hit), "events": len(ev_all), "sens": se[0], "sens_lo": se[1], "sens_hi": se[2],
                         "tn_years": tn, "neg_years": neg, "spec_lo": sp[1], "false_alarms": sum(z["status"] == "FP" for z in st_all), "median_lead": np.median(hit)})
    pd.DataFrame(perf).to_csv(f"{out}/exploratory_performance.csv", index=False)
    pd.DataFrame(alarms).to_csv(f"{out}/exploratory_alarms.csv", index=False)
    with ProcessPoolExecutor() as ex:
        B = pd.DataFrame(sum(ex.map(boot_one, [(tabs, i) for i in range(NB)]), []))
        S = pd.DataFrame(sum(ex.map(sim_one, [(tabs, r, i) for r in (0, .005, .01) for i in range(NS)], chunksize=5), []))
    B.to_csv(f"{out}/exploratory_bootstrap.csv", index=False)
    S.groupby(["true_rho", "series"]).mean(numeric_only=True).drop(columns="rep").reset_index().to_csv(f"{out}/exploratory_false_alarms.csv", index=False)
    print(pd.DataFrame(perf).to_string()); print(pd.DataFrame(alarms).query("rho==@RHO").to_string())
    w = B.pivot_table(index=["drug", "rep"], columns="measure", values="first", dropna=False).fillna(9999)
    print(w.assign(earlier=w.NWT < w.R, same=w.NWT == w.R, later=w.NWT > w.R, n17=w.NWT <= 2017, r17=w.R <= 2017).groupby("drug").mean())
    print(S.drop(columns=["rep", "series"]).groupby("true_rho").mean().round(3).to_string())
    print(pd.read_csv(f"{out}/exploratory_overdispersion.csv")); print(S.groupby(["true_rho", "series"]).mean(numeric_only=True).round(2).to_string())
