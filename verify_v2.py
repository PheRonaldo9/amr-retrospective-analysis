"""Independent checks of the all-country results against the raw isolates. Usage: python3 verify_v2.py <isolate file> <counts dir> <out dir>"""
import sys, numpy as np, pandas as pd, build_data as b, analysis_v2 as z, exploratory_ecoff as ex
raw, src, out = sys.argv[1:4]; ok = True
def check(n, c, extra=""):
    global ok; ok &= bool(c); print("PASS" if c else "FAIL", n, extra)
Y, A, M, S, P, T = (pd.read_csv(f"{out}/{n}.csv") for n in ("yearly", "alarms", "milestones", "series", "performance", "tiers"))
# 1. yearly percentages straight from isolates, text MICs parsed separately
d = b.load(raw); d = d[d.Study != "TEST"]; k = ["Country", "Species", "drug", "Year"]
l = d.melt(id_vars=["Country", "Species", "Year"], value_vars=b.DRUGS, var_name="drug", value_name="m"); l = l[l.m != ""]
num = l.m.str.lstrip("<>=").astype(float); eco = [ex.ECOFF[s, a] for s, a in zip(l.Species, l.drug)]
l["R"] = (num >= 4); l["N"] = (num > np.array(eco) + 1e-9); g = l.groupby(k).agg(n=("R", "size"), R=("R", "mean"), N=("N", "mean"))
j = Y.set_index(["country", "species", "drug", "year"]).join(g.rename_axis(["country", "species", "drug", "year"]), rsuffix="_raw")
check("yearly isolates, %R and %non-wild-type equal the raw isolates", (j.n == j.n_raw).all() and np.allclose(j.pct_R, 100 * j.R) and np.allclose(j.pct_NWT, 100 * j.N), f"{len(j)} series-years")
# 2. milestones by brute force
bad = 0
for key, q in Y.groupby(["country", "species", "drug"]):
    r = q.sort_values("year"); v, y = r.pct_R.values, r.year.values; e = {t: next((int(y[i]) for i in range(1, len(v)) if v[i - 1] < t <= v[i] and (i == len(v) - 1 or v[i + 1] >= t)), None) for t in (5, 10, 20) if v[0] < t}
    e = {t: w for t, w in e.items() if w}; m_ = M[(M.country == key[0]) & (M.species == key[1]) & (M.drug == key[2]) & (M.method == "P90")]; bad += e != dict(zip(m_.threshold.astype(int), m_.event_year))
check("milestones reproduced", bad == 0)
# 3. detection flags and pooled counts
mm = M.merge(A.groupby(["country", "species", "drug", "method"]).alarm_year.apply(list).rename("al").reset_index(), how="left"); hit = [isinstance(a, list) and any(1 <= e - x <= 3 for x in a) for a, e in zip(mm.al, mm.event_year)]
check("detection flags reproduced", (np.array(hit) == mm.detected.values).all()); p = P[P.subset == "Tier 1"].set_index("method"); q = mm[(mm.tier == 1) & mm.assessable]
check("pooled detections and false alarms", all(q[q.method == k_].detected.sum() == p.loc[k_, "detected"] and ((A.tier == 1) & (A.method == k_) & (A.status == "FP")).sum() == p.loc[k_, "false_alarms"] for k_ in p.index))
# 4. no use of future data: overwrite everything after each alarm year, alarm must survive
Z = z.series(pd.read_csv(f"{src}/atlas_counts_main.csv")); rng = np.random.default_rng(1); n = miss = border = 0; a1 = A[A.tier == 1]
for r in a1.sample(min(120, len(a1)), random_state=1).itertuples():
    key = (r.species, r.drug, r.country); t = Z[key][0].copy(); late = t.index > r.alarm_year
    t.loc[late] = np.array([rng.multinomial(int(x), np.ones(t.shape[1]) / t.shape[1]) for x in t[late].sum(axis=1)]).reshape(-1, t.shape[1])
    n += 1
    if r.alarm_year not in [w["alarm_year"] for w in z.alarms(t, key, r.method, z.rng_for(key, list(z.METH).index(r.method)))]:
        # p-values are simulated: a borderline alarm must come and go equally often with the original and the altered later years
        f = [np.mean([r.alarm_year in [w["alarm_year"] for w in z.alarms(x, key, r.method, np.random.default_rng(s_))] for s_ in range(40)]) for x in (Z[key][0], t)]
        border += 1; miss += not (.045 < r.p < .055 and abs(f[0] - f[1]) < .3); print("     borderline:", r.country, r.species, r.drug, r.method, r.alarm_year, f"p={r.p:.4f}; raised in {f[0]:.0%} of runs with original and {f[1]:.0%} with altered later years")
check("alarms do not depend on later years", miss == 0, f"{n - border}/{n} identical, {border} borderline")
check("tiers", (T.tier == T.run_years.map(z.tier)).all() and (T[T.tier == 1].run_years >= 10).all()); print("ALL PASSED" if ok else "FAILED"); sys.exit(not ok)
