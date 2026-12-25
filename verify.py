"""Independent checks of the revised analysis.
Usage: python3 verify.py <data.csv> <output_dir>"""
import sys, itertools, numpy as np, pandas as pd, ruptures as rpt
from dataclasses import replace
from scipy import stats
import amr_ews as m
data, out = sys.argv[1], sys.argv[2]
raw = pd.read_csv(data); raw = raw[raw.year.between(2012, 2023)]
df = m.load(data)
ok = True
def check(name, cond):
    global ok; ok &= bool(cond); print(("OK  " if cond else "FAIL"), name)

# 1. software default that produced the v1 dates
x = np.r_[np.zeros(7), np.ones(5)].reshape(-1, 1)
check("ruptures default jump=5 reports a true break at index 7 as 5; jump=1 reports 7",
      rpt.Pelt(model="rbf").fit(x).predict(pen=1)[0] == 5 and rpt.Pelt(model="rbf", jump=1).fit(x).predict(pen=1)[0] == 7)

# 2. % resistant from isolate-level expansion
S = pd.read_csv(f"{out}/feature_series.csv")
worst = 0
for (p, a, c), g in raw.groupby(["pathogen", "antimicrobial", "country"]):
    name = m.short((p, a, c))
    for y, gy in g.groupby("year"):
        r = 100 * np.mean(np.repeat(gy.mic_value_mg_per_L.values, gy.isolate_count_absolute.values) >= 4)
        worst = max(worst, abs(r - S[(S.combination == name) & (S.feature == "R") & (S.year == y)].value.iloc[0]))
check(f"% resistant equals isolate-level share (max diff {worst:.1e})", worst < 1e-9)

# 3. step percentiles = numpy inverted CDF on censored isolate values
worst = 0
for (p, a, c), g in raw.groupby(["pathogen", "antimicrobial", "country"]):
    name = m.short((p, a, c))
    for y, gy in g.groupby("year"):
        iso = np.clip(np.repeat(gy.mic_value_mg_per_L.values, gy.isolate_count_absolute.values), *m.HARMONISE[a])
        for f in ("P75", "P90"):
            v = S[(S.combination == name) & (S.feature == f) & (S["quantile"] == "step") & (S.year == y)].value.iloc[0]
            worst = max(worst, abs(np.log2(np.percentile(iso, int(f[1:]), method="inverted_cdf")) - np.log2(v)))
check(f"step percentiles equal numpy inverted-CDF (max log2 diff {worst:.1e})", worst < 1e-9)

# 4. interpolated percentile vs Monte Carlo isolates spread uniformly in their dilution interval
rng = np.random.default_rng(7); worst = 0
log2mic = np.log2([0.12, 0.25, 0.5, 1, 2, 4, 8])
for _ in range(20):
    counts = rng.integers(0, 40, size=7); counts[0] += 1
    iso = np.concatenate([np.full(counts[0], log2mic[0])] +
                         [rng.uniform(l - 1, l, size=k * 400) for l, k in zip(log2mic[1:], counts[1:])])
    w = np.r_[np.full(counts[0], 400.0), np.ones(len(iso) - counts[0])]
    srt = np.argsort(iso); cw = np.cumsum(w[srt]) / w.sum()
    for p in (75, 90):
        mc = iso[srt][np.searchsorted(cw, p / 100)]
        worst = max(worst, abs(mc - m.feature_values(counts, log2mic, f"P{p}")[0]))
check(f"interpolated percentile matches Monte Carlo (max diff {worst:.3f} log2)", worst < 0.02)

# 5. exact permutation p-value vs brute force with an independent statistic
def stat(v):
    n = len(v); best = 0
    for k in range(2, n - 1):
        d = np.mean(v[k:]) - np.mean(v[:k])
        if d > 0: best = max(best, k * (n - k) / n * d * d)
    return best
v = np.array([0.1, 0.0, 0.3, 0.9, 1.1, 1.0])
bf = np.mean([stat(np.array(q)) >= stat(v) - 1e-12 for q in itertools.permutations(v)])
check(f"exact permutation p ({m.perm_p(v, rng):.4f}) equals brute force ({bf:.4f})", abs(m.perm_p(v, rng) - bf) < 1e-12)

# 6. milestone events
E = pd.read_csv(f"{out}/emergence_events.csv"); E = E[E.definition == "milestone"]
check("milestones: imipenem 2017/2019/2020, meropenem 2017/2018/2021 (K. pneumoniae-South Africa only)",
      len(E) == 6 and sorted(E[E.combination.str.contains("Imipenem")].year) == [2017, 2019, 2020]
      and sorted(E[E.combination.str.contains("Meropenem")].year) == [2017, 2018, 2021])

# 7. no look-ahead: deleting all later years reproduces every alarm
AL = pd.read_csv(f"{out}/primary_alarms.csv"); cfg = m.PRIMARY_CONFIG; bad = 0
for r in AL.itertuples():
    key = next(k for k in m.combos() if m.short(k) == r.combination)
    g = df[(df.pathogen == key[0]) & (df.antimicrobial == key[1]) & (df.country == key[2])]
    t = m.count_table(g, key[1])
    full = m.prospective_alarms(t, r.feature, cfg, np.random.default_rng(3))
    trunc = m.prospective_alarms(t.loc[:r.alarm_year], r.feature, cfg, np.random.default_rng(3))
    bad += sorted(a["alarm_year"] for a in full if a["alarm_year"] <= r.alarm_year) != sorted(a["alarm_year"] for a in trunc)
check(f"all {len(AL)} alarms reproduced from data truncated at the alarm year", bad == 0)

# 8. multiverse integrity and primary consistency
MV = pd.read_csv(f"{out}/multiverse_performance.csv"); P = pd.read_csv(f"{out}/primary_performance.csv")
check("multiverse has 96 specifications", MV.spec_id.nunique() == 96)
a = MV[MV.is_primary].set_index(["feature", "window"])[["detected", "tn_years", "alarms_fp"]].sort_index()
b = P[P.feature.isin(["P75", "P90", "R"])].set_index(["feature", "window"])[["detected", "tn_years", "alarms_fp"]].sort_index()
check("primary row of multiverse equals primary analysis", a.equals(b))

# 9. Clopper-Pearson
r = P[(P.feature == "P90") & (P.window == "predictive")].iloc[0]
check(f"P90 predictive {r.detected}/{r.events}: CI lower {r.sens_lo:.3f} = beta quantile",
      abs(r.sens_lo - stats.beta.ppf(0.025, r.detected, r.events - r.detected + 1)) < 1e-9)
print("ALL PASSED" if ok else "SOME CHECKS FAILED")
