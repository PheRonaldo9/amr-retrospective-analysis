"""Independent checks of the exploratory analysis. Usage: python3 verify_exploratory.py <data.csv> <output_dir>"""
import sys, numpy as np, pandas as pd
from scipy.stats import binom
import amr_ews as m, exploratory_ecoff as x
raw = pd.read_csv(sys.argv[1]); raw = raw[raw.year.between(2012, 2023)]; out = sys.argv[2]; ok = True
def check(name, c):
    global ok; ok &= bool(c); print("OK  " if c else "FAIL", name)
S = pd.read_csv(f"{out}/exploratory_series.csv"); A = pd.read_csv(f"{out}/exploratory_alarms.csv")
worst = 0
for r in S.itertuples():
    p, a, c = next(k for k in m.combos() if m.short(k) == r.series)
    g = raw[(raw.pathogen == p) & (raw.antimicrobial == a) & (raw.country == c) & (raw.year == r.year)]
    iso = np.repeat(g.mic_value_mg_per_L.values, g.isolate_count_absolute.values)
    worst = max(worst, abs(100 * np.mean(iso > x.ECOFF[(p, a)]) - r.pct_NWT), abs(100 * np.mean(iso >= 4) - r.pct_R))
check(f"% non-wild-type and % resistant equal isolate-level shares from raw data (max diff {worst:.1e})", worst < 1e-9)
rng = np.random.default_rng(5); worst = 0
for _ in range(50):
    n = rng.integers(40, 160, 9); h = rng.binomial(n, rng.uniform(.02, .3, 9)); best = 0
    L = lambda a, b: binom.logpmf(a, b, a.sum() / b.sum()).sum()
    for k in range(1, 9):
        if h[k:].sum() / n[k:].sum() > h[:k].sum() / n[:k].sum():
            best = max(best, 2 * (L(h[:k], n[:k]) + L(h[k:], n[k:]) - L(h, n)))
    worst = max(worst, abs(best - x.glr(h, n)[0][0]))
check(f"likelihood ratio equals direct binomial calculation (max diff {worst:.1e})", worst < 1e-6)
df = m.load(sys.argv[1]); bad = 0; P = A[A.rho == x.RHO]
for r in P.itertuples():
    key = next(k for k in m.combos() if m.short(k) == r.series); t = x.table(df, key).loc[:r.alarm_year]
    al = x.lr_alarms(t.loc[:, x.is_hit(t.columns, key, r.measure)].sum(axis=1).values, t.sum(axis=1).values, x.RHO, np.random.default_rng(9), 100000) \
        if len(t) == 12 else None
    if al is None:                                   # keep the yearly alpha of the full 8-look design
        full = x.table(df, key); h = full.loc[:, x.is_hit(full.columns, key, r.measure)].sum(axis=1).values.copy(); n = full.sum(axis=1).values.copy()
        i = x.Y.index(r.alarm_year) + 1; h[i:] = 0   # overwrite the future: alarms up to this year must not change
        al = x.lr_alarms(h, n, x.RHO, np.random.default_rng(9), 100000)
    bad += r.alarm_year not in [z["alarm_year"] for z in al]
check(f"all {len(P)} alarms at rho={x.RHO} unchanged when later data are overwritten", bad == 0)
check("no exploratory alarm outside K. pneumoniae-South Africa at any rho", A.series.str.contains("K. pneumoniae").all() and A.series.str.contains("South Africa").all())
print("ALL PASSED" if ok else "SOME CHECKS FAILED")
