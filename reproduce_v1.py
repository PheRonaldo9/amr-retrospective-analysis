"""Usage: reproduce_v1.py <data.csv> [jump]
Reproduce the v1 manuscript analysis as described in its Methods
(RBF-PELT, penalty grid [0.5,1,2,3,5] -> smallest giving <=2 CPs, log2 MIC,
cumulative-percent percentiles, years with <3 MIC rows dropped, isolate-weighted
resistance). Used only to document what the revised analysis changes."""
import sys, numpy as np, pandas as pd, ruptures as rpt
JUMP = int(sys.argv[2]) if len(sys.argv) > 2 else 5  # ruptures default
df = pd.read_csv(sys.argv[1]); df = df[df.year.between(2012, 2023)]
PCT = [75, 85, 90, 95, 97]
def pct(g, p):
    g = g.sort_values('mic_value_mg_per_L')
    i = min(np.searchsorted(g.isolate_count_cumulative.values, p), len(g) - 1)
    return np.log2(g.mic_value_mg_per_L.values[i])
def events(rates):
    ys = sorted(rates); ev = []
    for a, b in zip(ys, ys[1:]):
        pr, cr = rates[a], rates[b]
        if (pr < 5 <= cr) or (cr - pr >= 10) or (pr < 20 <= cr): ev.append(b)
    return ev
def score(cps, ev, lo, hi):
    tp_ev = [e for e in ev if any(lo <= e - c <= hi for c in cps)]
    tp_cp = [c for c in cps if any(lo <= e - c <= hi for e in ev)]
    prec = len(tp_cp) / len(cps) if cps else 0; rec = len(tp_ev) / len(ev) if ev else 0
    return prec, rec, (2 * prec * rec / (prec + rec) if prec + rec else 0)
for key, g in df.groupby(['pathogen', 'antimicrobial', 'country']):
    rates = {y: gy.loc[gy.clsi_breakpoint_classification == 'Resistant', 'isolate_count_absolute'].sum()
             / gy.isolate_count_absolute.sum() * 100 for y, gy in g.groupby('year')}
    ev = events(rates)
    keep = [y for y, gy in g.groupby('year') if len(gy) >= 3]
    feats = {f'P{p}': [pct(g[g.year == y], p) for y in keep] for p in PCT}
    feats['gmean'] = [np.average(np.log2(g[g.year == y].mic_value_mg_per_L), weights=g[g.year == y].isolate_count_absolute) for y in keep]
    print(key, 'n_years', len(keep), 'events', ev)
    for f, s in feats.items():
        s = np.array(s)
        for pen in [0.5, 1, 2, 3, 5]:
            cps = rpt.Pelt(model="rbf", jump=JUMP).fit(s.reshape(-1, 1)).predict(pen=pen)[:-1]
            if len(cps) <= 2: break
        yrs = [keep[c] for c in cps]
        print(f'   {f:6s} pen={pen} cps={yrs} pred={score(yrs, ev, 1, 3)} comb={score(yrs, ev, 0, 3)}')
