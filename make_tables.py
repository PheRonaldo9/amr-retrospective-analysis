"""LaTeX tables for the report, generated from output CSVs.
Usage: python3 make_tables.py <output_dir> <report_dir>"""
import sys, re, numpy as np, pandas as pd
out, rep = sys.argv[1], sys.argv[2]
it = lambda s: re.sub(r"(E\. coli|K\. pneumoniae)", r"\\textit{\1}", s).replace(" | ", " -- ")
FN = {"P75": "P75", "P90": "P90", "P95": "P95 (expl.)", "R": "\\%R (comparator)"}
def save(name, header, rows, spec):
    body = "\n".join(" & ".join(map(str, r)) + r" \\" for r in rows)
    open(f"{rep}/{name}.tex", "w").write(f"\\begin{{tabular}}{{{spec}}}\\toprule\n{header} \\\\\\midrule\n{body}\n\\bottomrule\\end{{tabular}}\n")
pv = lambda p: "$<$0.001" if p < 0.001 else f"{p:.3f}"
ci = lambda v, lo, hi: f"{100*v:.0f} ({100*lo:.0f}--{100*hi:.0f})"

D = pd.read_csv(f"{out}/dataset_summary.csv")
save("tab_dataset", r"Combination & Years & Isolates & \%R overall & \%R 2012 & \%R 2023 & Raw MIC range (mg/L)",
     [(it(r.combination), r.years, f"{r.isolates:,}", f"{r.pct_R_overall:.1f}", f"{r.pct_R_2012:.1f}", f"{r.pct_R_2023:.1f}",
       f"{r.raw_min_mic:g}--{r.raw_max_mic:g}") for r in D.itertuples()], "lrrrrrr")
E = pd.read_csv(f"{out}/emergence_events.csv"); E = E[E.definition == "milestone"]
save("tab_events", r"Combination & Milestone & Year & \%R previous year & \%R that year",
     [(it(r.combination), f"{r.threshold:.0f}\\%", r.year, f"{r.prev:.1f}", f"{r.rate:.1f}") for r in E.itertuples()], "llrrr")

R = pd.read_csv(f"{out}/retrospective_change_points.csv")
rows = []
for (comb, f), g in R.groupby(["combination", "feature"], sort=False):
    unit = "\\%" if f == "R" else ""
    cps = "; ".join(f"{int(x.cp_year)} ({x.new_level:.2g}{unit}, $p$={pv(x.local_perm_p)}, stab {x.bootstrap_stability:.2f})"
                    for x in g.itertuples() if pd.notna(x.cp_year)) or "--"
    rows.append((it(comb), FN[f], pv(g.series_perm_p.iloc[0]), cps))
save("tab_retro", r"Combination & Feature & Series $p$ & Upward change points: year (new level; local $p$; bootstrap stability)", rows, "llrp{8.4cm}")

P = pd.read_csv(f"{out}/primary_performance.csv")
order = {"predictive": 0, "concurrent": 1, "combined": 2}; fo = {"P75": 0, "P90": 1, "P95": 2, "R": 3}
P = P.assign(o=P.window.map(order), fo=P.feature.map(fo)).sort_values(["fo", "o"])
save("tab_perf", r"Feature & Window & Events & Sensitivity \% (95\% CI) & Years & Specificity \% (95\% CI) & TP & FP & Post/unres. & Lead (y)",
     [(FN[r.feature], r.window, f"{r.detected}/{r.events}", ci(r.sensitivity, r.sens_lo, r.sens_hi),
       f"{r.tn_years}/{r.neg_years}", ci(r.specificity, r.spec_lo, r.spec_hi), r.alarms_tp, r.alarms_fp,
       r.alarms_post + r.alarms_unresolved, "--" if pd.isna(r.median_lead) else f"{r.median_lead:g}") for r in P.itertuples()],
     "llrlrlrrrr")

AL = pd.read_csv(f"{out}/primary_alarms.csv"); St = pd.read_csv(f"{out}/primary_alarm_status.csv")
St = St[St.window == "predictive"]
rows = []
for r in AL.itertuples():
    s = St[(St.combination == r.combination) & (St.feature == r.feature) & (St.alarm_year == r.alarm_year)].status.iloc[0]
    lvl = f"{r.new_level:.1f}\\%" if r.feature == "R" else f"{r.new_level:.2g} mg/L"
    sub = "--" if r.feature == "R" else ("yes" if r.sub_breakpoint else "no")
    rows.append((it(r.combination), FN[r.feature], r.alarm_year, r.cp_year, lvl, sub, f"{r.gate_p:.3f}", s.replace("_", "-")))
save("tab_alarms", r"Combination & Feature & Alarm year & Change point & New level & Below breakpoint & Gate $p$ & Status (1--3 y)", rows, "llrrrlrl")

L = pd.read_csv(f"{out}/paired_leads.csv")
f_ = lambda v: "--" if pd.isna(v) else f"{v:g}"
save("tab_leads", r"Combination & Milestone year & P75 & P90 & P95 (expl.) & \%R",
     [(it(r.combination), r.event_year, f_(r.lead_P75), f_(r.lead_P90), f_(r.lead_P95), f_(r.lead_R)) for r in L.itertuples()], "lrrrrr")

B = pd.read_csv(f"{out}/bootstrap_procedure_performance.csv"); B = B[B.window == "predictive"]
K = pd.read_csv(f"{out}/bootstrap_first_alarm.csv")
W = B.pivot_table(index="rep", columns="feature", values="sensitivity")
rows = []
for f in ("P75", "P90", "R"):
    b = B[B.feature == f]; q = b.sensitivity.quantile([.025, .5, .975])
    pk = [(K[(K.feature == f) & (K.combination.str.contains(d))].first_alarm <= 2018).mean() for d in ("Imipenem", "Meropenem")]
    cmp = "--" if f == "R" else f"{100*(W[f] > W.R).mean():.0f} / {100*(W[f] == W.R).mean():.0f} / {100*(W[f] < W.R).mean():.0f}"
    rows.append((FN[f], f"{100*q[.5]:.0f} ({100*q[.025]:.0f}--{100*q[.975]:.0f})", f"{100*b.specificity.min():.0f}",
                 f"{b.alarms_fp.max()}", f"{100*pk[0]:.0f}", f"{100*pk[1]:.0f}", cmp))
save("tab_boot", r"Feature & Sensitivity \% median (2.5--97.5th) & Min. specificity \% & Max. FP & Alarm by 2018: imipenem \% & meropenem \% & vs \%R: better/equal/worse \%",
     rows, "lrrrrrr")

MV = pd.read_csv(f"{out}/multiverse_performance.csv"); MV = MV[MV.window == "predictive"]
rows = []
for f in ("P75", "P90", "R"):
    d = MV[MV.feature == f]
    rows.append((FN[f], f"{100*d.sensitivity.median():.0f} ({100*d.sensitivity.min():.0f}--{100*d.sensitivity.max():.0f})",
                 f"{100*d.specificity.median():.0f} ({100*d.specificity.min():.0f}--{100*d.specificity.max():.0f})",
                 f"{100*(d.alarms_fp == 0).mean():.0f}", f"{d.median_lead.median():g} ({d.median_lead.min():g}--{d.median_lead.max():g})"))
save("tab_mv", r"Feature & Sensitivity \% median (range) & Specificity \% median (range) & Specs with 0 FP \% & Median lead, y (range)", rows, "lrrrr")
W2 = MV.pivot_table(index="spec_id", columns="feature", values="sensitivity")
rows = []
for k, d in MV.groupby("gate"):
    rows.append(("permutation gate" if k else "PELT only", *[f"{d[d.feature == f].alarms_fp.mean():.2f}" for f in ("P75", "P90", "R")],
                 *[f"{100*d[d.feature == f].sensitivity.mean():.0f}" for f in ("P75", "P90", "R")]))
save("tab_gate", r"Alarm rule & FP P75 & FP P90 & FP \%R & Sens. P75 & Sens. P90 & Sens. \%R", rows, "lrrrrrr")
open(f"{rep}/numbers.tex", "w").write(
    f"\\newcommand{{\\mvPninetyGTR}}{{{100*(W2.P90 > W2.R).mean():.0f}}}\\newcommand{{\\mvPninetyEQR}}{{{100*(W2.P90 == W2.R).mean():.0f}}}"
    f"\\newcommand{{\\mvPninetyLTR}}{{{100*(W2.P90 < W2.R).mean():.0f}}}\n")
print("tables written"); print(open(f"{rep}/numbers.tex").read())
for n in ("tab_boot", "tab_mv", "tab_gate", "tab_leads"): print(open(f"{rep}/{n}.tex").read())
