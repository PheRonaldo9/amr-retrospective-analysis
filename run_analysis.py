"""Revised analysis, end to end.
Usage: python3 run_analysis.py <data.csv> <output_dir> <figure_dir> [n_boot_procedure]"""
import json, sys, time
from dataclasses import replace, asdict
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import amr_ews as m

data_path, out, figs = map(Path, sys.argv[1:4])
B_PROC = int(sys.argv[4]) if len(sys.argv) > 4 else 200
out.mkdir(parents=True, exist_ok=True); figs.mkdir(parents=True, exist_ok=True)
df = m.load(data_path)
cfg0 = m.PRIMARY_CONFIG
rng = np.random.default_rng(m.SEED)
t_start = time.time()

tables, rates = {}, {}
for key in m.combos():
    g = df[(df.pathogen == key[0]) & (df.antimicrobial == key[1]) & (df.country == key[2])]
    tables[key] = m.count_table(g, key[1]); rates[key] = m.resistance_rate(tables[key])

# ------------------------------------------------------------ 1. descriptives
summ, ev_rows, ser_rows, mk_rows = [], [], [], []
for key in m.combos():
    t, r = tables[key], rates[key]
    raw = df[(df.pathogen == key[0]) & (df.antimicrobial == key[1]) & (df.country == key[2])
             & df.year.between(*m.YEARS)]
    summ.append({"combination": m.short(key), "years": len(t), "isolates": int(t.values.sum()),
                 "pct_R_overall": 100 * t.loc[:, t.columns >= m.R_BREAKPOINT].values.sum() / t.values.sum(),
                 "pct_R_2012": r.iloc[0], "pct_R_2023": r.iloc[-1],
                 "raw_min_mic": raw.mic_value_mg_per_L.min(), "raw_max_mic": raw.mic_value_mg_per_L.max()})
    for d, evs in (("milestone", m.milestone_events(r)), ("v1", m.v1_events(r))):
        ev_rows += [{"combination": m.short(key), "definition": d, **e} for e in evs]
    log2mic = np.log2(t.columns.values.astype(float))
    for f in ("P75", "P90", "P95", "R"):
        for q in (("interpolated", "step") if f != "R" else ("interpolated",)):
            x = m.feature_values(t.values, log2mic, f, q)
            bt = m.bootstrap_features(t, f, q, 2000, rng)
            lo, hi = np.percentile(bt, [2.5, 97.5], axis=0)
            conv = (lambda v: 100 * np.sin(v) ** 2) if f == "R" else (lambda v: 2 ** v)
            for y, a, b, c, n in zip(t.index, x, lo, hi, t.sum(axis=1)):
                ser_rows.append({"combination": m.short(key), "feature": f, "quantile": q, "year": y,
                                 "n": int(n), "value": conv(a), "ci_lo": conv(b), "ci_hi": conv(c)})
            if q == "interpolated":
                tau, p, sen = m.mann_kendall(x)
                mk_rows.append({"combination": m.short(key), "feature": f, "tau": tau, "p": p, "sen_slope": sen})
pd.DataFrame(summ).to_csv(out / "dataset_summary.csv", index=False)
pd.DataFrame(ev_rows).to_csv(out / "emergence_events.csv", index=False)
S = pd.DataFrame(ser_rows); S.to_csv(out / "feature_series.csv", index=False)
pd.DataFrame(mk_rows).to_csv(out / "mann_kendall.csv", index=False)

# ------------------------------------------- 2. retrospective (full series)
retro = []
for key in m.combos():
    t = tables[key]; log2mic = np.log2(t.columns.values.astype(float))
    for f in ("P75", "P90", "P95", "R"):
        x = m.feature_values(t.values, log2mic, f, cfg0.quantile)
        bt = m.bootstrap_features(t, f, cfg0.quantile, 1000, rng)
        floor = cfg0.sigma2_floor_log2 if f != "R" else 1 / (4 * t.sum(axis=1).mean())
        pen = cfg0.pen_c * max(bt.var(axis=0).mean(), floor) * np.log(len(x))
        series_p = m.perm_p(x, rng)
        ups = m.pelt_upward(x, pen)
        for k, shift, level, seg0 in ups:
            stab = np.mean([any(abs(k - k2) <= 1 for k2, *_ in m.pelt_upward(b, pen)) for b in bt])
            retro.append({"combination": m.short(key), "feature": f, "series_perm_p": series_p,
                          "cp_year": int(t.index[k]), "shift": shift,
                          "new_level": 100 * np.sin(level) ** 2 if f == "R" else 2 ** level,
                          "local_perm_p": m.perm_p(x[seg0:], rng), "bootstrap_stability": stab})
        if not ups:
            retro.append({"combination": m.short(key), "feature": f, "series_perm_p": series_p})
pd.DataFrame(retro).to_csv(out / "retrospective_change_points.csv", index=False)

# --------------------------------------------------- 3. primary prospective
FEATS = ("P75", "P90", "P95", "R")
perf, E, A, AL = m.run_spec(df, cfg0, FEATS)
perf.to_csv(out / "primary_performance.csv", index=False)
E.to_csv(out / "primary_event_detection.csv", index=False)
A.to_csv(out / "primary_alarm_status.csv", index=False)
AL.to_csv(out / "primary_alarms.csv", index=False)

# paired comparison: first warning (alarm 0-3 y before or at event) per feature
pair = []
for (comb, ey), _ in E[E.window == "combined"].groupby(["combination", "event_year"]):
    row = {"combination": comb, "event_year": ey}
    for f in FEATS:
        al = AL[(AL.combination == comb) & (AL.feature == f)].alarm_year
        cand = [a for a in al if 0 <= ey - a <= 3]
        row[f"lead_{f}"] = ey - min(cand) if cand else np.nan
    pair.append(row)
pd.DataFrame(pair).to_csv(out / "paired_leads.csv", index=False)

# ------------------------------------------ 4. bootstrap of the procedure
boot_rows, key_alarm = [], []
brng = np.random.default_rng(m.SEED + 1)
for b in range(B_PROC):
    bt_tables = {}
    for key, t in tables.items():
        n = t.sum(axis=1).astype(int).values
        bt_tables[key] = pd.DataFrame([brng.multinomial(k, row / k) for k, row in zip(n, t.values)],
                                      index=t.index, columns=t.columns)
    pb, _, _, alb = m.run_spec(df, cfg0, ("P75", "P90", "R"), seed=m.SEED + 100 + b, boot_tables=bt_tables)
    pb["rep"] = b; boot_rows.append(pb)
    for comb in ("K. pneumoniae | Imipenem | South Africa", "K. pneumoniae | Meropenem | South Africa"):
        for f in ("P75", "P90", "R"):
            yrs = alb[(alb.combination == comb) & (alb.feature == f)].alarm_year if len(alb) else []
            key_alarm.append({"rep": b, "combination": comb, "feature": f,
                              "first_alarm": min(yrs) if len(yrs) else np.nan})
pd.concat(boot_rows).to_csv(out / "bootstrap_procedure_performance.csv", index=False)
pd.DataFrame(key_alarm).to_csv(out / "bootstrap_first_alarm.csv", index=False)

# ------------------------------------------------------- 5. multiverse
grid = list(product(("interpolated", "step"), (True, False), (1.0, 2.0, 3.0), (0.05, None),
                    ("milestone", "v1"), (4, 5)))
mv = []
for q, h, c, g, ev, mh in grid:
    cfg = replace(cfg0, quantile=q, harmonise=h, pen_c=c, gate_alpha=g, events=ev, min_history=mh)
    p, *_ = m.run_spec(df, cfg, ("P75", "P90", "R"))
    p["spec_id"] = cfg.label(); p["quantile"] = q; p["harmonise"] = h; p["pen_c"] = c
    p["gate"] = g is not None; p["events_def"] = ev; p["min_history"] = mh
    p["is_primary"] = cfg == cfg0
    mv.append(p)
MV = pd.concat(mv); MV.to_csv(out / "multiverse_performance.csv", index=False)

# ------------------------------------------------------------- figures
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, MUTED, GRID = "#1f1f1f", "#6b6b6b", "#e6e6e6"
plt.rcParams.update({"font.size": 8, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
                     "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False})
EV = pd.DataFrame(ev_rows); EV = EV[EV.definition == "milestone"]

def panel_grid(h):
    return plt.subplots(4, 2, figsize=(7.2, h), sharex=True, sharey=True)

fig, axes = panel_grid(9.0)
for ax, key in zip(axes.T.flat, m.combos()):
    name = m.short(key)
    for f, col in (("P75", ORANGE), ("P90", BLUE)):
        s = S[(S.combination == name) & (S.feature == f) & (S["quantile"] == "interpolated")]
        ax.fill_between(s.year, np.log2(s.ci_lo), np.log2(s.ci_hi), color=col, alpha=0.15, lw=0)
        ax.plot(s.year, np.log2(s.value), color=col, lw=2, marker="o", ms=3.5)
        for a in AL[(AL.combination == name) & (AL.feature == f)].itertuples():
            ax.plot(a.alarm_year, np.log2(s.set_index("year").value[a.alarm_year]) + 0.5,
                    marker="v", ms=7, color=col, mec="white", mew=1)
    ax.axhline(np.log2(m.R_BREAKPOINT), color=INK, lw=0.8, ls="--")
    for e in EV[EV.combination == name].itertuples():
        ax.axvline(e.year, color=MUTED, lw=0.8, ls=":")
        ax.text(e.year + 0.12, np.log2(0.075), f"{e.threshold:.0f}%", fontsize=6.5, color=MUTED)
    ax.set_title(name, fontsize=8, color=INK, loc="left"); ax.grid(axis="y", color=GRID, lw=0.6)
    ax.set_yticks(np.log2([0.06, 0.12, 0.25, 0.5, 1, 2, 4, 8]))
    ax.set_yticklabels(["≤0.06", "0.12", "0.25", "0.5", "1", "2", "4", "≥8"]); ax.set_ylim(np.log2(0.05), 3.8)
for ax in axes[:, 0]: ax.set_ylabel("MIC (mg/L)")
for ax in axes[-1]: ax.set_xticks(range(2012, 2024, 2))
fig.legend(handles=[plt.Line2D([], [], color=ORANGE, lw=2, marker="o", ms=3.5, label="75th percentile"),
                    plt.Line2D([], [], color=BLUE, lw=2, marker="o", ms=3.5, label="90th percentile"),
                    plt.Line2D([], [], ls="", marker="v", color=MUTED, ms=7, label="Prospective alarm"),
                    plt.Line2D([], [], color=INK, ls="--", lw=0.8, label="CLSI R breakpoint (4 mg/L)"),
                    plt.Line2D([], [], color=MUTED, ls=":", lw=0.8, label="Resistance milestone")],
           loc="upper center", ncol=3, frameon=False, fontsize=7.5)
fig.tight_layout(rect=(0, 0, 1, 0.95)); fig.savefig(figs / "fig1_percentiles.pdf"); fig.savefig(figs / "fig1_percentiles.png", dpi=200)
plt.close(fig)

fig, axes = panel_grid(6.6)
for ax, key in zip(axes.T.flat, m.combos()):
    name = m.short(key); s = S[(S.combination == name) & (S.feature == "R")]
    ax.fill_between(s.year, s.ci_lo, s.ci_hi, color=AQUA, alpha=0.18, lw=0)
    ax.plot(s.year, s.value, color=AQUA, lw=2, marker="o", ms=3.5)
    for a in AL[(AL.combination == name) & (AL.feature == "R")].itertuples():
        ax.plot(a.alarm_year, s.set_index("year").value[a.alarm_year] + 5, marker="v", ms=7, color=AQUA, mec="white", mew=1)
    for thr in m.MILESTONES: ax.axhline(thr, color=GRID, lw=0.8)
    for e in EV[EV.combination == name].itertuples(): ax.axvline(e.year, color=MUTED, lw=0.8, ls=":")
    ax.set_title(name, fontsize=8, color=INK, loc="left"); ax.set_ylim(0, 52)
for ax in axes[:, 0]: ax.set_ylabel("% resistant")
for ax in axes[-1]: ax.set_xticks(range(2012, 2024, 2))
fig.tight_layout(); fig.savefig(figs / "fig2_resistance.pdf"); fig.savefig(figs / "fig2_resistance.png", dpi=200)
plt.close(fig)

fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.8))
mvp = MV[MV.window == "predictive"]
jit = np.random.default_rng(1)
for ax, col, lab in zip(axes, ("sensitivity", "specificity"), ("Sensitivity (1–3 y lead)", "Specificity (surveillance-years)")):
    for i, (f, c) in enumerate((("P75", ORANGE), ("P90", BLUE), ("R", AQUA))):
        d = mvp[mvp.feature == f]
        ax.scatter(i + jit.uniform(-0.18, 0.18, len(d)), d[col], s=10, color=c, alpha=0.55, lw=0)
        pr = d[d.is_primary][col].iloc[0]
        ax.plot([i - 0.28, i + 0.28], [pr, pr], color=INK, lw=1.6)
    ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["P75", "P90", "% resistant"])
    ax.set_title(lab, fontsize=8, loc="left", color=INK); ax.set_ylim(-0.03, 1.03); ax.grid(axis="y", color=GRID, lw=0.6)
fig.text(0.5, 0.005, "Dots: 96 analysis specifications; black bar: primary specification", ha="center", fontsize=7, color=MUTED)
fig.tight_layout(rect=(0, 0.04, 1, 1)); fig.savefig(figs / "fig3_multiverse.pdf"); fig.savefig(figs / "fig3_multiverse.png", dpi=200)
plt.close(fig)

json.dump({**asdict(cfg0), "seed": m.SEED, "bootstrap_procedure_reps": B_PROC, "multiverse_specs": len(grid),
           "runtime_s": round(time.time() - t_start)}, open(out / "config.json", "w"), indent=1)
print("done in", round(time.time() - t_start), "s")
