"""Figures for the all-country analysis. Usage: python3 plot_v2.py <counts dir> <out dir> <figure dir>"""
import sys, os, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, ListedColormap
src, out, fig = sys.argv[1:4]; INK, SUB, GRID, AX = "#191919", "#666666", "#e7e7e7", "#c2c2c2"; BLUE, ORANGE = "#257de0", "#f47230"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "text.color": INK, "axes.labelcolor": SUB, "xtick.color": SUB, "ytick.color": SUB, "axes.edgecolor": AX, "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 300})
def save(f, n): f.savefig(f"{fig}/{n}.png", bbox_inches="tight"); f.savefig(f"{fig}/{n}.pdf", bbox_inches="tight"); plt.close(f)
KP = "Klebsiella pneumoniae"; T = pd.read_csv(f"{out}/tiers.csv"); Y = pd.read_csv(f"{out}/yearly.csv"); A = pd.read_csv(f"{out}/alarms.csv")

# Figure 1: data availability and tiers (K. pneumoniae, meropenem)
c = pd.read_csv(f"{src}/atlas_counts_main.csv"); c = c[(c.pathogen == KP) & (c.antimicrobial == "Meropenem")]
n = c.groupby(["country", "year"]).isolate_count_absolute.sum().unstack(fill_value=0).reindex(columns=range(2012, 2024), fill_value=0)
t = T[(T.species == KP) & (T.drug == "Meropenem")].set_index("country").tier; o = sorted(n.index, key=lambda x: (t[x], x)); n = n.loc[o]
g = np.digitize(n.values, [1, 30, 60, 120, 240]); cm = ListedColormap(["#ffffff", "#e3e3e3", "#9dc8f7", "#519ced", "#2370cd", "#0f4a96"])
f, ax = plt.subplots(1, 2, figsize=(7.2, 6.4), gridspec_kw={"wspace": .62}); cut = sum(t[x] <= 1 for x in o)
for a, s in zip(ax, (slice(0, cut), slice(cut, len(o)))):
    h = g[s]; a.pcolormesh(np.arange(13), np.arange(len(h) + 1), h, cmap=cm, vmin=-.5, vmax=5.5, edgecolor="white", linewidth=1.2); a.invert_yaxis()
    a.set_yticks(np.arange(len(h)) + .5, o[s], fontsize=6.8); a.set_xticks(np.arange(0, 12, 2) + .5, range(2012, 2024, 2)); a.tick_params(length=0); [x.set_visible(False) for x in a.spines.values()]
    q = [t[x] for x in o[s]]
    for k in sorted(set(q)):
        i = [j for j, v in enumerate(q) if v == k]; a.text(12.25, np.mean(i) + .5, f"Tier {k}", rotation=270, va="center", ha="left", fontsize=8, color=INK); a.plot([12.12] * 2, [min(i) + .15, max(i) + .85], color=AX, lw=1.2, clip_on=False)
f.legend(handles=[plt.Rectangle((0, 0), 1, 1, fc=x, ec=AX, lw=.5) for x in cm.colors], labels=["None", "1–29 (not usable)", "30–59", "60–119", "120–239", "240 or more"], ncol=6, loc="lower center", bbox_to_anchor=(.5, .015), frameon=False, fontsize=7.2, title="Isolates per year", title_fontsize=7.5)
save(f, "fig1_availability")

# Figure 2: K. pneumoniae and meropenem in every Tier 1 country
y = Y[(Y.species == KP) & (Y.drug == "Meropenem") & (Y.tier == 1)]; last = y.sort_values("year").groupby("country").pct_R.last().sort_values(ascending=False)
f, ax = plt.subplots(5, 6, figsize=(7.4, 7.2), sharex=True, sharey=True, gridspec_kw={"hspace": .42, "wspace": .14})
for a, k in zip(ax.flat, last.index):
    q = y[y.country == k]; a.plot(q.year, q.pct_NWT, color=ORANGE, lw=1.4); a.plot(q.year, q.pct_R, color=BLUE, lw=1.6)
    for m_, col, yy, mk in (("P90", INK, 88, "v"), ("R", BLUE, 76, "v")):
        z = A[(A.country == k) & (A.species == KP) & (A.drug == "Meropenem") & (A.method == m_)].alarm_year
        a.scatter(z, [yy] * len(z), marker=mk, s=22, color=col, edgecolor="white", linewidth=.5, zorder=3)
    a.set_title(k, fontsize=7.6, loc="left", pad=2, color=INK); a.set_ylim(0, 95); a.set_xlim(2011.5, 2023.5); a.set_yticks([0, 20, 40, 60, 80]); a.set_xticks([2014, 2018, 2022]); a.grid(axis="y", color=GRID, lw=.6); a.set_axisbelow(True); a.tick_params(length=0, labelsize=6.8)
for a in ax.flat[len(last):]: a.axis("off")
H = [plt.Line2D([], [], color=BLUE, lw=1.8), plt.Line2D([], [], color=ORANGE, lw=1.6), plt.Line2D([], [], color=INK, marker="v", ls="", ms=5), plt.Line2D([], [], color=BLUE, marker="v", ls="", ms=5)]
ax.flat[-1].legend(H, ["Resistant", "Non-wild-type", "P90 alarm", "%R alarm"], loc="center", frameon=False, fontsize=7)
f.supylabel("Isolates (%)", fontsize=8, color=SUB, x=.06); save(f, "fig2_trajectories")

# Figure 3: sensitivity and false alarms, Tier 1
P = pd.read_csv(f"{out}/performance.csv"); p = P[P.subset == "Tier 1"].set_index("method"); q = P[P.subset.str.contains("without Israel")].set_index("method")
L = [("P75", "P75 (PELT)"), ("P90", "P90 (PELT)"), ("R", "%R (PELT)"), ("NWT_LR", "Non-wild-type (count-based)"), ("R_LR", "%R (count-based)")]
f, ax = plt.subplots(1, 2, figsize=(7.2, 2.7), sharey=True, gridspec_kw={"wspace": .08})
for a, (v, lo, hi), xl in zip(ax, (("sens", "sens_lo", "sens_hi"), ("fa100", "fa_lo", "fa_hi")), ("Milestones detected 1–3 years ahead (%)", "False alarms per 100 surveillance-years")):
    for d, off, face in ((p, -.14, BLUE), (q, .14, "white")):
        for i, (k, _) in enumerate(L): r = d.loc[k]; a.plot([r[lo], r[hi]], [i + off] * 2, color=BLUE, lw=1.6, zorder=2); a.scatter(r[v], i + off, s=42, facecolor=face, edgecolor=BLUE, linewidth=1.6, zorder=3)
    a.set_yticks(range(5), [x[1] for x in L]); a.set_ylim(4.5, -.5); a.set_xlim(left=-.8 if v == "sens" else -.2); a.set_xlabel(xl); a.grid(axis="x", color=GRID, lw=.6); a.set_axisbelow(True); a.tick_params(length=0); a.spines["left"].set_visible(False)
[t_.set_color(INK) for t_ in ax[0].get_yticklabels()]
f.legend([plt.Line2D([], [], marker="o", color=BLUE, mfc=c_, ms=6, lw=1.6) for c_ in (BLUE, "white")], ["All 29 Tier 1 countries", "Without Israel and South Africa"], ncol=2, loc="upper center", bbox_to_anchor=(.5, 1.04), frameon=False); save(f, "fig3_performance")

# Figure 4: 96 specifications
if os.path.exists(f"{out}/specifications.csv"):
    s = pd.read_csv(f"{out}/specifications.csv"); s["sens"] = 100 * s.det / s.ev; s["fa"] = 100 * s.fp / s.neg
    f, ax = plt.subplots(1, 3, figsize=(7.2, 2.6), sharex=True, sharey=True, gridspec_kw={"wspace": .08})
    for a, (k, l) in zip(ax, (("P75", "P75"), ("P90", "P90"), ("R", "%R (comparator)"))):
        for gate, face in ((True, BLUE), (False, "white")): z = s[(s.method == k) & (s.gate == gate)]; a.scatter(z.fa, z.sens, s=20, facecolor=face, edgecolor=BLUE if not gate else "white", linewidth=.9 if not gate else .5, zorder=3)
        r = p.loc[k]; a.scatter(r.fa100, r.sens, s=130, facecolor="none", edgecolor=INK, linewidth=1.3, zorder=4); a.set_title(l, fontsize=8.5, loc="left", color=INK); a.grid(color=GRID, lw=.6); a.set_axisbelow(True); a.tick_params(length=0)
    ax[0].set_ylabel("Milestones detected (%)"); ax[1].set_xlabel("False alarms per 100 surveillance-years")
    f.legend([plt.Line2D([], [], marker="o", ls="", color=BLUE, mfc=BLUE, ms=5), plt.Line2D([], [], marker="o", ls="", color=BLUE, mfc="white", ms=5), plt.Line2D([], [], marker="o", ls="", color=INK, mfc="none", ms=10)], ["With permutation test", "Without permutation test", "Main analysis"], ncol=3, loc="upper center", bbox_to_anchor=(.5, 1.1), frameon=False); save(f, "fig4_specifications")
