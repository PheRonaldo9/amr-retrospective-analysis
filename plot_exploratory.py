"""Figure 4: % non-wild-type and % resistant, K. pneumoniae, South Africa.
Usage: python3 plot_exploratory.py <output_dir> <figure_dir>"""
import sys, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
S = pd.read_csv(f"{sys.argv[1]}/exploratory_series.csv"); A = pd.read_csv(f"{sys.argv[1]}/exploratory_alarms.csv"); A = A[A.rho == .005]
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.3), sharey=True)
for a, drug in zip(ax, ("Imipenem", "Meropenem")):
    name = f"K. pneumoniae | {drug} | South Africa"; g = S[S.series == name].set_index("year")
    for q, col, lab in (("NWT", "#7a3fb0", "% non-wild-type"), ("R", "#00a37a", "% resistant")):
        y = g[f"pct_{q}"]; a.plot(y.index, y, "-o", color=col, lw=2, ms=4, label=lab)
        f = int(A[(A.series == name) & (A.measure == q)].alarm_year.min())
        a.plot(f, y[f] + 6, "v", color=col, ms=9, mec="white", label="_")
    a.set_title(f"$\\it{{K. pneumoniae}}$, {drug.lower()}", loc="left", fontsize=10)
    a.set_xticks(range(2012, 2024, 2)); a.grid(axis="y", color="#e3e3e3", lw=.8); a.set_axisbelow(True); a.set_ylim(0, 66)
    for s in ("top", "right"): a.spines[s].set_visible(False)
ax[0].set_ylabel("Isolates (%)"); ax[0].plot([], [], "v", color="#666", ms=8, label="First alarm"); ax[0].legend(frameon=False, fontsize=8.5, loc="upper left")
fig.tight_layout()
for e in ("png", "pdf"): fig.savefig(f"{sys.argv[2]}/fig4_exploratory.{e}", dpi=200)
