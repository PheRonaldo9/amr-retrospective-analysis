"""
amr_ews.py -- MIC-percentile change point detection as an early warning of
carbapenem resistance emergence (revised method).

Scope (Expression of Interest): K. pneumoniae and E. coli; imipenem and
meropenem; Israel and South Africa; ATLAS (Vivli AMR Register); upward shifts in
the 75th and 90th MIC percentiles; unsupervised change point detection;
outcomes = lead time, sensitivity, specificity, false positives.

Design principles
  * Prospective: every alarm uses only data available at the end of its year.
  * Calibrated: an alarm needs a new upward PELT change point AND a permutation
    test of that specific shift (alpha = 0.05), so false alarms are controlled
    without tuning on outcomes.
  * Comparable: the identical procedure is applied to the % resistant series
    (the breakpoint-based standard), so any earlier warning from MIC percentiles
    is measured against what routine %R monitoring already gives.
  * Robust: results are reported over a pre-declared grid of analysis choices
    (multiverse) and over bootstrap resamples of isolates.
"""
from __future__ import annotations

import itertools
from dataclasses import dataclass, replace

import numpy as np
import pandas as pd
import ruptures as rpt
from scipy import stats

YEARS = (2012, 2023)
MIN_ISOLATES = 30
HARMONISE = {"Imipenem": (0.12, 8.0), "Meropenem": (0.06, 8.0)}  # common reported range
R_BREAKPOINT = 4.0                     # CLSI M100: R >= 4 mg/L (imipenem, meropenem)
MILESTONES = (5.0, 10.0, 20.0)
MIN_SIZE = 2
WINDOWS = {"predictive": (1, 3), "concurrent": (0, 0), "combined": (0, 3)}
PRIMARY = ("P75", "P90")
EXPLORATORY = ("P95",)
COMPARATOR = ("R",)
SEED = 20261204


@dataclass(frozen=True)
class Config:
    quantile: str = "interpolated"     # 'interpolated' | 'step'
    harmonise: bool = True
    pen_c: float = 2.0                 # penalty = pen_c * sigma^2 * log(n)
    gate_alpha: float | None = 0.05    # permutation gate; None = PELT only
    events: str = "milestone"          # 'milestone' | 'v1'
    min_history: int = 5
    sigma2_floor_log2: float = 0.25    # (half a dilution)^2, percentile features
    n_boot_var: int = 300

    def label(self):
        g = "gate" if self.gate_alpha else "nogate"
        return (f"{self.quantile[:6]}|{'harm' if self.harmonise else 'raw'}|c{self.pen_c:g}|"
                f"{g}|{self.events}|h{self.min_history}")


PRIMARY_CONFIG = Config()


# ------------------------------------------------------------------ data
def load(path):
    df = pd.read_csv(path)
    df = df[df.pathogen.isin(["Escherichia coli", "Klebsiella pneumoniae"])
            & df.antimicrobial.isin(["Imipenem", "Meropenem"])
            & df.country.isin(["Israel", "South Africa"])]
    return df.dropna(subset=["mic_value_mg_per_L", "isolate_count_absolute", "year"])


def count_table(g, drug, harmonise=True):
    mic = g.mic_value_mg_per_L.astype(float)
    if harmonise:
        mic = mic.clip(*HARMONISE[drug])
    t = (g.assign(mic=mic).pivot_table(index="year", columns="mic",
                                       values="isolate_count_absolute", aggfunc="sum", fill_value=0)
           .sort_index(axis=1))
    t = t.loc[(t.index >= YEARS[0]) & (t.index <= YEARS[1])]
    return t[t.sum(axis=1) >= MIN_ISOLATES]


def resistance_rate(t):
    return 100 * t.loc[:, t.columns >= R_BREAKPOINT].sum(axis=1) / t.sum(axis=1)


# ------------------------------------------------------------- features
def feature_values(counts, log2mic, feat, quantile="interpolated"):
    """Feature per row of a (rows x MIC bins) count matrix.
    P<p>: percentile of log2 MIC. 'step' = smallest MIC with cumulative share >= p.
          'interpolated' = MIC treated as interval-censored in (log2 m - 1, log2 m]
          with isolates spread uniformly within the dilution interval; the lowest
          (left-censored) bin is a point mass.
    R:    % resistant on the variance-stabilising arcsine-square-root scale."""
    c = np.atleast_2d(counts).astype(float)
    share = c / c.sum(axis=1, keepdims=True)
    if feat == "R":
        return np.arcsin(np.sqrt(share[:, log2mic >= np.log2(R_BREAKPOINT)].sum(axis=1)))
    p = int(feat[1:]) / 100
    cum = np.cumsum(share, axis=1)
    j = np.minimum((cum < p - 1e-12).sum(axis=1), len(log2mic) - 1)
    if quantile == "step":
        return log2mic[j]
    rows = np.arange(len(c))
    prev = np.where(j > 0, cum[rows, np.maximum(j - 1, 0)], 0.0)
    within = np.clip((p - prev) / np.maximum(share[rows, j], 1e-12), 0, 1)
    return np.where(j == 0, log2mic[0], log2mic[j] - 1 + within)


def bootstrap_features(t, feat, quantile, B, rng):
    log2mic = np.log2(t.columns.values.astype(float))
    out = np.empty((B, len(t)))
    for k, row in enumerate(t.values):
        n = int(row.sum())
        out[:, k] = feature_values(rng.multinomial(n, row / n, size=B), log2mic, feat, quantile)
    return out


# ------------------------------------------------------ change points
def pelt_upward(x, pen):
    """Upward PELT change points: list of (index, shift, new level, segment start
    of the preceding segment)."""
    if len(x) < 2 * MIN_SIZE:
        return []
    cps = rpt.Pelt(model="l2", min_size=MIN_SIZE, jump=1).fit(x.reshape(-1, 1)).predict(pen=pen)[:-1]
    b = [0, *cps, len(x)]
    out = []
    for k in range(1, len(b) - 1):
        before, after = x[b[k - 1]:b[k]].mean(), x[b[k]:b[k + 1]].mean()
        if after > before + 1e-12:
            out.append((b[k], after - before, after, b[k - 1]))
    return out


def shift_stats(X):
    """Max standardised upward mean shift, k(n-k)/n * d^2 with d > 0, per row."""
    X = np.atleast_2d(X)
    n = X.shape[1]
    cs = np.cumsum(X, axis=1)
    tot = cs[:, -1:]
    k = np.arange(MIN_SIZE, n - MIN_SIZE + 1)
    mb = cs[:, k - 1] / k
    ma = (tot - cs[:, k - 1]) / (n - k)
    d = ma - mb
    s = np.where(d > 0, k * (n - k) / n * d ** 2, 0.0)
    return s.max(axis=1) if s.size else np.zeros(len(X))


_PERMS = {}


def perm_p(x, rng, B=4999):
    """Permutation p-value for an upward shift (exact for n <= 8)."""
    n = len(x)
    if n < 2 * MIN_SIZE:
        return 1.0
    obs = shift_stats(x)[0]
    if n <= 8:
        if n not in _PERMS:
            _PERMS[n] = np.array(list(itertools.permutations(range(n))))
        null = shift_stats(x[_PERMS[n]])
        return float(np.mean(null >= obs - 1e-12))
    null = shift_stats(np.array([rng.permutation(x) for _ in range(B)]))
    return float((1 + np.sum(null >= obs - 1e-12)) / (B + 1))


# --------------------------------------------------------------- events
def milestone_events(rate):
    yrs, r = list(rate.index), rate.values
    ev = []
    for thr in MILESTONES:
        if r[0] >= thr:
            continue                      # reached before follow-up (left-censored)
        for i in range(1, len(r)):
            if r[i - 1] < thr <= r[i] and (i == len(r) - 1 or r[i + 1] >= thr):
                ev.append({"year": yrs[i], "threshold": thr, "prev": r[i - 1], "rate": r[i]})
                break
    return ev


def v1_events(rate):
    yrs, r = list(rate.index), rate.values
    return [{"year": yrs[i], "threshold": np.nan, "prev": r[i - 1], "rate": r[i]}
            for i in range(1, len(r))
            if (r[i - 1] < 5 <= r[i]) or (r[i] - r[i - 1] >= 10) or (r[i - 1] < 20 <= r[i])]


def at_risk_years(rate, events, scheme):
    if scheme == "v1":
        return set(rate.index)
    before = sum(rate.values[0] >= thr for thr in MILESTONES)
    return {y for y in rate.index if before + sum(e["year"] <= y for e in events) < len(MILESTONES)}


# ------------------------------------------------------- prospective alarms
def prospective_alarms(t, feat, cfg, rng, X_override=None, var_override=None):
    """Sequential detection: at the end of each year use data up to that year.
    Alarm = new upward PELT change point (not within +-1 y of an earlier alarm)
    whose shift passes the permutation gate on the data from the start of the
    preceding segment to the current year."""
    log2mic = np.log2(t.columns.values.astype(float))
    years = np.array(t.index)
    x_all = feature_values(t.values, log2mic, feat, cfg.quantile) if X_override is None else X_override
    bvar = (bootstrap_features(t, feat, cfg.quantile, cfg.n_boot_var, rng).var(axis=0)
            if var_override is None else var_override)
    floor = cfg.sigma2_floor_log2 if feat != "R" else 1 / (4 * t.sum(axis=1).mean())
    alarmed, out = [], []
    for i in range(cfg.min_history - 1, len(years)):
        x = x_all[: i + 1]
        s2 = max(bvar[: i + 1].mean(), floor)
        pen = cfg.pen_c * s2 * np.log(len(x))
        for k, shift, level, seg0 in pelt_upward(x, pen):
            loc = years[k]
            if any(abs(loc - a) <= 1 for a in alarmed):
                continue
            p = perm_p(x[seg0:], rng) if cfg.gate_alpha else np.nan
            if cfg.gate_alpha and p >= cfg.gate_alpha:
                continue
            alarmed.append(loc)
            if feat == "R":
                lvl, sub = 100 * np.sin(level) ** 2, None
            else:
                lvl, sub = 2 ** level, bool(2 ** level < R_BREAKPOINT)
            out.append({"alarm_year": int(years[i]), "cp_year": int(loc), "shift": shift,
                        "new_level": lvl, "sub_breakpoint": sub, "gate_p": p})
    return out


# ----------------------------------------------------------- evaluation
def evaluate(alarms, events, years, risk, window, min_history, last_year=YEARS[1]):
    lo, hi = window
    evy = [e["year"] for e in events]
    ay = sorted({a["alarm_year"] for a in alarms})
    t0 = years[min_history - 1] if len(years) >= min_history else None
    ev_rows = []
    for E in evy:
        cand = [a for a in ay if lo <= E - a <= hi]
        ev_rows.append({"event_year": E, "assessable": t0 is not None and E - lo >= t0,
                        "detected": bool(cand), "lead": (E - min(cand)) if cand else np.nan})
    al_rows = []
    for a in ay:
        if any(lo <= E - a <= hi for E in evy):
            s = "TP"
        elif a not in risk:
            s = "post_emergence"
        else:
            s = "FP" if a + hi <= last_year else "unresolved"
        al_rows.append({"alarm_year": a, "status": s})
    neg = [y for y in years if t0 is not None and y >= t0 and y in risk and y + hi <= last_year
           and not any(lo <= E - y <= hi for E in evy)]
    return ev_rows, al_rows, len(neg), sum(y not in ay for y in neg)


def clopper_pearson(k, n, a=0.05):
    if n == 0:
        return (np.nan, np.nan, np.nan)
    lo = stats.beta.ppf(a / 2, k, n - k + 1) if k > 0 else 0.0
    hi = stats.beta.ppf(1 - a / 2, k + 1, n - k) if k < n else 1.0
    return (k / n, lo, hi)


def combos():
    return [(p, a, c) for c in ("Israel", "South Africa")
            for p in ("Escherichia coli", "Klebsiella pneumoniae")
            for a in ("Imipenem", "Meropenem")]


def short(k):
    return f"{'E. coli' if k[0][0] == 'E' else 'K. pneumoniae'} | {k[1]} | {k[2]}"


def run_spec(df, cfg, feats, seed=SEED, boot_tables=None):
    """Run the prospective evaluation for one configuration.
    boot_tables: optional {combo: count table} replacing observed predictor data
    (events always come from the observed data)."""
    rng = np.random.default_rng(seed)
    ev_rows, al_rows, sp_rows, alarms_out = [], [], [], []
    for key in combos():
        g = df[(df.pathogen == key[0]) & (df.antimicrobial == key[1]) & (df.country == key[2])]
        t_obs = count_table(g, key[1], cfg.harmonise)
        r = resistance_rate(count_table(g, key[1], True))
        evs = milestone_events(r) if cfg.events == "milestone" else v1_events(r)
        risk = at_risk_years(r, evs, cfg.events)
        t = boot_tables[key] if boot_tables is not None else t_obs
        for f in feats:
            alarms = prospective_alarms(t, f, cfg, rng)
            alarms_out += [{"combination": short(key), "feature": f, **a} for a in alarms]
            for wname, w in WINDOWS.items():
                er, ar, nneg, tn = evaluate(alarms, evs, list(t.index), risk, w, cfg.min_history)
                base = {"combination": short(key), "feature": f, "window": wname}
                ev_rows += [{**base, **e} for e in er]
                al_rows += [{**base, **a} for a in ar]
                sp_rows.append({**base, "neg_years": nneg, "tn": tn})
    return summarise(pd.DataFrame(ev_rows), pd.DataFrame(al_rows), pd.DataFrame(sp_rows)), \
        pd.DataFrame(ev_rows), pd.DataFrame(al_rows), pd.DataFrame(alarms_out)


def summarise(E, A, S):
    rows = []
    for (f, w), s in S.groupby(["feature", "window"]):
        e = E[(E.feature == f) & (E.window == w) & E.assessable] if len(E) else E
        a = A[(A.feature == f) & (A.window == w)] if len(A) else pd.DataFrame(columns=["status"])
        k = int(e.detected.sum()) if len(e) else 0
        se = clopper_pearson(k, len(e))
        sp = clopper_pearson(int(s.tn.sum()), int(s.neg_years.sum()))
        cnt = a.status.value_counts() if len(a) else {}
        tp, fp = int(cnt.get("TP", 0)), int(cnt.get("FP", 0))
        rows.append({"feature": f, "window": w, "events": len(e), "detected": k,
                     "sensitivity": se[0], "sens_lo": se[1], "sens_hi": se[2],
                     "neg_years": int(s.neg_years.sum()), "tn_years": int(s.tn.sum()),
                     "specificity": sp[0], "spec_lo": sp[1], "spec_hi": sp[2],
                     "alarms_tp": tp, "alarms_fp": fp,
                     "alarms_post": int(cnt.get("post_emergence", 0)),
                     "alarms_unresolved": int(cnt.get("unresolved", 0)),
                     "ppv": tp / (tp + fp) if tp + fp else np.nan,
                     "median_lead": float(e.lead.median()) if k else np.nan})
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- trend
def mann_kendall(x):
    x = np.asarray(x, float); n = len(x)
    s = sum(np.sign(x[j] - x[i]) for i in range(n - 1) for j in range(i + 1, n))
    _, cnt = np.unique(x, return_counts=True)
    var = (n * (n - 1) * (2 * n + 5) - sum(c * (c - 1) * (2 * c + 5) for c in cnt)) / 18
    z = 0.0 if var == 0 else (s - np.sign(s)) / np.sqrt(var)
    tau = stats.kendalltau(np.arange(n), x).statistic if var > 0 else 0.0
    sen = float(np.median([(x[j] - x[i]) / (j - i) for i in range(n - 1) for j in range(i + 1, n)]))
    return tau, 2 * (1 - stats.norm.cdf(abs(z))), sen
