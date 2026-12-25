"""External validation of the early-warning methods (validation/External_validation_plan.md).

Methods are taken unchanged from the paper's code:
  A  % non-wild-type (MIC > EUCAST ECOFF), binomial likelihood-ratio detector  (exploratory_ecoff.lr_alarms)
  B  % resistant (MIC >= 4 mg/L),          binomial likelihood-ratio detector  (exploratory_ecoff.lr_alarms)
  C  P90 of log2 MIC,                      PELT + permutation gate             (amr_ews.prospective_alarms)
  D  % resistant,                          PELT + permutation gate             (amr_ews.prospective_alarms)
The only changes are those new countries need: each series has its own years (its longest run of usable
consecutive years), and each series gets its own random-number stream so results do not depend on which
other series are in the data.

Commands
  python3 validation/validate_external.py select  <counts.csv> <out_dir>
      Plan step 5. From isolate counts only, list the series that can reach 10 usable consecutive years.
      counts.csv columns: country, pathogen, year, isolates  [, antimicrobial]
  python3 validation/validate_external.py run     <out_dir> <mic_file> [<mic_file> ...]
      Plan step 7. MIC files are ATLAS "MIC Distribution" exports (.csv or .xlsx), saved unchanged.
  python3 validation/validate_external.py check   <data.csv> <out_dir>
      Plan step 3. Runs the paper's South Africa and Israel data through this script and compares the result
      with the paper's output files (output/primary_*.csv and output/exploratory_*.csv).
Add --workers N to set the number of processes (default: all cores).
"""
from __future__ import annotations

import argparse
import contextlib
import hashlib
import json
import subprocess
import sys
import zlib
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import amr_ews as m                    # noqa: E402
import exploratory_ecoff as ex         # noqa: E402

# ---------------------------------------------------------------- fixed settings (plan, section 4-7)
PATHOGENS = ("Escherichia coli", "Klebsiella pneumoniae")
DRUGS = ("Imipenem", "Meropenem")
DEVELOPMENT = ("South Africa", "Israel")          # used to build the methods: never validation data
YEAR_RANGE = (2004, 2025)
MIN_ISOLATES = m.MIN_ISOLATES                     # 30
MIN_RUN = 10                                      # usable consecutive years per series
HIST = ex.HIST                                    # 5
RHO = ex.RHO                                      # 0.005
LR_SIMS = 100_000                                 # as for the paper's Table 7
WINDOW = m.WINDOWS["predictive"]                  # (1, 3)
CFG = m.PRIMARY_CONFIG
FP_MARGIN = 2.0                                   # false alarms per 100 surveillance-years
N_BOOT_COUNTRY = 2000
MIN_COUNTRIES = 6
ALPHA = 0.05
METHODS = {"A": ("NWT", "LR"), "B": ("R", "LR"), "C": ("P90", "PELT"), "D": ("R", "PELT")}
COMPARISONS = {"H1": ("A", "B"), "H2": ("C", "D")}
assert CFG.min_history == HIST and ex.ALPHA == ALPHA


# ---------------------------------------------------------------- reading ATLAS files
_ALIASES = {
    "pathogen": ("pathogen", "organism", "species", "organism name"),
    "antimicrobial": ("antimicrobial", "antibiotic", "drug", "antimicrobial agent"),
    "year": ("year", "study year"),
    "country": ("country",),
    "mic": ("mic_value_mg_per_l", "mic value (mg/l)", "mic (mg/l)", "mic value", "mic"),
    "count": ("isolate_count_absolute", "isolate count (absolute)", "isolate count", "count", "isolates", "n"),
}


def _std_columns(df, need):
    low = {str(c).strip().lower(): c for c in df.columns}
    out = {}
    for name in need:
        hits = [low[a] for a in _ALIASES[name] if a in low]
        if not hits:
            raise SystemExit(f"Cannot find a '{name}' column in {list(df.columns)}")
        out[hits[0]] = name
    return df.rename(columns=out)[list(need)]


def read_mic(paths):
    frames = []
    for p in paths:
        p = Path(p)
        if p.suffix.lower() in (".xlsx", ".xls"):
            sheets = pd.read_excel(p, sheet_name=None)
            raw = pd.concat(sheets.values(), ignore_index=True)
        else:
            raw = pd.read_csv(p)
        frames.append(_std_columns(raw, ("pathogen", "antimicrobial", "year", "country", "mic", "count")))
    df = pd.concat(frames, ignore_index=True)
    df["mic"] = pd.to_numeric(df.mic.astype(str).str.replace(r"^[<>=≤≥\s]+", "", regex=True), errors="coerce")
    df["count"] = pd.to_numeric(df["count"], errors="coerce")
    df["year"] = pd.to_numeric(df.year, errors="coerce")
    df = df.dropna(subset=["mic", "count", "year"])
    df["year"] = df.year.astype(int)
    df = df[df.pathogen.isin(PATHOGENS) & df.antimicrobial.isin(DRUGS)]
    # The same isolate counts can appear in more than one downloaded file: keep one copy.
    return df.drop_duplicates(subset=["pathogen", "antimicrobial", "year", "country", "mic"]).reset_index(drop=True)


def to_paper_schema(df):
    return df.rename(columns={"mic": "mic_value_mg_per_L", "count": "isolate_count_absolute"})


# ---------------------------------------------------------------- series (plan, section 4)
def longest_run(years):
    """Longest run of consecutive years; a tie goes to the most recent run."""
    years = sorted(set(int(y) for y in years))
    best, cur = [], []
    for y in years:
        cur = cur + [y] if cur and y == cur[-1] + 1 else [y]
        if len(cur) >= len(best):
            best = list(cur)
    return best


def build_series(g, key, year_range=YEAR_RANGE, min_run=MIN_RUN):
    """g: rows of one country, pathogen and drug (paper schema). Returns (count table or None, year log).
    A year is usable if >= 30 isolates were tested and its lowest reported MIC is at or below the ECOFF
    (otherwise wild-type and non-wild-type isolates cannot be told apart). The upper end needs no check:
    the paper's harmonisation puts every isolate at >= 8 mg/L into one bin above the 4 mg/L breakpoint."""
    eco = ex.ECOFF[key[:2]]
    per = g.groupby("year").agg(isolates=("isolate_count_absolute", "sum"), min_mic=("mic_value_mg_per_L", "min"))
    per = per[(per.index >= year_range[0]) & (per.index <= year_range[1])]
    per["enough_isolates"] = per.isolates >= MIN_ISOLATES
    per["range_ok"] = per.min_mic <= eco + 1e-9
    per["usable"] = per.enough_isolates & per.range_ok
    run = longest_run(per.index[per.usable])
    per["in_run"] = per.index.isin(run)
    log = per.reset_index().assign(country=key[2], pathogen=key[0], antimicrobial=key[1])
    if len(run) < min_run:
        return None, log
    mic = g.mic_value_mg_per_L.astype(float).clip(*m.HARMONISE[key[1]])
    t = (g.assign(mic=mic).pivot_table(index="year", columns="mic", values="isolate_count_absolute",
                                       aggfunc="sum", fill_value=0).sort_index(axis=1))
    return t.loc[run], log


@contextlib.contextmanager
def lr_years(years):
    """exploratory_ecoff labels alarms with its module-level year list; give it this series' years."""
    old = ex.Y
    ex.Y = list(years)
    try:
        yield
    finally:
        ex.Y = old


def series_rng(key, method):
    return np.random.default_rng([m.SEED, 7, "ABCD".index(method), zlib.crc32(" | ".join(key).encode())])


def label(key):
    return f"{key[2]} | {key[0]} | {key[1]}"


# ---------------------------------------------------------------- one series, four methods
def analyse_series(args):
    """args = (key, count table, rngs) where rngs maps method -> Generator (None = per-series streams)."""
    key, t, rngs = args
    years = list(t.index)
    rate = m.resistance_rate(t)
    events = m.milestone_events(rate)
    risk = m.at_risk_years(rate, events, "milestone")
    n = t.sum(axis=1).values
    res = {"key": key, "years": years, "events": events, "alarms": {}, "eval": {}}
    for meth, (meas, det) in METHODS.items():
        rng = rngs[meth] if rngs else series_rng(key, meth)
        if det == "LR":
            x = t.loc[:, ex.is_hit(t.columns, key, meas)].sum(axis=1).values
            with lr_years(years):
                al = ex.lr_alarms(x, n, RHO, rng, LR_SIMS)
        else:
            al = m.prospective_alarms(t, meas, CFG, rng)
        res["alarms"][meth] = al
        res["eval"][meth] = m.evaluate(al, events, years, risk, WINDOW, HIST, last_year=years[-1])
    res["rate"] = rate
    res["n"] = n
    res["pct_nwt"] = 100 * t.loc[:, ex.is_hit(t.columns, key, "NWT")].sum(axis=1) / t.sum(axis=1)
    res["p90"] = 2 ** m.feature_values(t.values, np.log2(t.columns.values.astype(float)), "P90", CFG.quantile)
    return res


def run_all(tables, workers=None, rng_mode="series"):
    keys = list(tables)
    if rng_mode == "paper":
        # The paper's own random-number use: one stream per analysis, shared by the series in order.
        # Only for the reproduction check; see check().
        return _run_paper_streams(tables)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        return list(pool.map(analyse_series, [(k, tables[k], None) for k in keys], chunksize=1))


def _run_paper_streams(tables):
    """Reproduce run_analysis.py / exploratory_ecoff.py random-number streams exactly:
    PELT: one Generator(SEED) through series in amr_ews.combos() order, features P75, P90, P95, R per series.
    LR:   one Generator(SEED) per measure through series in the same order."""
    keys = list(tables)
    pelt_rng = np.random.default_rng(m.SEED)
    lr_rng = {"NWT": np.random.default_rng(m.SEED), "R": np.random.default_rng(m.SEED)}
    pelt = {}
    for k in keys:
        for f in ("P75", "P90", "P95", "R"):
            pelt[(k, f)] = m.prospective_alarms(tables[k], f, CFG, pelt_rng)
    lr = {}
    for meas in ("NWT", "R"):
        for k in keys:
            t = tables[k]
            with lr_years(t.index):
                lr[(k, meas)] = ex.lr_alarms(t.loc[:, ex.is_hit(t.columns, k, meas)].sum(axis=1).values,
                                             t.sum(axis=1).values, RHO, lr_rng[meas], LR_SIMS)
    out = []
    for k in keys:
        t = tables[k]
        years = list(t.index)
        rate = m.resistance_rate(t)
        events = m.milestone_events(rate)
        risk = m.at_risk_years(rate, events, "milestone")
        res = {"key": k, "years": years, "events": events, "alarms": {}, "eval": {}, "rate": rate,
               "n": t.sum(axis=1).values,
               "pct_nwt": 100 * t.loc[:, ex.is_hit(t.columns, k, "NWT")].sum(axis=1) / t.sum(axis=1),
               "p90": 2 ** m.feature_values(t.values, np.log2(t.columns.values.astype(float)), "P90", CFG.quantile)}
        for meth, (meas, det) in METHODS.items():
            al = lr[(k, meas)] if det == "LR" else pelt[(k, meas)]
            res["alarms"][meth] = al
            res["eval"][meth] = m.evaluate(al, events, years, risk, WINDOW, HIST, last_year=years[-1])
        out.append(res)
    return out


# ---------------------------------------------------------------- tables
def long_tables(results):
    ser, mil, alm, sta, neg = [], [], [], [], []
    for r in results:
        c, p, d = r["key"][2], r["key"][0], r["key"][1]
        base = {"country": c, "pathogen": p, "antimicrobial": d}
        for i, y in enumerate(r["years"]):
            ser.append({**base, "year": y, "isolates": int(r["n"][i]), "pct_R": r["rate"].iloc[i],
                        "pct_NWT": r["pct_nwt"].iloc[i], "P90": r["p90"][i]})
        for meth in METHODS:
            ev_rows, al_rows, nneg, tn = r["eval"][meth]
            for e, er in zip(r["events"], ev_rows):
                mil.append({**base, "method": meth, "threshold": e["threshold"], **er})
            for a in r["alarms"][meth]:
                alm.append({**base, "method": meth, **a})
            for a in al_rows:
                sta.append({**base, "method": meth, **a})
            neg.append({**base, "method": meth, "first_year": r["years"][0], "last_year": r["years"][-1],
                        "n_years": len(r["years"]), "eligible_years": nneg, "tn_years": tn,
                        "false_alarms": sum(a["status"] == "FP" for a in al_rows)})
    cols = ["country", "pathogen", "antimicrobial", "method"]
    return (pd.DataFrame(ser), pd.DataFrame(mil, columns=cols + ["threshold", "event_year", "assessable", "detected", "lead"]),
            pd.DataFrame(alm), pd.DataFrame(sta, columns=cols + ["alarm_year", "status"]), pd.DataFrame(neg))


def performance(mil, neg, by=()):
    rows = []
    M = mil[mil.assessable]
    groups = [((), neg)] if not by else neg.groupby(list(by))
    for gk, g in groups:
        gk = gk if isinstance(gk, tuple) else (gk,)
        sel = dict(zip(by, gk))
        for meth in METHODS:
            e = M[(M.method == meth)]
            gn = g[g.method == meth]
            for col, v in sel.items():
                e = e[e[col] == v]
            k, nE = int(e.detected.sum()), len(e)
            se = m.clopper_pearson(k, nE)
            elig, tn, fp = int(gn.eligible_years.sum()), int(gn.tn_years.sum()), int(gn.false_alarms.sum())
            sp = m.clopper_pearson(tn, elig)
            rows.append({**sel, "method": meth, "measure": METHODS[meth][0], "detector": METHODS[meth][1],
                         "series": len(gn), "milestones": nE, "detected": k,
                         "sensitivity": se[0], "sens_lo": se[1], "sens_hi": se[2],
                         "eligible_years": elig, "false_alarms": fp,
                         "fa_per_100": 100 * fp / elig if elig else np.nan,
                         "specificity": sp[0], "spec_lo": sp[1], "spec_hi": sp[2],
                         "median_lead": float(e.lead[e.detected].median()) if k else np.nan})
    return pd.DataFrame(rows)


def sign_test(d):
    pos, negn = int((d > 0).sum()), int((d < 0).sum())
    p = stats.binomtest(pos, pos + negn, 0.5, alternative="greater").pvalue if pos + negn else np.nan
    return pos, negn, int((d == 0).sum()), p


def compare(mil, neg, a, b, rng, mil_filter=None):
    """Plan section 7: country-level sign test on detected milestones (a minus b), plus the
    false-alarm condition (a's rate minus b's, per 100 eligible years; 95% CI by country bootstrap)."""
    M = mil[mil.assessable]
    if mil_filter is not None:
        M = M[mil_filter(M)]
    det = M.pivot_table(index="country", columns="method", values="detected", aggfunc="sum").reindex(columns=[a, b])
    det = det.fillna(0)
    d = det[a] - det[b]
    n_countries = len(det)
    pos, negn, ties, p = sign_test(d)
    fa = neg.pivot_table(index="country", columns="method", values=["false_alarms", "eligible_years"], aggfunc="sum")
    countries = fa.index.values
    F = fa["false_alarms"][[a, b]].values.astype(float)
    Ey = fa["eligible_years"][a].values.astype(float)
    diff = 100 * (F[:, 0].sum() - F[:, 1].sum()) / Ey.sum() if Ey.sum() else np.nan
    boots = []
    for _ in range(N_BOOT_COUNTRY):
        i = rng.integers(0, len(countries), len(countries))
        if Ey[i].sum():
            boots.append(100 * (F[i, 0].sum() - F[i, 1].sum()) / Ey[i].sum())
    lo, hi = (np.percentile(boots, [2.5, 97.5]) if boots else (np.nan, np.nan))
    # milestone-level exact McNemar (two-sided)
    w = M[M.method.isin([a, b])].pivot_table(index=["country", "pathogen", "antimicrobial", "threshold"],
                                              columns="method", values="detected", aggfunc="first").astype(bool)
    only_a = int((w[a] & ~w[b]).sum()) if len(w) else 0
    only_b = int((~w[a] & w[b]).sum()) if len(w) else 0
    mcn = stats.binomtest(only_a, only_a + only_b, 0.5).pvalue if only_a + only_b else np.nan
    leads = M[M.method.isin([a, b]) & M.detected].groupby("method").lead.median()
    testable = n_countries >= MIN_COUNTRIES
    sign_ok = bool(testable and p < ALPHA)
    fa_ok = bool(hi <= FP_MARGIN) if not np.isnan(hi) else False
    return {"compare": f"{a} vs {b}", "countries_with_milestone": n_countries,
            "milestones": int(len(M[M.method == a])),
            "detected_a": int(det[a].sum()), "detected_b": int(det[b].sum()),
            "countries_a_more": pos, "countries_b_more": negn, "countries_tied": ties,
            "sign_test_p_one_sided": p, "fa_diff_per_100": diff, "fa_diff_lo": lo, "fa_diff_hi": hi,
            "mcnemar_only_a": only_a, "mcnemar_only_b": only_b, "mcnemar_p_two_sided": mcn,
            "median_lead_a": leads.get(a, np.nan), "median_lead_b": leads.get(b, np.nan),
            "testable": testable, "sign_test_met": sign_ok, "fa_condition_met": fa_ok,
            "supported": (sign_ok and fa_ok) if testable else "descriptive only (fewer than 6 countries)"}


def hypothesis_tables(mil, neg, seed_offset=0):
    rows = []
    subsets = {"all": None,
               "K. pneumoniae only": lambda M: M.pathogen == "Klebsiella pneumoniae",
               "Imipenem only": lambda M: M.antimicrobial == "Imipenem",
               "Meropenem only": lambda M: M.antimicrobial == "Meropenem",
               "5% milestones only": lambda M: M.threshold == 5.0}
    neg_subsets = {"all": neg,
                   "K. pneumoniae only": neg[neg.pathogen == "Klebsiella pneumoniae"],
                   "Imipenem only": neg[neg.antimicrobial == "Imipenem"],
                   "Meropenem only": neg[neg.antimicrobial == "Meropenem"],
                   "5% milestones only": neg}
    for h, (a, b) in COMPARISONS.items():
        for name, f in subsets.items():
            rng = np.random.default_rng([m.SEED, 8, int(h[1]), seed_offset, list(subsets).index(name)])
            rows.append({"hypothesis": h, "analysis": name, **compare(mil, neg_subsets[name], a, b, rng, f)})
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- commands
def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def git_state():
    try:
        rev = subprocess.run(["git", "-C", str(ROOT), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
        dirty = bool(subprocess.run(["git", "-C", str(ROOT), "status", "--porcelain", "--", "amr_ews.py",
                                     "exploratory_ecoff.py", "validation"], capture_output=True, text=True).stdout.strip())
        tags = subprocess.run(["git", "-C", str(ROOT), "tag", "--points-at", "HEAD"], capture_output=True, text=True).stdout.split()
        return {"commit": rev, "uncommitted_changes": dirty, "tags": tags}
    except OSError:
        return {"commit": None}


def cmd_select(counts_path, out):
    raw = pd.read_csv(counts_path)
    need = ["country", "pathogen", "year", "count"]
    low = {c.strip().lower() for c in raw.columns}
    has_drug = any(a in low for a in _ALIASES["antimicrobial"])
    df = _std_columns(raw, need + (["antimicrobial"] if has_drug else []))
    df = df[df.pathogen.isin(PATHOGENS) & ~df.country.isin(DEVELOPMENT)]
    df = df[df.year.between(*YEAR_RANGE)]
    rows = []
    keys = ["country", "pathogen"] + (["antimicrobial"] if has_drug else [])
    for k, g in df.groupby(keys):
        per = g.groupby("year")["count"].sum()
        run = longest_run(per.index[per >= MIN_ISOLATES])
        rows.append({**dict(zip(keys, k)), "years_with_30": int((per >= MIN_ISOLATES).sum()),
                     "run_start": run[0] if run else None, "run_end": run[-1] if run else None,
                     "run_length": len(run), "candidate": len(run) >= MIN_RUN})
    res = pd.DataFrame(rows).sort_values(keys)
    if not has_drug:
        res = res.loc[res.index.repeat(len(DRUGS))].assign(antimicrobial=list(DRUGS) * len(res))
        res["note"] = "counts are per species, not per drug; drug-level counts are rechecked from the MIC files"
    out.mkdir(parents=True, exist_ok=True)
    res.to_csv(out / "candidate_series.csv", index=False)
    print(res[res.candidate].to_string(index=False))
    print(f"\n{int(res.candidate.sum())} candidate series in {res[res.candidate].country.nunique()} countries; "
          f"saved to {out / 'candidate_series.csv'}")


def make_tables(df, year_range, exclude=DEVELOPMENT, min_run=MIN_RUN):
    tables, logs = {}, []
    df = df[~df.country.isin(exclude)]
    for (c, p, d), g in df.groupby(["country", "pathogen", "antimicrobial"]):
        key = (p, d, c)
        t, log = build_series(g, key, year_range, min_run)
        logs.append(log.assign(included=t is not None))
        if t is not None:
            tables[key] = t
    return tables, (pd.concat(logs, ignore_index=True) if logs else pd.DataFrame())


def write_all(results, out, log, prefix=""):
    ser, mil, alm, sta, neg = long_tables(results)
    log.to_csv(out / f"{prefix}series_years.csv", index=False)
    ser.to_csv(out / f"{prefix}series_values.csv", index=False)
    mil.to_csv(out / f"{prefix}milestones.csv", index=False)
    alm.to_csv(out / f"{prefix}alarms.csv", index=False)
    sta.to_csv(out / f"{prefix}alarm_status.csv", index=False)
    neg.to_csv(out / f"{prefix}series_summary.csv", index=False)
    perf = performance(mil, neg)
    perf.to_csv(out / f"{prefix}performance.csv", index=False)
    performance(mil, neg, by=("pathogen", "antimicrobial")).to_csv(out / f"{prefix}performance_by_series_type.csv", index=False)
    return mil, neg, perf


def cmd_run(out, files, workers):
    out.mkdir(parents=True, exist_ok=True)
    df = to_paper_schema(read_mic(files))
    dev = sorted(set(df.country) & set(DEVELOPMENT))
    manifest = {"run_at": datetime.now(timezone.utc).isoformat(timespec="seconds"), "git": git_state(),
                "inputs": [{"file": str(f), "sha256": sha256(f)} for f in files],
                "development_countries_dropped": dev,
                "settings": {"year_range": YEAR_RANGE, "min_isolates": MIN_ISOLATES, "min_run": MIN_RUN,
                             "history": HIST, "rho": RHO, "lr_sims": LR_SIMS, "window": WINDOW,
                             "ecoff": {f"{k[0]} | {k[1]}": v for k, v in ex.ECOFF.items()},
                             "harmonise": m.HARMONISE, "breakpoint": m.R_BREAKPOINT, "milestones": m.MILESTONES,
                             "pelt_config": CFG.label(), "fp_margin": FP_MARGIN, "min_countries": MIN_COUNTRIES}}
    if manifest["git"].get("uncommitted_changes") or "external-validation-v1" not in manifest["git"].get("tags", []):
        print("WARNING: not running from the frozen tag external-validation-v1 with a clean tree. "
              "Record this in the deviation log.", file=sys.stderr)
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2, default=str))

    tables, log = make_tables(df, YEAR_RANGE)
    print(f"{len(tables)} series included from {len({k[2] for k in tables})} countries")
    results = run_all(tables, workers)
    mil, neg, perf = write_all(results, out, log)
    H = hypothesis_tables(mil, neg)
    # Secondary: leave out 2025 (series rebuilt from 2004-2024, so they must again reach 10 years)
    tables24, log24 = make_tables(df, (YEAR_RANGE[0], 2024))
    if tables24:
        r24 = run_all(tables24, workers)
        mil24, neg24, _ = write_all(r24, out, log24, prefix="no2025_")
        H24 = hypothesis_tables(mil24, neg24, seed_offset=1)
        H24["analysis"] = "without 2025: " + H24["analysis"]
        H = pd.concat([H, H24[H24.analysis == "without 2025: all"]], ignore_index=True)
    H.to_csv(out / "hypotheses.csv", index=False)
    pd.set_option("display.width", 200)
    print(perf[["method", "series", "milestones", "detected", "sensitivity", "false_alarms",
                "eligible_years", "fa_per_100", "median_lead"]].to_string(index=False))
    print(H[["hypothesis", "analysis", "countries_with_milestone", "detected_a", "detected_b",
             "sign_test_p_one_sided", "fa_diff_per_100", "fa_diff_hi", "supported"]].to_string(index=False))


def cmd_check(data_path, out, workers):
    """Plan step 3. The development data must give the paper's results.
    (1) With the paper's random-number streams, alarms (years, change-point years, p-values) and the
        predictive performance must equal the paper's output files exactly.
    (2) With the per-series streams used for validation, the alarm years and every count in the
        performance tables must also equal the paper's (only Monte Carlo p-values may differ)."""
    out.mkdir(parents=True, exist_ok=True)
    df = m.load(data_path)
    tables, log = make_tables(df, m.YEARS, exclude=())
    order = [k for k in m.combos() if k in tables]
    problems = []
    if len(order) != 8:
        problems.append(f"expected 8 development series, found {len(order)}")
    for k in order:
        ref = m.count_table(df[(df.pathogen == k[0]) & (df.antimicrobial == k[1]) & (df.country == k[2])], k[1])
        if not tables[k].equals(ref):
            problems.append(f"count table differs from amr_ews.count_table: {k}")
    tables = {k: tables[k] for k in order}
    out_dir = ROOT / "output"
    pa = pd.read_csv(out_dir / "primary_alarms.csv")
    pp = pd.read_csv(out_dir / "primary_performance.csv")
    xa = pd.read_csv(out_dir / "exploratory_alarms.csv")
    xa = xa[np.isclose(xa.rho, RHO)]
    xp = pd.read_csv(out_dir / "exploratory_performance.csv")
    xp = xp[np.isclose(xp.rho, RHO)]
    feat_of = {"C": "P90", "D": "R"}
    meas_of = {"A": "NWT", "B": "R"}
    report = []
    for mode in ("paper", "series"):
        res = run_all(tables, workers, rng_mode=mode)
        ser, mil, alm, sta, neg = long_tables(res)
        alm["combination"] = [m.short((p, d, c)) for p, d, c in zip(alm.pathogen, alm.antimicrobial, alm.country)]
        perf = performance(mil, neg)
        for meth in METHODS:
            mine = alm[alm.method == meth].copy()
            if meth in feat_of:
                ref = pa[pa.feature == feat_of[meth]].rename(columns={"gate_p": "p"})
            else:
                ref = xa[xa.measure == meas_of[meth]].rename(columns={"series": "combination"})
            keycols = ["combination", "alarm_year", "cp_year"]
            pcol = "gate_p" if meth in feat_of else "p"
            a = mine[keycols + [pcol]].rename(columns={pcol: "p"}).sort_values(keycols).reset_index(drop=True)
            b = ref[keycols + ["p"]].sort_values(keycols).reset_index(drop=True)
            same_alarms = a[keycols].astype(str).equals(b[keycols].astype(str))
            same_p = same_alarms and np.allclose(a.p.values.astype(float), b.p.values.astype(float), rtol=1e-12, atol=0)
            row = perf[perf.method == meth].iloc[0]
            if meth in feat_of:
                r = pp[(pp.feature == feat_of[meth]) & (pp.window == "predictive")].iloc[0]
                paper_counts = (int(r.events), int(r.detected), int(r.alarms_fp), int(r.neg_years), int(r.tn_years), r.median_lead)
            else:
                r = xp[xp.measure == meas_of[meth]].iloc[0]
                paper_counts = (int(r.events), int(r.detected), int(r.false_alarms), int(r.neg_years), int(r.tn_years), r.median_lead)
            my_counts = (int(row.milestones), int(row.detected), int(row.false_alarms), int(row.eligible_years),
                         int(np.round(row.specificity * row.eligible_years)), row.median_lead)
            same_counts = my_counts[:5] == paper_counts[:5] and np.isclose(my_counts[5], paper_counts[5], equal_nan=True)
            report.append({"streams": mode, "method": meth, "alarms_match": same_alarms, "p_values_match": same_p,
                           "counts_match": same_counts, "paper": paper_counts, "script": my_counts,
                           "paper_alarms": len(b), "script_alarms": len(a)})
            need = [same_alarms, same_counts] + ([same_p] if mode == "paper" else [])
            if not all(need):
                problems.append(f"{mode} streams, method {meth}: alarms {same_alarms}, p {same_p}, counts {same_counts}")
                print(f"\n--- {mode} {meth}: script\n{a}\n--- paper\n{b}")
    R = pd.DataFrame(report)
    R.to_csv(out / "check_report.csv", index=False)
    log.to_csv(out / "check_series_years.csv", index=False)
    print(R.to_string(index=False))
    print("\nCounts are (milestones, detected, false alarms, eligible years, true-negative years, median lead).")
    if problems:
        print("\nCHECK FAILED:\n  " + "\n  ".join(problems))
        sys.exit(1)
    print("\nCHECK PASSED: the script reproduces the paper's development results.")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("select"); s.add_argument("counts"); s.add_argument("out")
    r = sub.add_parser("run"); r.add_argument("out"); r.add_argument("files", nargs="+")
    c = sub.add_parser("check"); c.add_argument("data"); c.add_argument("out")
    for p in (r, c):
        p.add_argument("--workers", type=int, default=None)
    a = ap.parse_args()
    if a.cmd == "select":
        cmd_select(a.counts, Path(a.out))
    elif a.cmd == "run":
        cmd_run(Path(a.out), [Path(f) for f in a.files], a.workers)
    else:
        cmd_check(a.data, Path(a.out), a.workers)


if __name__ == "__main__":
    main()
