# External validation: results (plan step 7)

**Run:** 28 December 2026, 10:50–10:52 EAT, once. It ran from a clean checkout of tag `external-validation-v1` (commit `a7c5c9b`, no uncommitted changes), on `validation/raw/atlas_mic_long.csv` (SHA-256 `85331cc0…bbda`), with `python3 validation/validate_external.py run`. Details are in `manifest.json`; the console output is in `run_log.txt`.
**Data:** 112 series (country × pathogen × drug) in 32 countries, 2004–2025, with 10–20 usable years each. They contain 80 resistance milestones, of which 65 are assessable (at least 5 years of history before the year of warning) and 15 are not.

## Main result
**Neither hypothesis was supported.** As the plan requires, this is reported as a negative result, and the non-wild-type analysis in the paper stays exploratory.

### H1: non-wild-type (A) against % resistant (B), both with the count-based detector
- **Milestones warned of:** A 8 of 65 (12%); B 12 of 65 (18%).
- **Sign test across countries:** of 19 countries with a milestone, A did better in 5, B in 3, and 11 were tied (one-sided p = 0.36). The test was not met.
- **False-alarm condition:** A's rate minus B's was +0.16 per 100 surveillance-years (95% CI −1.28 to +1.64), within the 2-per-100 margin. This condition was met.
- **H1 was not supported,** because the primary test failed.

### H2: P90 with PELT (C) against % resistant with PELT (D)
- **Milestones warned of:** C 12 of 65 (18%); D 18 of 65 (28%).
- **Sign test:** C did better in 3 countries, D in 5, and 11 were tied (one-sided p = 0.86). The test was not met.
- **False alarms:** C had **fewer** false alarms than D: −4.2 per 100 surveillance-years (95% CI −5.8 to −2.7).
- **H2 was not supported.**

## Performance of each method (1–3-year warning window)
| Method | Detected / milestones | Sensitivity (95% CI) | False alarms / eligible years | Per 100 years | Specificity (95% CI) | Median lead (years) |
|---|---|---|---|---|---|---|
| A: % non-wild-type, count-based detector | 8 / 65 | 12% (5–23) | 25 / 637 | 3.9 | 96.1% (94.3–97.4) | 2.0 |
| B: % resistant, count-based detector | 12 / 65 | 18% (10–30) | 24 / 637 | 3.8 | 96.2% (94.4–97.6) | 2.0 |
| C: P90, PELT | 12 / 65 | 18% (10–30) | 14 / 637 | 2.2 | 97.8% (96.3–98.8) | 2.0 |
| D: % resistant, PELT | 18 / 65 | 28% (17–40) | 41 / 637 | 6.4 | 93.6% (91.4–95.3) | 3.0 |

## Secondary analyses (all as planned)
| Analysis | H1: A vs B detected | H1 one-sided p | H2: C vs D detected | H2 one-sided p | McNemar, all (A/B only; C/D only) |
|---|---|---|---|---|---|
| All | 8 vs 12 | 0.36 | 12 vs 18 | 0.86 | 5/9, p = 0.42; 4/10, p = 0.18 |
| *K. pneumoniae* only | 6 vs 6 | 0.23 | 10 vs 13 | 0.77 | |
| Imipenem only | 3 vs 6 | 0.88 | 5 vs 9 | 0.94 | |
| Meropenem only | 5 vs 6 | 0.50 | 7 vs 9 | 0.77 | |
| 5% milestones only | 4 vs 4 | 0.50 | 2 vs 6 | 0.94 | |
| Without 2025 | 7 vs 8 | 0.25 | 11 vs 17 | 0.91 | |

- **Lead times:** medians were 2–3 years for all methods.
- **H1 false-alarm difference:** within the 2-per-100 margin in every subgroup.
- **H2 false-alarm difference:** favoured C (fewer false alarms) in every subgroup.

## How this compares with the development data (South Africa and Israel)
- **Sensitivity was much lower in new countries.** In development, A predicted 4 of 6 milestones, B 3 of 6, C 3 of 6 and D 3 of 6; here the methods detected 12–28%. False alarms rose from none in 30 surveillance-years to 2–6 per 100.
- **Facts relevant to explaining this** (the reasons themselves have not been investigated):
  - 15 of the 80 milestones came too early in a series to be assessable;
  - 53 of the 65 assessable milestones were in *K. pneumoniae*;
  - most series are 14 years long (2012–2025), so the first possible warning is in 2016.
- **The development advantage of non-wild-type monitoring (A over B) did not carry over.**
- **One consistent finding:** P90 with PELT (C) gave the fewest false alarms of the four methods, both in development and here, with sensitivity equal to the count-based % resistant detector (B).

## Files
- **Tables:**
  - `performance.csv`, `performance_by_series_type.csv` and `hypotheses.csv`;
  - `milestones.csv` (one row per milestone and method);
  - `alarms.csv` and `alarm_status.csv`;
  - `series_summary.csv`, `series_values.csv` and `series_years.csv`.
- **Without 2025:** the same tables with the prefix `no2025_`.

## Deviations
These are recorded in `../counts/COLLECTION_LOG.md` and `../raw/COLLECTION_LOG.md`. A first attempt to start this run failed before Python started (the shell had no `time` command); no analysis ran in that attempt.

## Repeat run (28 December 2026)
A second run from a clean checkout of tag `external-validation-v1` on the same input gave byte-identical output for all 17 result tables.

## Archive
Code-only release v1.0.0 (no ATLAS data files): https://doi.org/10.5281/zenodo.25710402
