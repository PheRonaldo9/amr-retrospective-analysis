# MIC-percentile change point detection as an early warning of carbapenem resistance

Code for the Wellcome Open Research article (Vivli AMR Open Data Reuse Data
Challenge). ATLAS data (Pfizer) from the Vivli AMR Register, 2012–2023:
*E. coli* and *K. pneumoniae* × imipenem and meropenem × Israel and South Africa.

## Method
- Yearly 75th/90th percentile MICs (primary; 95th exploratory), interpolated
  within dilution intervals, after harmonising every year to a common reported
  MIC range. Comparator: % resistant (CLSI R ≥ 4 mg/L).
- PELT (`ruptures`, L2 cost, `jump=1`, min segment 2 years), penalty
  2σ²log n from bootstrap sampling variance; upward shifts only.
- **Prospective alarms**: each year uses only data up to that year; an alarm
  needs a new upward change point that passes a permutation test of the shift.
- Outcomes: first sustained crossing of 5/10/20% resistant. Sensitivity,
  specificity, false alarms, lead time (exact 95% CIs), pooled over 8 series.
- Robustness: bootstrap of the whole procedure (200 replicates) and a
  96-specification grid of analysis choices.

## Exploratory analysis
Added after the primary results were known. `exploratory_ecoff.py` tracks % non-wild-type
(MIC above the EUCAST ECOFF) with a count-based change detector, and estimates false-alarm
rates for all procedures in simulated series with no trend.

## Run
```bash
pip install -r requirements.txt
python run_analysis.py data.csv output figures 200   # ~80 s
python verify.py data.csv output                     # independent checks
python reproduce_v1.py data.csv 5                    # earlier draft's method (ruptures default jump=5)
```

```bash
python exploratory_ecoff.py data.csv output 200 500  # ~6 min on 12 cores
python plot_exploratory.py output figures
python verify_exploratory.py data.csv output
```

## Main outputs
| File | Content |
|---|---|
| `output/primary_performance.csv` | Prospective sensitivity/specificity/false alarms/lead |
| `output/primary_alarms.csv` | Every alarm, its change point and permutation p |
| `output/paired_leads.csv` | Lead per milestone: P75, P90, P95, %R |
| `output/bootstrap_procedure_performance.csv` | Bootstrap of the procedure |
| `output/multiverse_performance.csv` | 96 analysis specifications |
| `output/retrospective_change_points.csv` | Full-series change points, p, stability |
| `output/exploratory_performance.csv` | Exploratory: milestones detected by assumed overdispersion |
| `output/exploratory_false_alarms.csv` | Simulated false-alarm rates, all procedures |

## Data (not included in this release)
This release contains code, the validation plan, logs and summary results only. The ATLAS
surveillance data (Pfizer) are not redistributed here while the ATLAS terms of use are being
confirmed (`validation/TERMS_CHECK.md`). Files that hold ATLAS MIC counts or country-by-year
values (`data.csv`, `output/feature_series.csv`, `output/exploratory_series.csv`, validation
counts and `series_values`/`series_years` tables) are therefore omitted.

- **Development data (South Africa, Israel, 2012–2023):** request ATLAS from the Vivli AMR
  Register (https://amr.vivli.org) and aggregate it to one row per pathogen, antimicrobial, year,
  country and MIC value with columns `pathogen, antimicrobial, year, country,
  mic_value_mg_per_L, isolate_count_absolute` (saved as `data.csv`).
- **Validation data (32 countries):** export "MIC Distribution" reports from
  https://atlas-surveillance.com (registration required) as described in
  `validation/raw/COLLECTION_LOG.md`, convert them with `validation/convert_atlas_export.py`, and
  check them against the SHA-256 checksums in that log.

Cite the data as: Pfizer. ATLAS (Antimicrobial Testing Leadership and Surveillance).
https://atlas-surveillance.com [Registration required].

## Earlier version
The first version of this analysis (July 2025) is in the commit history (`d415d07`).
It is superseded: its change points depended on the `ruptures` default `jump=5`,
which allowed only 2017 or 2022 in these series, and it scored them using data from
after the events. `reproduce_v1.py` reproduces the earlier draft's method.

## License
MIT (see `LICENSE`).

## External validation (pre-specified, run once)
`validation/External_validation_plan.md` was frozen (tag `external-validation-v1`) before any
validation data were obtained. `validation/validate_external.py` carries it out: `select` chooses
series from isolate counts, `run` analyses the MIC distributions, and `check` confirms the script
reproduces the paper's results on the development data. Results of the single run (112 series,
32 countries; neither hypothesis supported) are in `validation/results/RESULTS.md`; a repeat run
gave byte-identical output. Collection details and deviations are in `validation/counts/` and
`validation/raw/COLLECTION_LOG.md`.
