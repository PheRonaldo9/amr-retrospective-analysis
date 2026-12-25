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

## Run
```bash
pip install -r requirements.txt
python run_analysis.py data.csv output figures 200   # ~80 s
python verify.py data.csv output                     # independent checks
python reproduce_v1.py data.csv 5                    # earlier draft's method (ruptures default jump=5)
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

## Data
ATLAS is available to registered users of the Vivli AMR Register
(https://amr.vivli.org) under its terms of use; `data.csv` holds the aggregated
MIC counts derived from it.

## Earlier version
The first version of this analysis (July 2025) is in the commit history (`d415d07`).
It is superseded: its change points depended on the `ruptures` default `jump=5`,
which allowed only 2017 or 2022 in these series, and it scored them using data from
after the events. `reproduce_v1.py` reproduces the earlier draft's method.

## License
MIT (see `LICENSE`).
