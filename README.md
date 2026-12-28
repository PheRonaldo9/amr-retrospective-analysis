# MIC-percentile change point detection as an early warning of carbapenem resistance

Code for the Wellcome Open Research article (Vivli AMR Open Data Reuse Data Challenge).

## Current analysis: all countries, one source (v2)
Everything in the article comes from the isolate-level ATLAS release
`2025_03_11 atlas_antibiotics.xlsx` (Vivli AMR Register),
SHA-256 `988d17c3172df5b9519fe7bf0f56e9de31d2c8d3ed4fd09ea64fb2285d294bd0`.
The protocol, written before any resistance result was calculated, is in
`analysis_protocol_v2.md`; it supersedes the two-country analysis and the website-based
external validation described below.

```bash
python3 build_data.py "2025_03_11 atlas_antibiotics.xlsx" atlas_counts_main.csv  # yearly MIC counts
python3 analysis_v2.py <counts dir> output_v2        # main, spec, boot, sim (~15 min on 8 cores)
python3 plot_v2.py <counts dir> output_v2 figures_v2
python3 verify_v2.py <isolate file> <counts dir> output_v2   # independent checks from the isolates
```

- Countries are tiered by data availability alone (Tier 1: 10+ consecutive years with >=30
  isolates). Tier 1 is the main analysis: 114 series, 29 countries, 2012-2023.
- `output_v2/performance.csv` and `paired.csv` hold the pooled results and the comparisons;
  `tiers.csv` lists every series and its tier; `genotype.csv` relates carbapenemase genes to MIC.
- The TEST programme is excluded from the main analysis (`programme_comparison.csv` shows why)
  and included in the "all programmes pooled" subset.

## Earlier analysis (two countries) and its external validation
Kept for reference; superseded by the above. ATLAS data (Pfizer) from the Vivli AMR Register, 2012–2023:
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

## External validation (planned, not yet run)
`validation/External_validation_plan.md` sets out a test of the methods on ATLAS countries other than South Africa and Israel. `validation/validate_external.py` carries it out:
`select` chooses series from isolate counts, `run` analyses downloaded MIC distributions, and `check` confirms the script reproduces the paper's results on the development data.
