# MIC-percentile change-point detection as an early warning of carbapenem resistance

Code and results for the Wellcome Open Research article (Vivli AMR Surveillance Data Challenge).
Main analysis: *E. coli* and *K. pneumoniae*, imipenem and meropenem, 114 series in 29 countries, 2012–2023.

**Result:** percentile shifts gave no earlier warning than the percentage of resistant isolates, but raised fewer false alarms.

## Data
Everything comes from one file, the isolate-level ATLAS release `2025_03_11 atlas_antibiotics.xlsx`
(SHA-256 `988d17c3172df5b9519fe7bf0f56e9de31d2c8d3ed4fd09ea64fb2285d294bd0`).
It is not included here. Registered users of the Vivli AMR Register (https://amr.vivli.org) can obtain it under its terms of use.

## Reproduce the results
```bash
pip install -r requirements.txt
python3 build_data.py "2025_03_11 atlas_antibiotics.xlsx" counts            # yearly MIC counts
mkdir -p results
python3 analysis_v2.py counts results                                       # main analysis, ~15 min on 8 cores
python3 supplementary.py "2025_03_11 atlas_antibiotics.xlsx" results        # Table 4, TEST against INFORM, post hoc result
python3 plot_v2.py counts results figures                                   # Figures 1–4
python3 verify_v2.py "2025_03_11 atlas_antibiotics.xlsx" counts results     # independent checks from the isolates
```
The files in `results` should match those in `output_v2`. Each step that reads the Excel file takes a few minutes.

`build_data.py` writes two files: `atlas_counts_main.csv` (without the TEST programme, used for the main analysis) and
`atlas_counts_all.csv` (all programmes, used for the "all programmes pooled" subset). `programme_comparison.csv` shows why TEST is left out.

## Code
| File | Purpose |
|---|---|
| `build_data.py` | Isolates to yearly MIC counts |
| `amr_ews.py` | P75, P90, %R, milestones, PELT with the permutation test, scoring |
| `exploratory_ecoff.py` | ECOFFs and the count-based detector |
| `analysis_v2.py` | Series, tiers, pooled results, 96 specifications, resampling, simulation |
| `supplementary.py` | Results not produced by `analysis_v2.py` |
| `plot_v2.py` | Figures |
| `verify_v2.py` | Independent checks |
| `analysis_protocol_v2.md` | Protocol, with its limits: it was not blind |

## Where each result is
| Article | File in `output_v2` |
|---|---|
| Table 1, Figure 1 | `tiers.csv` (Figure 1 also uses the yearly counts) |
| Figure 2 | `yearly.csv`, `alarms.csv` |
| Table 2, Table 3, Figure 3 | `performance.csv`, `paired.csv` |
| Table 4 | `genotype.csv` |
| Figure 4 | `specifications.csv` |
| 67 milestones, 50 assessable | `milestones.csv` |
| 11 and 13 of 37 milestones (post hoc) | `posthoc_milestones.csv` |
| Resampling; series with no trend | `bootstrap.csv`; `simulation.csv` |

`series.csv` holds the counts per series. Files starting with `allprog_` are for all programmes pooled.

## Earlier versions
This repository holds the final analysis only. An earlier two-country analysis and its external validation (run on 28 December 2026;
neither hypothesis was supported) are superseded. They are kept in release v2.0.0, archived at https://doi.org/10.5281/zenodo.25711951.

## License
MIT (see `LICENSE`).
