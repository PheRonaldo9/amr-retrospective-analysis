# Count collection log (plan step 5)

**Date:** counts taken 25 December 2026 (committed 28 December 2026), after the freeze (tag `external-validation-v1`, commit `a7c5c9b`).
**Site:** https://atlas-surveillance.com, data last updated 7 September 2026.
**No MIC distributions or resistance results for any validation country were viewed or downloaded in this step.**

## How the counts were taken
- **Report:** Antibacterials, Database, "Study Status", Count = "Number of Isolates", Group By = Country, View By = Continent, Continent = All.
- **Filters:** all locations, years 2004–2025, all specimen sources, wards and ages. Dataset: ATLAS.
- **Runs:** four runs, one per pathogen and drug (*E. coli* with imipenem, *E. coli* with meropenem, *K. pneumoniae* with meropenem, *K. pneumoniae* with imipenem).
- **Extraction:** the tables were read from the page (not downloaded as a file).
  - Each run's title was checked to confirm the pathogen, the drug and "Number of Isolates".
  - The saved file matched the page exactly: total isolates and a year-weighted checksum per run.
- **What the counts are:** isolates tested with that drug.
  - Check: for South Africa and Israel (development data), all 120 species–drug–year counts equal those in the paper's `data.csv`.
- **Blank cells:** a blank value in `atlas_study_status_raw.txt` means that continent's table had no column for that year (no isolates). It is not written to `atlas_counts.csv`.

## Files
| File | SHA-256 |
|---|---|
| `atlas_study_status_raw.txt` (as read: pathogen, drug, country, counts for 2004–2025) | `697504f3b7a5383a3de890cc16577d4c5813dacd168f334fbd7e98f959908e33` |
| `atlas_counts.csv` (long format) | `ebcd664724bf8669672209e3931da0cd1c41a06b26f537474cedbcb6f4b9175e` |
| `candidate_series.csv` (output of `validate_external.py select`) | `e6683e5b2ad11d3982516564d97fd5895f6104857e725d438e56a583f5e4c89b` |

## Result
- **Candidate series:** 112 in 32 countries reach at least 10 consecutive years with 30 or more isolates. South Africa and Israel are excluded, as planned.
- **By pathogen and drug:** *E. coli* imipenem 27, *E. coli* meropenem 32, *K. pneumoniae* imipenem 26, *K. pneumoniae* meropenem 27.
- **Countries:** Argentina, Australia, Belgium, Brazil, Canada, Chile, China, Colombia, Croatia, Czech Republic, France, Germany, Greece, Guatemala, Hungary, Ireland, Italy, Japan, Kuwait, Mexico, Netherlands, Philippines, Poland, Portugal, South Korea, Spain, Switzerland, Taiwan, Thailand, Turkey, United Kingdom, Venezuela.
- **Next:** MIC distributions are downloaded for these series only (step 6). Rules 1–4 are then reapplied from the MIC files, including the lowest-MIC check, which cannot be applied from counts.

## Deviation log entries
1. **Login dashboard.** After sign-in, the ATLAS dashboard shows global resistance rates for six pathogens, 2021–2025 (for example, global meropenem %R in *E. coli* and *K. pneumoniae*). These are pooled across all countries, not by country. No country-level resistance was seen. Recorded as required by section 4 of the plan.
2. **Count report.** The plan named the "Isolate Population" report. "Study Status" was used instead, because it gives isolates per country and year for a chosen pathogen and drug without showing MIC or susceptibility results. Its side panel shows only pathogen, specimen source, ward, age, continent, country and year totals.
