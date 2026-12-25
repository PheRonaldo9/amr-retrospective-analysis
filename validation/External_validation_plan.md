# External validation plan: early warning of carbapenem resistance in new countries

Version 1, written 25 December 2026, before any data from the validation countries were downloaded or viewed.
Status: **frozen on 25 December 2026** in the commit tagged `external-validation-v1`, before any validation data were downloaded. The co-authors had not yet reviewed it; any change they ask for is made under section 9 (deviation log) and does not move the tag.

## 1. Why this test
In the development data (South Africa and Israel, 2012–2023), the share of non-wild-type isolates monitored with a count-based detector (method A) predicted 4 of 6 resistance milestones. The share resistant, monitored the same way (method B), predicted 3 of 6. That analysis was designed after the data had been seen, and it rests on six milestones from one country. This plan tests the same methods, unchanged, on countries the project has not analysed.

## 2. Hypotheses
- **H1 (primary).** Method A detects more resistance milestones 1–3 years ahead than method B, without more false alarms.
- **H2 (secondary).** The paper's primary method, P90 with PELT (method C), detects more milestones than the share resistant with PELT (method D).

## 3. Data
- **Source:** ATLAS (Pfizer), via the "MIC Distribution" and "Isolate Population" reports on https://atlas-surveillance.com. The South African MIC export used in the paper was checked against these reports (41 of 41 species–drug–year rows matched).
- **Pathogens and drugs:** *K. pneumoniae* and *E. coli*; imipenem and meropenem.
- **Years:** 2004–2025.
- **Countries:** every country available on the site, except South Africa and Israel (used to develop the methods). US isolates are not available on the site.
- **Unit of analysis:** a series, meaning one country, pathogen and drug, with yearly MIC counts.

## 4. Which series are included
These rules use isolate counts only, never resistance results.
1. A country-year counts if at least 30 isolates were tested with that drug (the paper's threshold).
2. A year is treated as missing if its lowest reported MIC is above the ECOFF, because wild-type and non-wild-type isolates then cannot be told apart. No upper check is needed: harmonisation puts every isolate at 8 mg/L or more into one bin above the 4 mg/L breakpoint.
3. Each series uses its longest run of consecutive years that count. If two runs are equally long, the most recent is used.
4. A series is included if that run is at least 10 years long.
5. Every included series is analysed and reported, including those with no milestone, because they still contribute to false-alarm rates.

Counts are taken before any MIC distributions are downloaded. If the count report gives isolates per species rather than per drug, it is used only to choose what to download; rules 1–4 are then applied to the per-drug counts in the MIC files. Rules 1–4 use only isolate numbers and the lowest MIC reported, never resistance. If a count view also shows resistance figures (for example, a phenotype panel), this is recorded in the deviation log.

## 5. Measures and methods (all fixed from the paper)
| | Measure | Detector |
|---|---|---|
| A | % non-wild-type: MIC above the EUCAST ECOFF | Count-based binomial likelihood ratio |
| B | % resistant: MIC ≥4 mg/L | Count-based binomial likelihood ratio |
| C | 90th percentile of log2 MIC | PELT with permutation test (primary configuration) |
| D | % resistant | PELT with permutation test (primary configuration) |

- **ECOFFs (EUCAST, accessed 25 December 2026),** fixed even if EUCAST later revises them: *K. pneumoniae* meropenem 0.125 and imipenem 1 mg/L; *E. coli* meropenem 0.06 and imipenem 0.5 mg/L.
- **Resistance:** CLSI breakpoint of 4 mg/L for both drugs, held constant over time.
- **MIC range harmonisation:** imipenem 0.12–8 mg/L, meropenem 0.06–8 mg/L, as in the paper.
- **Count-based detector:** assumed overdispersion ρ = 0.005. The 5% error rate is split equally over the yearly looks in each series, so longer series use a stricter threshold per look. After an alarm, monitoring restarts at the estimated change point.
- **Common to all methods:** 5 years of history before the first look; each year uses only data up to that year.
- **Random numbers:** each series and method has its own random-number stream, seeded from the paper's seed and the series name, so a series' result does not depend on which other series are included. Only the simulated p-values depend on it.

## 6. Outcomes
- **Milestone:** the first year the share resistant crosses 5%, 10% or 20% and stays at or above it the following year (or it is the last year). A threshold already reached in a series' first year is not counted.
- **Correct warning:** an alarm 1–3 years before a milestone.
- **False alarm:** an alarm with no milestone 1–3 years later, in a year when a milestone was still possible, and with 3 years of follow-up available.
- **Measures reported for each method:**
  - sensitivity (milestones correctly warned of / assessable milestones), with exact 95% confidence intervals;
  - false alarms per 100 eligible surveillance-years, and specificity (eligible years: at least 5 years into the series, a milestone still possible, 3 years of follow-up, and no milestone 1–3 years later);
  - median lead time.

## 7. Analysis
- **H1, primary test.** For each country, calculate milestones detected by A minus milestones detected by B. Apply a one-sided exact sign test across countries (α = 0.05), leaving out countries with a difference of zero. Counting by country allows for the two drugs and two pathogens in one country being related.
- **H1, false-alarm condition.** A's false-alarm rate must not exceed B's by more than 2 per 100 surveillance-years. The 95% confidence interval for the difference comes from 2,000 bootstrap resamples of countries.
- **H1 is supported only if both the primary test and the false-alarm condition are met.**
- **H2:** the same analysis for C against D.
- **Secondary analyses:**
  - milestone-level exact McNemar test (two-sided);
  - *K. pneumoniae* only;
  - each drug separately;
  - first crossings of 5% only;
  - lead time;
  - leaving out 2025.
- **Too few events.** If fewer than 6 countries have an assessable milestone, H1 and H2 are reported descriptively, with no test.

## 8. Procedure
1. **Co-authors review this plan.**
2. **Write the validation script** (`validation/validate_external.py`). It reuses `amr_ews.py` and `exploratory_ecoff.py` and changes only what new countries require: series-specific year ranges and series lengths.
3. **Check the script.** Run on the South Africa and Israel data with years fixed to 2012–2023, it must reproduce the paper's results exactly: the primary performance tables and the exploratory Table 7.
   *Done 25 December 2026* (`python3 validation/validate_external.py check data.csv <dir>`): all 8 development series were rebuilt identically. With the paper's random-number streams, every alarm, p-value and count matched for methods A–D. With the per-series streams used for validation, every alarm and count matched; only simulated p-values differed. The script was also run end to end on made-up data in the ATLAS format.
4. **Freeze.** Commit the plan and script, tag the commit `external-validation-v1`, and record the commit hash here. Pushing the tag to GitHub gives a public timestamp.
   *Done 25 December 2026:* commit `a7c5c9b732a3108df73e5768f01b5c04365d8de9`, tag `external-validation-v1`, pushed to GitHub the same day. The validation run uses the files as they are in that commit; this note was added afterwards.
5. **Collect counts:** download isolate counts, apply the rules in section 4, and save the list of included series.
6. **Collect MIC data:** download MIC distributions for the included series only. Save the files unchanged in `validation/raw/`, with download dates and SHA-256 checksums.
7. **Run the frozen script once,** and report all results.

## 9. Deviations
No setting in section 5 may be tuned after step 4, including ρ, the ECOFFs, the windows, the minimum history and the thresholds. Any change is recorded in a dated deviation log with its reason, and results are reported both as planned and as changed.

## 10. How results will be interpreted
- **If H1 is supported,** non-wild-type monitoring can be presented as validated in other countries using ATLAS data.
- **If not,** that is reported as a negative result, and the non-wild-type analysis in the paper stays exploratory.
- **In either case, all series and all four methods are reported.**

## 11. Limitations stated in advance
- **Same programme:** the validation data come from the same surveillance programme (ATLAS), so this tests other countries, not other laboratories or methods.
- **Time overlap:** the years overlap with the development period.
- **Sampling:** ATLAS samples selected sites, which change over time, so country rates are not population estimates.
- **Annual data:** lead times shorter than a year cannot be measured.

## 12. Terms of use
Before results are published, the authors will check that the ATLAS website's Terms & Conditions allow the downloaded data to be analysed, published and shared. Data will be cited as the site asks.
