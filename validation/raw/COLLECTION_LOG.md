# MIC data collection log (plan step 6)

**Date:** 28 December 2026, after the freeze (tag `external-validation-v1`, commit `a7c5c9b`) and after the candidate series were committed (`25a9587`).
**Site:** https://atlas-surveillance.com, data last updated 7 September 2026. Breakpoint standard shown by the site: CLSI 2026 (not used by the analysis, which uses 4 mg/L throughout).
**The analysis (plan step 7) has not been run.**

## How the data were collected
- **Report:** Antibacterials, Database, "MIC Distribution". Expand = "Antibacterial by Year", View By = Country.
- **Filters:** years 2004–2025, all specimen sources, wards and ages. Locations: only the candidate countries for that pathogen and drug (`../counts/candidate_series.csv`).
- **Exports:** one Excel export ("Excel Spreadsheet") per pathogen and drug. Each export was saved by the user through the browser's save dialog, then moved here unchanged and renamed.
- **The 30-table limit:** the page shows at most 30 country tables. The *E. coli* meropenem export nonetheless contains all 32 countries; its totals were checked against the page (30 countries) plus a separate run for the United Kingdom and Venezuela.

| File | Pathogen, drug | Countries | SHA-256 |
|---|---|---|---|
| `EC_IPM_all27.xlsx` | *E. coli*, imipenem | 27 | `865a2b3237ccd3c18f0de72bd357a13cd9dd8b8ef3182e5dfcfb83ca3442bbda` |
| `EC_MEM_all32.xlsx` | *E. coli*, meropenem | 32 | `fd644cb7620301a1616dd9f9859133af531316eac9e1a16e63d7ba9098ad55ee` |
| `KP_IPM_all26.xlsx` | *K. pneumoniae*, imipenem | 26 | `1d8d2be943fa277a8dec9c28bc0c9f0917a611906761601345bd295a673bf85c` |
| `KP_MEM_all27.xlsx` | *K. pneumoniae*, meropenem | 27 | `fab276ac75e92b82b1ce7f33e385d9d476e4b7dc89acedc498920b760bd1e767` |
| `KP_MEM_B_UK_Venezuela.xlsx` | *K. pneumoniae*, meropenem (UK and Venezuela only; first export, kept as a check) | 2 | `3a92229d0d01c5e18715d25427fcc6b63eebaad7ddbec7f1ce95bcbef341dbfa` |

## Converted data
- **`atlas_mic_long.csv`** (10,912 rows; SHA-256 `85331cc05a4b5e1ab0470c55bfccf6f247de13ab9f490b58a7f2b6ba4a3dab0b`) is the input for `validate_external.py run`. It was produced by:
  ```
  python3 validation/convert_atlas_export.py "Escherichia coli" validation/raw/EC_IPM_all27.xlsx validation/raw/EC_MEM_all32.xlsx --out ec.csv
  python3 validation/convert_atlas_export.py "Klebsiella pneumoniae" validation/raw/KP_IPM_all26.xlsx validation/raw/KP_MEM_all27.xlsx --out kp.csv
  ```
  The two outputs were then concatenated.
- **`convert_atlas_export.py`** (SHA-256 `f871f8f25cee7dc2a9462097b9b04e576a6c0ce6c0aad542a5b5c557127bc6ac`) reads only the "Absolute" sheet. It stops with an error if any country-year's MIC counts do not add up to that row's N.

## Checks (all passed)
1. **Export against page:** for every export, the total isolates per country equal those shown on the page.
2. **MIC data against counts:** all 1,970 country–pathogen–drug–year totals in the MIC data equal the Study Status counts collected on 25 December (`../counts/atlas_counts.csv`).
3. **Duplicate export:** the UK and Venezuela data in `KP_MEM_B_UK_Venezuela.xlsx` are identical to those in `KP_MEM_all27.xlsx`.
4. **Series rules from the MIC files** (plan section 4: at least 30 isolates per year, lowest reported MIC at or below the ECOFF, longest consecutive run of at least 10 years):
   - all 112 candidate series are included, in 32 countries;
   - no country-year fails the lowest-MIC rule;
   - series lengths are 10–20 years (median 14);
   - outputs: `included_series.csv` (SHA-256 `182f888aee30fa2894bc54ece7e215f188dd9c3ff5d266309291521422a6f4ba`) and `series_years_from_mic.csv` (`66d0602392cafe060f665c188c74968b48d7d4bddbb8b516eb5edf79debdffaa`).
5. **Development data still reproduced:** `validate_external.py check` passed again on 28 December (same library versions: ruptures 1.1.10, numpy 1.24.2, scipy 1.10.1, pandas 1.5.3).

## Deviation log entries
1. **Converter written after the freeze.** The site's export layout (one block per country, pathogen not named in the file) was only known at collection time, so `convert_atlas_export.py` was written after the freeze. It reshapes the data only and changes no analysis setting. The frozen `validate_external.py` was not changed.
2. **Collection method.** The plan said "download MIC distributions for the included series only". Each export covered all candidate countries for one pathogen and drug at once, rather than one file per series. The content is the same.
3. **What was seen during collection.** Results were not looked at deliberately, but these appeared on screen while the pages were being operated:
   - the layout was worked out on South Africa (development data);
   - one screenshot showed part of the *E. coli* meropenem table for Chile;
   - one screenshot showed part of the *K. pneumoniae* meropenem table for Argentina;
   - pooled yearly MIC distributions across all selected countries were shown before the country view was applied;
   - twice, after the browser pane was resized, the page switched to the "Susceptibility" report. It showed pooled *K. pneumoniae* meropenem susceptibility for the United Kingdom and Venezuela combined, 2004–2025 (4.51% resistant).
   No milestones, alarms or method results were computed or viewed.
4. **Session expiry.** The ATLAS session expired once during collection. After the user signed in again, the affected report was re-run before export.
5. **Earlier page captures.** Isolate totals read from the page before the exports are kept in `page_capture_totals.txt` (SHA-256 `db1bf024b96681f785fd87100160f86b637f13e4734e4a2eca89ddaefbd2d812`) and match the exports.
