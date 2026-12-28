# Protocol for the all-country analysis (version 2)

Written 28 December 2026, before any resistance result was calculated from the source file below. It is **not** blind:
the methods were developed on Israel and South Africa, and results for 32 other countries were already known from an export of
the same surveillance programme (tag `external-validation-v1`; neither hypothesis supported).

## Single source
`2025_03_11 atlas_antibiotics.xlsx` (Vivli AMR Register, ATLAS, isolate level),
SHA-256 `988d17c3172df5b9519fe7bf0f56e9de31d2c8d3ed4fd09ea64fb2285d294bd0`. No other data are used for any number, table or figure.

## Scope change
All countries are analysed, not only Israel and South Africa. This departs from the original Expression of Interest.

## Series and tiers (decided from data availability only)
A series is one country, species (*E. coli*, *K. pneumoniae*) and drug (imipenem, meropenem). A year is usable with at least 30
isolates tested and reporting limits that allow each isolate to be placed relative to the ECOFF. The longest run of consecutive
usable years is analysed (latest run if tied).

| Tier | Consecutive usable years | Use |
|---|---|---|
| 1 | 10 or more | Main analysis |
| 2 | 6 to 9 | Same analysis, reported separately (a milestone can be assessed only from the sixth year) |
| 3 | 1 to 5 | Description only |
| 4 | 0 | Listed only |

A country takes the tier of its best series.

## Methods (unchanged settings)
P75, P90 and % resistant (%R, MIC >= 4 mg/L) with PELT and the permutation test; % non-wild-type and %R with the count-based detector.
Milestones: first sustained crossing of 5, 10 and 20 %R. Predictive window 1-3 years; five years of history before the first look.
%R with the same detector is the comparator throughout. Same MIC ranges, breakpoint, ECOFFs, penalty and overdispersion as before.

## Reporting
Tier 1 is the main result. 95% intervals resample countries. Results are also shown without Israel and South Africa (where the
methods were developed), by species, by drug, and for Tier 2. Robustness: 96 specifications and resampling of isolates.

## Amendment 1 (28 December 2026, before any alarm, milestone or performance figure was calculated)
The release pools several programmes. In the same years, TEST reported 3-6 times more non-wild-type *E. coli* for meropenem than
INFORM (2012: 10.3% v 2.0%), so adding or dropping TEST shifts a series without any change in resistance. TEST isolates (2004-2017) are
therefore excluded from the main analysis, which uses the INFORM/ATLAS/SPIDAAR stream, 2012-2023. The all-programme data are a sensitivity
analysis. Tiers were recalculated: Tier 1, 114 series in 29 countries; Tier 2, 58 in 16; Tier 3, 17 countries.
