# ATLAS terms of use: check (plan section 12)

Checked 28 December 2026. **Result: the governing terms could not be found, so it is not yet settled whether the validation data and results may be published or shared.**

## What was found
1. **atlas-surveillance.com**
   - **Registration notice:** it covers only the handling of personal registration data. It states that "All use of the ATLAS site is subject to the Terms & Conditions", but gives no link to them.
   - **Where else was checked:** no Terms & Conditions page exists in the site menus (Resources, About) or at `/terms` (page not found). The only legal link is Pfizer's general Privacy Policy.
   - **Contacts given by the site:** support@atlas-surveillance.com (registration data) and atlas2@pfizer.com (general).
   - **What the site itself says:** it describes ATLAS as "free to use", "open access", with "free registration". The dashboard gives a citation format: *Pfizer. ATLAS (Antimicrobial Testing Leadership and Surveillance). https://atlas-surveillance.com [Registration required]. Accessed dd-month-yyyy.*
2. **Vivli AMR Register** (https://amr.vivli.org/resources/data-request-process-overview/)
   - **Conditions for users:** users agree to the platform terms of use and to acknowledge data contributors in publications or presentations.
   - **Gaps:** no wording is given, and the platform terms themselves could not be retrieved (https://amr.vivli.org/terms-of-use/ returns 404).
3. **Vivli Data Challenge Terms of Participation** (https://amr.vivli.org/data-challenge/terms-of-participation/)
   - **Obligations on entrants:** final solutions are posted on an open-source forum (for example GitHub, OSF or Zenodo), and outputs, including code, carry an open licence.
   - **What they don't say:** whether source ATLAS data may be included.

## What this means for the repository
- **Code, methods and summary results** (performance tables, hypothesis tests): the challenge terms expect these to be public. They are already the kind of output the paper publishes.
- **Raw ATLAS exports and the combined MIC file** (`validation/raw/*.xlsx`, `atlas_mic_long.csv`): redistribution is not covered by anything found. Keep them local (they are git-ignored). The repository's existing `data.csv` (South Africa and Israel) raises the same question.
- **Derived country-by-year series** (`results/series_values.csv`, `series_years.csv`, `raw/series_years_from_mic.csv`, `counts/atlas_counts.csv`, already pushed on 28 December): these are aggregated ATLAS data. They are probably acceptable under an "open access" resource with citation, but this is unconfirmed.

## Suggested next step
Ask Pfizer (atlas2@pfizer.com) for the ATLAS Terms & Conditions, and confirm that aggregated, cited country-level data and results may be published in the journal article and its GitHub/Zenodo repository. Do not push the results until there is an answer, or until the authors decide on a reasoned basis.

Source pages: https://amr.vivli.org/faq/atlas/, https://amr.vivli.org/resources/data-request-process-overview/, https://amr.vivli.org/data-challenge/terms-of-participation/, https://atlas-surveillance.com/about.
