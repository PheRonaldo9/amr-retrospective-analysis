"""Convert ATLAS "MIC Distribution" Excel exports (Expand: Antibacterial by Year, View By: Country) into the
long format read by validate_external.py (one row per country, year and MIC value).

Written after the freeze (tag external-validation-v1) because the website's export layout was only known then.
It changes no analysis setting: it only reshapes the "Absolute" sheet. Recorded in the deviation log.

The export does not name the pathogen, so it is given on the command line.
Usage: python3 validation/convert_atlas_export.py <pathogen> <export.xlsx> [<export.xlsx> ...] --out <file.csv>
"""
import argparse
import re

import pandas as pd

TITLE = re.compile(r"^MIC \(mg/L\) frequency distribution from (.+) for (\w+)$")


def parse(path, pathogen):
    raw = pd.read_excel(path, sheet_name="Absolute", header=None, dtype=object)
    rows, country, drug, mics = [], None, None, None
    for r in raw.itertuples(index=False):
        first = "" if pd.isna(r[0]) else str(r[0]).strip()
        m = TITLE.match(first)
        if m:
            country, drug, mics = m.group(1), m.group(2), None
            continue
        if first == "Year" and str(r[1]).strip() == "N":       # header of a MIC block
            mics = [float(v) for v in r[2:] if not pd.isna(v)]
            continue
        if mics is None:
            continue
        if not first.isdigit():                                  # end of the MIC block
            mics = None
            continue
        year, n = int(first), int(r[1])
        total = 0
        for mic, v in zip(mics, r[2:2 + len(mics)]):
            if pd.isna(v):
                continue
            k = int(round(float(v)))
            total += k
            if k:
                rows.append({"pathogen": pathogen, "antimicrobial": drug, "year": year, "country": country,
                             "mic_value_mg_per_L": mic, "isolate_count_absolute": k, "N": n})
        if total != n:
            raise SystemExit(f"{path}: {country} {year}: MIC counts sum to {total}, N = {n}")
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("pathogen", choices=["Escherichia coli", "Klebsiella pneumoniae"])
    ap.add_argument("files", nargs="+")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    df = pd.concat([parse(f, a.pathogen) for f in a.files], ignore_index=True)
    df = df.drop_duplicates(subset=["pathogen", "antimicrobial", "year", "country", "mic_value_mg_per_L"])
    df.drop(columns="N").to_csv(a.out, index=False)
    print(df.groupby(["antimicrobial", "country"]).isolate_count_absolute.sum().to_string())
    print(f"{len(df)} rows, {df.country.nunique()} countries -> {a.out}")


if __name__ == "__main__":
    main()
