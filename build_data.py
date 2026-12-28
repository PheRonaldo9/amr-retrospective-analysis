"""Isolate-level ATLAS release (Vivli) -> yearly MIC counts per country, species and drug: the single source for every result.
Usage: python3 build_data.py <atlas.xlsx or converted .csv.gz> <out.csv>"""
import sys, pandas as pd
SPECIES = ["Escherichia coli", "Klebsiella pneumoniae"]; DRUGS = ["Imipenem", "Meropenem"]
SHA256 = "988d17c3172df5b9519fe7bf0f56e9de31d2c8d3ed4fd09ea64fb2285d294bd0"

def mic_value(s):
    """'<=x' -> x; '>x' -> 2x (the next dilution); otherwise x."""
    v = s.str.replace(r"[<>=]", "", regex=True).astype(float)
    return v.where(~s.str.startswith(">"), 2 * v)

def load(path, extra=()):
    cols = ["Study", "Species", "Country", "Year", *DRUGS, *extra]
    r = pd.read_excel if path.endswith("xlsx") else pd.read_csv
    d = r(path, usecols=cols, dtype=str, keep_default_na=False)
    d = d[d.Species.isin(SPECIES)].copy(); d["Year"] = d.Year.astype(int)
    d["Country"] = d.Country.replace({"Korea, South": "South Korea"})
    return d

def counts(d):
    l = d.melt(id_vars=["Country", "Species", "Year"], value_vars=DRUGS, var_name="antimicrobial", value_name="m")
    l = l[l.m != ""]; l = l.assign(mic_value_mg_per_L=mic_value(l.m))
    l = l.rename(columns={"Country": "country", "Species": "pathogen", "Year": "year"})
    return l.groupby(["country", "pathogen", "antimicrobial", "year", "mic_value_mg_per_L"]).size().rename("isolate_count_absolute").reset_index()

if __name__ == "__main__":
    c = counts(load(sys.argv[1])); c.to_csv(sys.argv[2], index=False)
    print(len(c), "rows;", c.isolate_count_absolute.sum(), "isolate-drug results;", c.country.nunique(), "countries")
