"""Isolate-level ATLAS release (Vivli) -> yearly MIC counts per country, species and drug: the single source for every result.
Usage: python3 build_data.py <atlas.xlsx or converted .csv.gz> <counts dir>
Writes atlas_counts_main.csv (main analysis: without the TEST programme) and atlas_counts_all.csv (all programmes pooled)."""
import os, sys, pandas as pd
SPECIES = ["Escherichia coli", "Klebsiella pneumoniae"]; DRUGS = ["Imipenem", "Meropenem"]
SHA256 = "988d17c3172df5b9519fe7bf0f56e9de31d2c8d3ed4fd09ea64fb2285d294bd0"

def mic_value(s):
    """'<=x' -> x; '>x' -> 2x (the next dilution); otherwise x."""
    v = s.str.replace(r"[<>=]", "", regex=True).astype(float)
    return v.where(~s.str.startswith(">"), 2 * v)

def read_xlsx(path, cols):
    """First sheet, needed columns and species only, one row at a time: the whole workbook does not fit in the memory of a small computer."""
    import openpyxl
    rows = openpyxl.load_workbook(path, read_only=True).worksheets[0].iter_rows(values_only=True)
    head = next(rows); ix = [head.index(c) for c in cols]; sp = head.index("Species")
    return pd.DataFrame([["" if r[i] is None else str(r[i]) for i in ix] for r in rows if r[sp] in SPECIES], columns=cols)

def load(path, extra=()):
    cols = ["Study", "Species", "Country", "Year", *DRUGS, *extra]
    d = read_xlsx(path, cols) if path.endswith("xlsx") else pd.read_csv(path, usecols=cols, dtype=str, keep_default_na=False)
    d = d[d.Species.isin(SPECIES)].copy(); d["Year"] = d.Year.astype(int)
    d["Country"] = d.Country.replace({"Korea, South": "South Korea"})
    return d

def counts(d):
    l = d.melt(id_vars=["Country", "Species", "Year"], value_vars=DRUGS, var_name="antimicrobial", value_name="m")
    l = l[l.m != ""]; l = l.assign(mic_value_mg_per_L=mic_value(l.m))
    l = l.rename(columns={"Country": "country", "Species": "pathogen", "Year": "year"})
    return l.groupby(["country", "pathogen", "antimicrobial", "year", "mic_value_mg_per_L"]).size().rename("isolate_count_absolute").reset_index()

if __name__ == "__main__":
    src, out = sys.argv[1:3]
    if out.endswith(".csv"): sys.exit("The second argument is now a folder: both count files are written to it.")
    os.makedirs(out, exist_ok=True); d = load(src)
    for name, x in (("main", d[d.Study != "TEST"]), ("all", d)):
        c = counts(x); c.to_csv(f"{out}/atlas_counts_{name}.csv", index=False)
        print(f"atlas_counts_{name}.csv:", len(c), "rows;", c.isolate_count_absolute.sum(), "isolate-drug results;", c.country.nunique(), "countries")
