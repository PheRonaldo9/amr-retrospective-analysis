"""Results that analysis_v2.py does not produce. Usage: python3 supplementary.py <isolate file> <out dir>
Reads tiers.csv and milestones.csv from <out dir>, so run analysis_v2.py first. Writes to <out dir>:
  genotype.csv              carbapenemase genes by meropenem MIC (Table 4)
  programme_comparison.csv  TEST against INFORM in the same countries and years (why TEST is excluded)
  posthoc_milestones.csv    detection among milestones late enough for the percentile detector to warn of them (post hoc)"""
import sys, pandas as pd, build_data as b, exploratory_ecoff as ex
GENES = ["KPC", "OXA", "NDM", "IMP", "VIM"]

def meropenem(d):
    """Isolates tested against meropenem, with the numeric MIC and whether it is above the ECOFF."""
    d = d[d.Meropenem != ""].copy(); d["mic"] = b.mic_value(d.Meropenem)
    d["nwt"] = d.mic > d.Species.map(lambda s: ex.ECOFF[s, "Meropenem"]) + 1e-9
    return d

def genotype(d):
    """An isolate is genotyped if all five gene fields are filled in. OXA counts only if a type is named (OXA-...)."""
    d = meropenem(d[d.Study != "TEST"]); d["tested"] = d[GENES].ne("").all(axis=1)
    d["ox48"] = d.OXA.str.startswith("OXA-"); d["cp"] = d.ox48
    for g in ("KPC", "NDM", "IMP", "VIM"): d["cp"] |= d[g].ne("") & ~d[g].str.contains("Neg")
    d["cat"] = "a WT"; d.loc[d.nwt, "cat"] = "b NWT<=1"; d.loc[d.mic == 2, "cat"] = "c 2"; d.loc[d.mic >= 4, "cat"] = "d R"
    k = ["Species", "cat"]; g = d.groupby(k).size().rename("n").to_frame().join(d[d.tested].groupby(k)[["tested", "cp", "ox48"]].sum())
    g["cp%"] = (100 * g.cp / g.tested).round(1)
    return g.reset_index()

def programmes(d):
    """2012-2017, only countries, species and years in which both programmes contributed."""
    d = meropenem(d[d.Year.between(2012, 2017) & d.Study.isin(["TEST", "Inform"])]); d["R"] = d.mic >= 4
    d = d[d.groupby(["Country", "Species", "Year"]).Study.transform("nunique") == 2]
    return d, d.groupby(["Species", "Year", "Study"]).agg(n=("nwt", "size"), nwt=("nwt", "mean"), R=("R", "mean")).reset_index()

def posthoc(out):
    """The permutation test needs seven years of data, so the first milestone it can precede is in year eight."""
    k = ["country", "species", "drug"]; t = pd.read_csv(f"{out}/tiers.csv")[k + ["first"]]
    q = pd.read_csv(f"{out}/milestones.csv").merge(t, on=k); q = q[(q.tier == 1) & q.assessable & (q.event_year - q["first"] + 1 >= 8)]
    g = q[q.method.isin(["P75", "P90", "R"])].groupby("method").detected.agg(milestones="size", detected="sum"); g["sensitivity"] = (g.detected / g.milestones).round(3)
    return g.reset_index()

if __name__ == "__main__":
    src, out = sys.argv[1:3]; d = b.load(src, GENES)
    g = genotype(d); g.to_csv(f"{out}/genotype.csv", index=False); print(g.to_string(index=False))
    print(f"genotyped: {g.tested.sum() / g.n.sum():.0%} of isolates tested against meropenem\n")
    a, q = programmes(d); q.to_csv(f"{out}/programme_comparison.csv", index=False)
    print("non-wild-type for meropenem, %, 2012-2017\n" + (100 * a.groupby(["Species", "Study"]).nwt.mean()).round(1).to_string() + "\n")
    p = posthoc(out); p.to_csv(f"{out}/posthoc_milestones.csv", index=False); print(p.to_string(index=False))
