import pandas as pd

hits = pd.read_csv("work/per_genome_hits.tsv", sep="\t")
cand = pd.read_csv("work/candidate_assemblies.tsv", sep="\t", dtype=str)
df = cand.merge(hits, on="Assembly", how="left")

ok = df[df["status"] == "ok"].copy()
print("genomes successfully screened:", len(ok))
print("status breakdown:\n", df["status"].value_counts(dropna=False))

# Dos Santos 2012 criterion: nifHDK + nifENB all present, and >=1 canonical nifH copy
dos_santos = (ok["nifH_copies"] >= 1) & ok["has_nifD"] & ok["has_nifK"] & \
             ok["has_nifE"] & ok["has_nifN"] & ok["has_nifB"]
confirmed = ok[dos_santos].copy()
excluded = ok[~dos_santos].copy()

# sensitivity variant: nifHDK only
sens = (ok["nifH_copies"] >= 1) & ok["has_nifD"] & ok["has_nifK"]
confirmed_sens = ok[sens].copy()

confirmed.to_csv("results/confirmed_diazotrophs_full.tsv", sep="\t", index=False)
excluded.to_csv("work/excluded_candidates.tsv", sep="\t", index=False)
confirmed_sens.to_csv("work/confirmed_diazotrophs_nifHDK_only.tsv", sep="\t", index=False)

print("confirmed diazotrophs (nifHDK+ENB):", len(confirmed))
print("confirmed diazotrophs (nifHDK only, sensitivity):", len(confirmed_sens))
print("excluded candidates (partial nif set):", len(excluded))
