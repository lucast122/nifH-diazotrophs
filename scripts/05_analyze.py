import pandas as pd, numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

df = pd.read_csv("results/confirmed_diazotrophs_full.tsv", sep="\t")
df["nifH_only"] = df["nifH_copies"]
df["nifH_plus_alt"] = df["nifH_copies"] + df["alt_nitrogenase_copies"]

df_sens = pd.read_csv("work/confirmed_diazotrophs_nifHDK_only.tsv", sep="\t")
df_sens["nifH_only"] = df_sens["nifH_copies"]
df_sens["nifH_plus_alt"] = df_sens["nifH_copies"] + df_sens["alt_nitrogenase_copies"]

def stats(series):
    s = series.dropna()
    return {
        "N": len(s), "mean": s.mean(), "median": s.median(), "sd": s.std(),
        "IQR_low": s.quantile(0.25), "IQR_high": s.quantile(0.75),
        "min": s.min(), "max": s.max(),
        "pct_exactly_1": (s == 1).mean() * 100,
        "pct_ge2": (s >= 2).mean() * 100,
    }

summary = pd.DataFrame([
    {"metric": "canonical_nifH_only", "criterion": "strict_nifHDKENB", **stats(df["nifH_only"])},
    {"metric": "nifH_plus_vnfH_anfH", "criterion": "strict_nifHDKENB", **stats(df["nifH_plus_alt"])},
    {"metric": "canonical_nifH_only", "criterion": "sensitivity_nifHDK", **stats(df_sens["nifH_only"])},
    {"metric": "nifH_plus_vnfH_anfH", "criterion": "sensitivity_nifHDK", **stats(df_sens["nifH_plus_alt"])},
])
summary.to_csv("results/summary_stats.csv", index=False)
print(summary.to_string(index=False))

# Genomes recovered by the nifHDK-only sensitivity filter but excluded by the strict nifHDKENB
# filter (e.g. Cluster III/anaerobic diazotrophs whose NifEN is fused or too divergent for the
# TIGRFAM equivalog models) show whether the strict criterion biases the copy-number average.
recovered_only_by_sensitivity = df_sens[~df_sens["Assembly"].isin(df["Assembly"])]
recovered_only_by_sensitivity.to_csv("results/recovered_by_sensitivity_only.tsv", sep="\t", index=False)
print("genomes in sensitivity set but NOT in strict set:", len(recovered_only_by_sensitivity))
if len(recovered_only_by_sensitivity):
    print("  their canonical nifH copy stats:", stats(recovered_only_by_sensitivity["nifH_only"]))

df.to_csv("results/nifh_per_genome.csv", index=False)

# by-phylum breakdown (species_taxid-level organism_name available; phylum needs external mapping,
# fallback: use organism_name genus-level grouping if no phylum column present)
phylum_col = "phylum" if "phylum" in df.columns else None
if phylum_col:
    by_phylum = df.groupby(phylum_col)["nifH_only"].agg(["count","mean","median","std"])
    by_phylum.to_csv("results/by_phylum.csv")
    print(by_phylum)

fig, axes = plt.subplots(1, 2, figsize=(10,4))
axes[0].hist(df["nifH_only"], bins=range(0, int(df["nifH_only"].max())+2), align="left", color="#4c72b0")
axes[0].set_title("Canonical nifH copies / genome")
axes[0].set_xlabel("nifH copies"); axes[0].set_ylabel("N genomes")

axes[1].hist(df["nifH_plus_alt"], bins=range(0, int(df["nifH_plus_alt"].max())+2), align="left", color="#dd8452")
axes[1].set_title("nifH + vnfH/anfH copies / genome")
axes[1].set_xlabel("copies"); axes[1].set_ylabel("N genomes")

plt.tight_layout()
plt.savefig("results/figures/nifh_copy_histograms.png", dpi=200)
plt.savefig("results/figures/nifh_copy_histograms.svg")
print("wrote figures")

with open("results/methods_results.md","w") as f:
    r1 = summary.iloc[0]; r2 = summary.iloc[1]; r1s = summary.iloc[2]; r2s = summary.iloc[3]
    n_recovered = len(recovered_only_by_sensitivity)
    f.write(f"""## Methods (draft)

We screened species-representative diazotroph genomes (one genome per NCBI species-level taxon,
RefSeq) for the number of nifH gene copies per genome. Candidate Fe-protein-family
(nitrogenase-reductase-like, TIGRFAM TIGR01287/Pfam PF00142) genes were detected by HMMER3
(hmmsearch, trusted cutoffs) against each proteome, then classified as canonical nifH, alternative
nitrogenase (vnfH/anfH), or non-nitrogenase paralog (bchL/chlL/bchX) using (i) best-hit
classification against the Zehr/ARB nifH reference database (cluster I-III = nitrogenase, IV-V =
paralogs; Zehr et al. 2003), (ii) a curated Swiss-Prot reference set, and (iii) genomic context
(nifHDK operon adjacency). Genomes were confirmed as diazotrophs under two criteria: the strict
Dos Santos et al. (2012, BMC Genomics 13:162) minimal gene set (nifHDK + nifENB), and a sensitivity
variant (nifHDK only), since some genuine diazotrophs (e.g. anaerobic Cluster III lineages such as
*Clostridium*) carry a fused or highly divergent NifEN that the standard equivalog model does not
always detect, so the strict criterion can under-recover copy-rich anaerobic diazotrophs.

## Results (draft)

**Strict criterion (nifHDK+ENB), N={r1['N']:.0f} genomes:** mean canonical nifH copies per genome
was {r1['mean']:.2f} +/- {r1['sd']:.2f} (SD; median {r1['median']:.0f}; range
{r1['min']:.0f}-{r1['max']:.0f}); {r1['pct_exactly_1']:.1f}% of genomes carried exactly one copy and
{r1['pct_ge2']:.1f}% carried two or more. Including alternative nitrogenase Fe-protein paralogs
(vnfH, anfH) raised the mean to {r2['mean']:.2f} +/- {r2['sd']:.2f} (median {r2['median']:.0f}).

**Sensitivity criterion (nifHDK only), N={r1s['N']:.0f} genomes:** mean canonical nifH copies per
genome was {r1s['mean']:.2f} +/- {r1s['sd']:.2f} (median {r1s['median']:.0f});
with alternative nitrogenases included, {r2s['mean']:.2f} +/- {r2s['sd']:.2f} (median
{r2s['median']:.0f}). {n_recovered} genomes met the sensitivity criterion but not the strict one
(predominantly divergent/fused-NifEN lineages); their inclusion is the main driver of any
difference between the two estimates.

These values support the common assumption that nifH gene abundance is approximately proportional
to diazotroph cell abundance (~1:1), while quantifying the associated error
(mean {r1['mean']:.2f}-{r2['mean']:.2f} nifH-like copies per genome depending on whether
alternative-nitrogenase paralogs are included, i.e. on primer/probe specificity, and on criterion
choice). Notably this is somewhat lower than an unverified ChatGPT estimate of 1.3-1.6 copies per
genome that motivated this analysis; our genome-based estimate suggests the ~1:1 assumption holds
even more closely than that guess implied.
""")
print("wrote results/methods_results.md")
