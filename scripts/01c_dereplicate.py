import pandas as pd, sys
sys.path.insert(0, "scripts")
from taxlookup import load_taxdump, phylum_for

ipg = pd.read_csv("work/ipg_raw.tsv", sep="\t", dtype=str, on_bad_lines="skip")
print("raw IPG rows:", len(ipg))
print(ipg.columns.tolist())

ipg = ipg[ipg["Source"] == "RefSeq"].copy()
ipg = ipg.dropna(subset=["Assembly"])
print("RefSeq rows with assembly:", len(ipg))

n_assemblies = ipg["Assembly"].nunique()
print("unique candidate assemblies (any nifH-family hit):", n_assemblies)

asm = pd.read_csv("refs/assembly_summary_refseq.txt", sep="\t", skiprows=1, dtype=str,
                   low_memory=False, on_bad_lines="skip")
asm.columns = [c.lstrip("#") for c in asm.columns]
print("assembly summary rows:", len(asm))

merged = ipg.merge(asm, left_on="Assembly", right_on="assembly_accession", how="left",
                    indicator=True)
missing = merged[merged["_merge"]=="left_only"]["Assembly"].nunique()
print("candidate assemblies NOT found in refseq assembly_summary (likely suppressed/GenBank-only):", missing)

merged = merged[merged["_merge"]=="both"].copy()

level_rank = {"Complete Genome":0, "Chromosome":1, "Scaffold":2, "Contig":3}
cat_rank = {"reference genome":0, "representative genome":1, "na":2}
merged["level_rank"] = merged["assembly_level"].map(level_rank).fillna(9)
merged["cat_rank"] = merged["refseq_category"].map(cat_rank).fillna(2)
merged["seq_rel_date_dt"] = pd.to_datetime(merged["seq_rel_date"], errors="coerce")

per_assembly = merged.drop_duplicates(subset=["Assembly"])[
    ["Assembly","taxid","species_taxid","organism_name","assembly_level",
     "refseq_category","level_rank","cat_rank","seq_rel_date_dt","ftp_path"]
].copy()
print("candidate assemblies with metadata:", len(per_assembly))
print("unique species_taxid among candidates:", per_assembly["species_taxid"].nunique())

per_assembly = per_assembly.sort_values(
    ["species_taxid","cat_rank","level_rank","seq_rel_date_dt"],
    ascending=[True, True, True, False]
)
chosen = per_assembly.groupby("species_taxid", as_index=False).first()
print("chosen representative genomes (1 per species):", len(chosen))

print("loading taxdump for phylum lookup...")
parent, rank, name = load_taxdump("refs/taxdump")
chosen["phylum"] = chosen["taxid"].apply(lambda t: phylum_for(t, parent, rank, name))
print("phylum resolved for:", chosen["phylum"].notna().sum(), "/", len(chosen))
print(chosen["phylum"].value_counts(dropna=False).head(20))

chosen.to_csv("work/candidate_assemblies.tsv", sep="\t", index=False)
per_assembly.to_csv("work/all_candidate_assemblies.tsv", sep="\t", index=False)
print("wrote work/candidate_assemblies.tsv and work/all_candidate_assemblies.tsv")
print(chosen["assembly_level"].value_counts())
