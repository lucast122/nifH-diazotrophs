# nifH gene copy number in diazotroph genomes

<!-- After minting on Zenodo, add the concept-DOI badge here, e.g.:
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.XXXXXXX.svg)](https://doi.org/10.5281/zenodo.XXXXXXX)
-->

A genome-based quantification of how many **nifH** gene copies a typical diazotroph
genome carries, to test the common assumption in the literature that nifH gene abundance
can be equated with diazotroph cell abundance (i.e. ~1 nifH copy per genome).

## Headline result

Across **4,180 confirmed diazotroph genomes** (NCBI RefSeq, one genome per species,
strict *nifHDK* + *nifENB* criterion of Dos Santos et al. 2012):

| Metric | Mean | Median | % with exactly 1 copy |
|---|---|---|---|
| Canonical nifH only | **1.09** | 1 | 93.4% |
| nifH + alternative nitrogenases (vnfH/anfH) | 1.13 | 1 | 90.3% |

The ~1:1 assumption holds well. The main taxonomically-structured exception is
**filamentous, heterocyst-forming Cyanobacteria** (*Nostoc*, *Anabaena*, *Calothrix*,
*Tolypothrix*), which carry 2–5 nifH paralogs (Cyanobacteriota mean 1.57).

## Method summary

1. **Discovery** — candidate genomes harvested from NCBI RefSeq via Identical Protein
   Groups (IPG) reports for every unique nifH-family protein (4,971 proteins →
   15,975 genome instances), de-replicated to one genome per NCBI species (5,678 species).
2. **HMM detection** — `hmmsearch` (HMMER 3.3, `--cut_tc`) against TIGRFAM equivalog models
   for the nitrogenase Fe-protein family (TIGR01287), its non-nitrogenase paralogs
   bchL/bchX (TIGR01281/TIGR02016), the structural genes nifD/K/E/N/B, and the
   alternative-nitrogenase alpha subunits vnfD/anfD.
3. **Three-way classification** of each Fe-protein hit as canonical nifH, alternative
   nitrogenase (vnfH/anfH), or excluded paralog, using (a) best-hit (`diamond blastp`)
   vs. the Zehr/ARB nifH reference DB (clusters I–III = nitrogenase, IV–V = paralogs),
   (b) a curated Swiss-Prot reference set, and (c) genomic operon context (nifDK vs.
   vnfDK/anfDK adjacency within a 6-CDS window).
4. **Diazotroph confirmation** — strict Dos Santos criterion (nifHDK + nifENB), plus a
   nifHDK-only sensitivity variant (N=5,007) since some anaerobic lineages carry a fused
   or divergent NifEN that the standard equivalog model under-detects.
5. **Statistics & figures** — `05_analyze.py`, `06_fig_s2.py`.

Full write-up (methods, results, references) is in
[`results/nifh_report.html`](results/nifh_report.html).

## Pipeline scripts (run in order)

| Script | Purpose |
|---|---|
| `scripts/00b_build_refdb.py` | Build Swiss-Prot Fe-protein reference set (UniProt) |
| `scripts/01a_harvest_ipg.py` | Harvest nifH-family protein UIDs (NCBI E-utilities) |
| `scripts/01b_fetch_ipg.py` | Fetch IPG reports (all genome instances per protein) |
| `scripts/01c_dereplicate.py` | De-replicate to one genome per species; add phylum |
| `scripts/02_download.py` / `02b_retry_missing.py` | Download proteomes + GFF (NCBI Datasets CLI) |
| `scripts/03_screen.py` | HMM screen + three-way classification + copy counting |
| `scripts/04_filter.py` | Apply Dos Santos diazotroph criterion (+ sensitivity variant) |
| `scripts/05_analyze.py` | Summary statistics, by-phylum table, methods/results text |
| `scripts/06_fig_s2.py` | Fig. S2 (histogram + by-phylum bar chart) |
| `scripts/taxlookup.py` | taxid → phylum helper (NCBI taxdump) |

## Key outputs (committed)

- `results/nifh_per_genome.csv` — per-genome nifH / alt-nitrogenase / paralog counts (4,180 diazotrophs)
- `results/summary_stats.csv` — mean/median/SD/IQR for both criteria
- `results/by_phylum.csv` — per-phylum means
- `results/figures/fig_s2.{png,svg,pdf}` — the supplementary figure
- `results/nifh_report.html` — self-contained HTML report
- `work/candidate_assemblies.tsv` — the 5,678 screened species-representative genomes
- `work/per_genome_hits.tsv`, `work/per_hit_detail.tsv` — raw screen output

## Reproducing from scratch

Large inputs are **not** committed (see `.gitignore`): the 5,678 downloaded genomes
(~30 GB), the TIGRFAM 15.0 HMM library, NCBI taxdump, and the RefSeq assembly summary.
Re-running `scripts/00b`–`06` in order regenerates everything. All reference data were
downloaded 2026-07-14; note that the RefSeq / NCBI Taxonomy / assembly-summary snapshots
are live and continuously updated, so exact genome counts may drift over time.

### Software versions used

HMMER 3.3 · DIAMOND 2.2.1 · NCBI Datasets CLI 18.33.1 · Python 3.12.9
(pandas 3.0.0, Biopython 1.85, matplotlib).

## Citation

Nipuna Withanage, Judith Rodríguez-Lorenzo, Dhwani Barochia, Lingling Shi, Timo N Lucas, Mathilde Knott, Silke Stracke, Mutez A Ahmed, Michaela A Dippold, Quantitative PCR of aerial root mucilage links nifH gene abundance to inferred atmospheric nitrogen acquisition in maize, Journal of Experimental Botany, 2026;, erag616, https://doi.org/10.1093/jxb/erag616

## References

- Dos Santos PC et al. (2012) *BMC Genomics* 13:162 — diazotroph gene-set criterion.
- Nichio BTL et al. (2025) *BMC Genomics* 26:81 — updated Nif-core distribution.
- Zehr JP et al. (2003) *Environ Microbiol* 5:539–554 — nifH cluster framework.
- Raymond J et al. (2004) *Mol Biol Evol* 21:541–554 — natural history of N fixation.
- McRose DL et al. (2017) *Front Microbiol* 8:267 — alternative nitrogenases.
- Zehr/ARB nifH reference database, via nifHdada2 v2.0.5 (github.com/moyn413/nifHdada2).
