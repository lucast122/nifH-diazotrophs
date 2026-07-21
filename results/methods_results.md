## Methods (draft)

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

**Strict criterion (nifHDK+ENB), N=4180 genomes:** mean canonical nifH copies per genome
was 1.09 +/- 0.38 (SD; median 1; range
1-5); 93.4% of genomes carried exactly one copy and
6.6% carried two or more. Including alternative nitrogenase Fe-protein paralogs
(vnfH, anfH) raised the mean to 1.13 +/- 0.45 (median 1).

**Sensitivity criterion (nifHDK only), N=5007 genomes:** mean canonical nifH copies per
genome was 1.09 +/- 0.37 (median 1);
with alternative nitrogenases included, 1.14 +/- 0.46 (median
1). 827 genomes met the sensitivity criterion but not the strict one
(predominantly divergent/fused-NifEN lineages); their inclusion is the main driver of any
difference between the two estimates.

These values support the common assumption that nifH gene abundance is approximately proportional
to diazotroph cell abundance (~1:1), while quantifying the associated error
(mean 1.09-1.13 nifH-like copies per genome depending on whether
alternative-nitrogenase paralogs are included, i.e. on primer/probe specificity, and on criterion
choice). Notably this is somewhat lower than an unverified ChatGPT estimate of 1.3-1.6 copies per
genome that motivated this analysis; our genome-based estimate suggests the ~1:1 assumption holds
even more closely than that guess implied.
