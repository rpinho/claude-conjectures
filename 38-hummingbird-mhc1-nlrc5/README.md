# Claude Conjecture #38: Independent Raw-Data Replication & NLRC5/TAPBPR Discovery

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25465660.svg)](https://doi.org/10.5281/zenodo.25465660)
[![License: CC-BY-4.0](https://img.shields.io/badge/License-CC--BY--4.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

## One-Sentence Summary
Auditing **7 hummingbird genomes** across all major clades against sister Common Swift (`GCF_020740795.1`) and **6.23M raw spleen RNA-seq reads** confirms Anthropic's [Claude Conjecture #38](https://conjectures.claude.com/genome-gazing/38) (zero MHC-I, B2M, CD8A/B, or TAP1/2 expression while MHC-II/CD4 roar) and uncovers a **brand-new independent finding**: hummingbirds also deleted **>92% of `NLRC5`** (the MHC Class I master transcription factor, `0` spleen reads vs `696` native reads in swift) and pseudogenized/silenced **`TAPBPR`**.

## Key Numbers
- **Genomic lesions replicated across all 7 clades** (including basal topaz `GCA_038090715.1` & basal hermit `GCA_023637945.2`):
  - `B2M` exon 2: shared ancestral **5-bp frameshifting deletion (`AGACG`)** (with secondary `-6 bp` frame restoration in both sabrewings `GCA_055772915.1` and `GCA_055772935.1`).
  - `CD8A`/`CD8B` (`RMND5A–KRCC1` syntenic block, gapless `N=0` in 6/7): locus shrinks from `57.75 kb` (swift) to `33.95–38.47 kb` across all 7 hummingbirds, deleting `CD8B` exons 4–5 and >60% of `CD8A`.
  - **`NLRC5` (*NEW independent extension*):** In the gapless `CPNE2–CETP` block, >92% of `NLRC5` is deleted across all 7 hummingbirds (5.4–8.0% remnant sharing `+14 bp` and `+4 bp` frameshifts), while its MHC-II paralog `CIITA` is 100% intact.
- **Raw spleen RNA-seq (`5.16M` reads across 2 Anna's hummingbird spleens `SRR26486703` & `SRR26486731` vs `1.07M` Common Swift spleen `SRR26500052`):**
  - **Positive controls roaring:** `MHC-II α/β` (`509–1,789` RPM), `CD74` (`2,601–2,675` RPM), `CIITA` (`61.5–96.2` RPM), `CD4` (`33.5–53.0` RPM), `CD3E` (`35.5–38.7` RPM).
  - **Entire MHC-I / CD8 pathway = `0 / 0` true reads:** `MHC-I` groove (`0` vs `178`), `B2M` (`0` vs `367` native), `CD8A`/`CD8B` (`0` vs `102` native), `TAP1`/`TAP2` (`0` adjudicated vs `67`), **`NLRC5` (`0` vs `696` native / `50` spliced)**, **`TAPBPR` (`0` vs `25`)**.

## What Remains Open for Wet-Lab Validation
Flow cytometry / scRNA-seq of hummingbird lymphocytes is still required to confirm physical absence of CD8⁺ αβ T cells and identify the compensatory cytotoxic lineage (e.g. cytotoxic CD4⁺, γδ T, or NK cells).

## Files
- `CONJECTURE_38_VERIFICATION.md` — Full base-level synteny, splice-site, and spleen RNA-seq audit report
- `summary.json` — Machine-readable counts, accessions, and RPM tables
- `scripts/01_syntenic_lesion_audit.py`, `02_rnaseq_deep_audit.py`, `03_base_level_alignments.py` — Full reproduction scripts
- `hummingbird_mhc1_nlrc5_technical.png` — Multi-panel RNA-seq & synteny figure

## AI-Assistance Disclosure
Bioinformatics pipelines, DIAMOND/minimap2 screening scripts, and synteny checks were authored and run with AI coding assistants (Gemini, Codex) under author supervision against primary public NCBI/SRA assemblies and raw FASTQ reads.
