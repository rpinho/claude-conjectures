# Claude Conjecture #25: Independent Raw-Data Audit of Human `LINC03112` 42-aa Conserved Peptide

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25466704.svg)](https://doi.org/10.5281/zenodo.25466704)
[![License: CC-BY-4.0](https://img.shields.io/badge/License-CC--BY--4.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

## Verdict: `PARTIALLY_CONFIRMED`
- **Evolutionary protein-coding claim:** **STRONGLY CONFIRMED** — `14/15` non-rat representative jawed vertebrates (450 Myr: human to zebrafish/fugu) encode **42/42 (100.0%) identical** amino acids; human vs. zebrafish shows `29/42` codons diverged (`32` nt diffs: `pos1=3, pos2=0, pos3=29`) with `0` AA changes (`p < 1e-15`). Competing overlapping `+2` ORF is **falsified** (internal stops across fish/amphibians; absent in rat).
- **Rat neural Ribo-seq (`18.8M` raw reads, `SRP264878`):** **CONFIRMED (modest depth)** — `9/14 = 64.3%` Frame-0 triplet periodicity (`p = 0.0174` on calibrated footprint lengths; weaker than the catalog's `87%`).
- **Human Ribo-seq (`20.7M` raw reads, `SRP328685` + `SRP071235`):** **UNRESOLVED** — only `n = 3` footprints total on human `LINC03112` (too shallow to confirm active translation in human iPSC neurons/cells).

## AI-Assistance Disclosure
Evolutionary and Ribo-seq analysis pipelines were authored and run with AI coding assistants (Gemini, Codex) under author supervision against primary public Ensembl/NCBI/SRA data.
