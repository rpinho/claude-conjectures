# Claude Conjecture #111: Independent Raw-Data Replication & CDR3 Lone-Cysteine Discovery (Hippo Heavy-Chain-Only IgG)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25465999.svg)](https://doi.org/10.5281/zenodo.25465999)
[![License: CC-BY-4.0](https://img.shields.io/badge/License-CC--BY--4.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

## One-Sentence Summary
Auditing **56.45 Gb** of raw public sequencing data across **5 independent common hippos**, **2 pygmy hippo negative controls**, a **camelid control**, and **60.47M raw hippo RNA-seq read pairs** confirms Anthropic's [Claude Conjecture #111](https://conjectures.claude.com/genome-gazing/111) (an independent `1,091-bp` genomic deletion of `CH1` in `LOC130852013` producing `32.8%` `J -> CH2` IgG transcripts, `p = 7.08e-181`) and uncovers a **brand-new repertoire finding**: `35%` (`7/20`) of hippo germline `IGHV` genes encode `Cys47` in FR2, and **`55.6%` (`428/770`)** of unique `J -> CH2` CDR3s carry a **single lone internal cysteine** (the hallmark of a stabilizing non-canonical CDR3–FR2 disulfide bond).

## Key Numbers
- **Independent mechanism vs. camelid nanobodies:** *Camelus bactrianus* (`GCF_000767855.1`) retains an intact genomic `CH1` exon and mutates its splice donor (`GT -> AT`). Common hippo (`GCF_030028045.1`, `LOC130852013`) **physically deletes `1,091 bp`** (excising the entire `294-bp` `CH1` exon at a `3-bp` `ACC` microhomology junction) and mutates the hinge donor (`GT -> AT`).
- **Cross-individual raw WGS (`45.57 Gb` across 7 animals):**
  - **5/5 common hippos** across 3 BioProjects (`SRR5663650`, `SRR5663648`, `SRR5663646`, `SRR14572852`, `SRR17072457`): `24` H1-specific reads (`12` exact deletion-breakpoint reads) vs `55` WT controls.
  - **0/2 pygmy hippos** (`ERR13148090`, `SRR13515416`): **`0`** H1-specific reads vs `56` WT controls (**Fisher's exact `p = 4.62e-7`**).
- **Full raw hippo RNA-seq (`SRR2183469`, `60,470,753` read pairs / `10.88 Gb`):**
  - **`32.84%`** (`2,748 / 8,368` deduplicated pairs; `64/64` start offsets) splice in-frame **`J -> CH2`**.
  - **`99.58%` (`237 / 238`)** of `J -> CH2` pairs carry H1's unique `A93` marker vs `0.68%` (`3 / 439`) of canonical `hinge -> CH2` pairs (**Fisher's exact `p = 7.08e-181`**, OR = `34,444`).
- **New repertoire extension:** `7/20` (`35%`) germline `IGHV` genes encode FR2 `Cys47`; across `770` unique `J -> CH2` CDR3 bodies, `65.7%` (`506/770`) carry ≥1 internal Cys and `55.6%` (`428/770`) carry a single lone internal Cys (`n_Cys = 1`).

## Open for Wet-Lab Validation
Serum protein confirmation (Protein A/G + SDS-PAGE + LC-MS/MS) is still required to confirm that H1 circulates in hippo blood as a secreted, light-chain-free heavy-chain-only dimer.

## AI-Assistance Disclosure
Bioinformatics pipelines, C k-mer scanners, and repertoire analyses were authored and run with AI coding assistants (Gemini, Codex) under author supervision against primary public NCBI/SRA assemblies and raw reads.
