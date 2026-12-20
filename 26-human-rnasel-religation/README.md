# Claude Conjecture #26: Independent Raw-Data Audit of Human RNase L mRNA Religation & Translation

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25466706.svg)](https://doi.org/10.5281/zenodo.25466706)
[![License: CC-BY-4.0](https://img.shields.io/badge/License-CC--BY--4.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

## Verdict: `PARTIALLY_CONFIRMED`
- **RNA-level RNase L-dependent `UU/UA` mRNA religation:** **STRONGLY CONFIRMED**
  - WT vs. `RNASEL` KO bulk RNA-seq (`19.5M` reads, `PRJNA510831`): `49/288 (17.0%)` vs `7/236 (3.0%)` pooled `UU/UA` deletions (OR = `6.71`, `p = 4.70e-8`); strict left-aligned `{TT,TA}x{TT,TA}` pairs: **`24` in WT vs `0` in KO** (`p = 3.68e-7`).
  - RT-free Nanopore direct-RNA (`PRJNA1269731`, zero RT): `63` vs `14` strict `UU/UA` CDS deletions in WT + 2-5A vs. control (`5.02x`, `p = 2.59e-10`).
- **In-vivo Ribo-seq translation / A-site stop-codon pausing (`47.7M` raw reads, `PRJNA1021597`):** **WEAK / CONFOUNDED**
  - After removing polyubiquitin (`UBB`/`UBC`) tandem-repeat artifacts, exclusive `UU/UA` stop-creating footprints show weak A-site pausing (`2/4 = 50%` internal hits), while **non-`UU/UA` control deletions in the exact same samples show an even stronger A-site stop-codon enrichment (`4/5 = 80%`, OR = `11.32`, `p = 0.0098`)**.

## AI-Assistance Disclosure
RNA-seq, Nanopore direct-RNA, and Ribo-seq pipelines were authored and run with AI coding assistants (Gemini, Codex) under author supervision against primary public NCBI/SRA/GENCODE data.
