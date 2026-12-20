# Independent Raw-Data Audits of Anthropic's Claude Conjectures

Independent, reproducible computational replications and extensions of [Anthropic's Claude Conjectures](https://conjectures.claude.com/) using primary public NCBI/SRA genomes, WGS, and raw RNA-seq reads.

## Scoreboard (3 / 3 Confirmed on Independent Raw Data; 2 Extended Beyond Catalog)

| Conjecture | Claim | Raw Data Audited | Verdict | New Finding Beyond Catalog | Folder & Zenodo DOI |
|---|---|---|---|---|---|
| **#297** | Horseshoe crabs trans-splice BTB–zinc-finger mRNAs across chromosomes | `1.02M` ONT direct-RNA + `13.7M` Illumina reads from a 2nd crab (`GCA_047678235.1`) | **Confirmed** *(evolutionary anecdote)* | 23 deduplicated `GT–AG` junctions across 6 chromosomes, 20/23 in-frame, 0 scrambled hits | [`297-limulus-trans-splicing/`](297-limulus-trans-splicing/) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25462059.svg)](https://doi.org/10.5281/zenodo.25462059) |
| **#38** | Hummingbirds lost classical MHC Class I and CD8 killer T cells | `7` hummingbird genomes across all clades vs swift + `6.23M` raw spleen RNA reads | **Confirmed & Extended** *(big biology)* | **>92% of `NLRC5`** (MHC-I master switch) deleted across all 7 clades (`0` reads vs `696` swift) + **`TAPBPR`** silenced | [`38-hummingbird-mhc1-nlrc5/`](38-hummingbird-mhc1-nlrc5/) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25465660.svg)](https://doi.org/10.5281/zenodo.25465660) |
| **#111** | Common hippos independently evolved camelid-like heavy-chain-only IgG | `5` common vs `2` pygmy hippo WGS (`45.6 Gb`) + `60.5M` raw RNA pairs (`10.9 Gb`) | **Confirmed & Extended** *(big biology)* | `35%` germline `IGHV` carry FR2 `Cys47` & **`55.6%`** (`428/770`) of `J→CH2` CDR3s carry a **lone internal Cys** | [`111-hippo-heavy-chain-igg/`](111-hippo-heavy-chain-igg/) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25465999.svg)](https://doi.org/10.5281/zenodo.25465999) |

*Note: All three are computational replications on primary public sequencing data. Wet-lab confirmation (proteomics, flow cytometry, serum IgG isolation) remains open for each.*
