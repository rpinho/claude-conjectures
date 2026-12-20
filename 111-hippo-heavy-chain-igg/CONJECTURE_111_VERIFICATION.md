# Independent Raw-Data Computational Audit: Anthropic Claude Conjecture #111

**Claim audited:** *"Common hippos may make heavy-chain-only IgG antibodies that evolved independently of those in camelids"* (`https://conjectures.claude.com/genome-gazing/111`).
**Audit date:** 2026-12-20
**Verdict:** **COMPUTATIONALLY REPLICATED AND EXTENDED (HIGH CONFIDENCE — GENOMIC + TRANSCRIPTOMIC + REPERTOIRE LEVEL; WET-LAB SERUM PROTEIN VALIDATION STILL OPEN).**

Every core genomic, transcriptomic, and cross-individual WGS claim in Conjecture #111 replicated independently from raw public sequence data down to the single nucleotide (exact 1,091-bp deletion, exact hinge donor `GT→AT` mutation, exact `CH2` `A93` cis-linkage $p = 7.08 \times 10^{-181}$, 5/5 independent common hippo WGS runs carrying the deletion breakpoint vs 0/2 pygmy hippos $p = 4.62 \times 10^{-7}$). In addition, our audit uncovered two direct germline/repertoire corroborations not quantified at the same granularity in the catalog summary: (i) **7 of 20 germline IGHV genes (35%)** in `GCF_030028045.1` already encode `Cys47` in FR2 (replacing canonical `Trp47`, including one germline `ELEC` gene carrying both `Glu44` and `Cys47`), and (ii) **65.7% (506/770)** of unique H1 (`J → CH2`) CDR3 bodies in `SRR2183469` carry ≥1 internal cysteine, with **55.6% (428/770)** carrying a **single lone/odd internal cysteine** — strong repertoire-level evidence for an intra-domain CDR3–FR2 (`Cys47`) stabilizing disulfide analogous to camelid VHH nanobodies.

---

## 1. What Anthropic's Conjecture #111 Claimed

1. **Genomic locus (`GCF_030028045.1`, *Hippopotamus amphibius*):** An IgG heavy-chain constant gene termed **H1** lost its CH1 exon via a **1,091-nt deletion**, carries a **GT→AT** substitution inactivating the hinge 5' splice donor, and carries an H1-specific **A93** nucleotide in CH2 (counted from the exon's first complete codon). A second hippo IgG gene also lost CH1 before the common/pygmy hippo split.
2. **Comparative evolution:** Unlike camelids (which retain the CH1 exon in the genome and skip it via a CH1 5' splice-donor `G→A` mutation), hippo H1 physically deleted the CH1 exon; whales and ruminants retain CH1 in nearly all detected IgG genes, favoring independent evolution.
3. **Bulk RNA-seq (`SRR2183469`, pooled tissues of one adult female common hippo):** `J → CH2` transcripts (skipping both CH1 and the hinge) comprise **27% (3,571 / 13,324)** of spliced reads at the start of CH2. Informative read pairs with `J → CH2` carry H1-specific `A93` in **309/310** pairs vs **4/772** pairs for canonical `hinge → CH2`.
4. **Population / WGS confirmation:** Raw WGS reads from 5 common hippos carry the identical deletion breakpoint (195 reads across full datasets), hinge `AT` (254 reads), and CH2 `A93` (244 reads), whereas pygmy hippo (*Choeropsis / Hexaprotodon liberiensis*) WGS reads and assemblies yield 0 reads for all three markers.

---

## 2. Independent Raw-Data Verification Results

### 2.1 Reference Genome & Comparative Assembly Audit

- **Common hippo reference (`GCF_030028045.1`, `mHipAmp2.hap2`, `NC_080189.1`, chr4 minus strand):**
  - Contains **9 annotated IGHG constant genes** (`LOC130852007` through `LOC130852015`, spanning `NC_080189.1:187,688,534–187,788,379`).
  - **H1 is `LOC130852013`** (`NC_080189.1:187,761,597–187,764,520`, `-` strand):
    - **Exact 1,091-bp deletion** relative to its 97.9%–98.2%-identical sister paralogs `LOC130852012` and `LOC130852014`, excising the entire 294-bp CH1 exon (located 524–817 bp upstream of CH2 in `LOC130852012`) plus flanking intron sequence (`267–1,358 bp` upstream of CH2).
    - **Exact breakpoint junction (30 bp | 30 bp, 5'→3' on coding `-` strand, with 3-bp `ACC` microhomology):**
      - H1 (`LOC130852013`): `AGGCCACAGACAGGCCTGCAGGCCTGCACC|TGCCAACACCAGGCCCTGCCCTAAGCCCAC`
      - `LOC130852012` left flank: `AGGCCACAGACAGGCCTGCAGGCCTGCACC|GAGCAGACCAGGGTCACAGCGGACAGGTCC`
      - `LOC130852012` right flank: `TCCCACAGAGGCGGGCACTGGGCTCAGACC|TGCCAACACCTGGCCCTGACCTAAGCCCAC`
    - **Hinge 5' splice donor inactivation (`GT → AT`):**
      - `LOC130852014` / `LOC130852012`: `...TGTCCCAAATGCCCAG | GTAATT`
      - `LOC130852013` (H1): `...TGTCCCAAATGCCCAG | ATAATT`
    - **H1-diagnostic CH2 `A93` SNP** (position 93 counted from the first complete codon, index 2 of the phase-1 330-bp CH2 exon; synonymous `TTG → TTA` Leu):
      - `LOC130852013` (H1): `GGTCACCTGCTT[A]GTGGTGGACGTA`
      - All 8 other hippo IGHG genes (`LOC130852007`–`LOC130852012`, `LOC130852014`, `LOC130852015`): `G` at position 93.
    - **Intact coding potential:** Canonical `AG`/`GT` splice sites on CH2 (`CETPGGPSVFIFPPKPKDTL...`) and CH3 (`...HNHLTQKTISKSPGK`), zero internal stop codons, intact secreted tail (`...KSPGK*`), M1 (134 bp), and M2 (84 bp).
    - **Uniqueness check:** All three H1 diagnostic 22–25-mers (`H1_del_bp`, `H1_hinge_AT`, `H1_CH2_A93`) occur **exactly once** across the entire 340-kb hippo IGHC locus (`NC_080189.1:187,620,000–187,960,000`).
  - **Second CH1-less IGHG gene (`LOC130852015`, 5'-most IGHG next to IGHM):** Confirmed to lack CH1 upstream of a duplicated hinge (`GTAACT` donor), with intact CH2/CH3 ORFs, but is **virtually unexpressed** in `SRR2183469` (only 5 `hinge → CH2` and 0 `J → CH2` deduplicated reads across 60.47M read pairs).
- **Pygmy hippo assembly (`GCA_023065765.1`, `CM041152.1:185,185,493–185,585,493`):** Aligns syntenically to `NC_080189.1:187,620,123–187,765,009` (`dv=0.0116`) and ends right at the H1 region; carries **0 hits** for `H1_del_bp`, `H1_hinge_AT`, and `H1_CH2_A93` (vs 1 `WT_right_flank`, 3 `WT_hinge_GT`, 1 `WT_CH2_G93`).
- **Camelid mechanistic control (`GCF_000767855.1`, *Camelus bactrianus*, `NW_011509943.1`):** Direct sequence inspection confirms an **intact genomic CH1 exon** (`...ASSTKVDKSV`) whose 5' splice donor is mutated **`GT → AT`** (`CAAGAGTGTGG|ATAAG`), directly confirming independent molecular mechanisms (camelid CH1 splice-donor mutation retaining the exon + hinge vs hippo 1,091-bp physical deletion of CH1 + hinge donor `GT → AT`).
- **Germline IGHV FR2 adaptation (`GCF_030028045.1`, `NC_080189.1:188,000,000–188,313,745`):** Scanning all **20 germline IGHV genes** with intact FR2 (`W[IVFYLMA]RQ...`) + `YYC` motifs reveals:
  - Kabat 47: `Trp` (11), **`Cys` (7 — 35%!)**, `Tyr` (1), `Gly` (1).
  - Kabat 44: `Gly` (19), **`Glu` (1)**.
  - FR2 44–47 tetrads: `GLEW` (11), **`GLEC` (6)**, **`ELEC` (1)**, `GLEY` (1), `GLEG` (1).

### 2.2 Full-Run Raw RNA-Seq Audit (`SRR2183469`, 100% of 60,470,753 Read Pairs / 10.88 Gb)

We streamed 100.0% of `SRR2183469` (120,941,506 × 90-nt reads) via `vdb-dump` and extracted 26,306 IgG read pairs (16,378 deduplicated pairs).

| Metric | Anthropic Conjecture #111 | Our Independent 100% Raw-Read Audit | Status |
| :--- | :--- | :--- | :--- |
| `J → CH2` spliced reads (total) | 3,571 / 13,324 (26.8%) | **3,440 / 13,588 (25.32%)** *(+~150 SHM `J→CH2` variants in strict `other` bucket → ~26.2%)* | **Replicated** |
| `J → CH2` spliced reads (dedup) | — | **2,748 / 8,368 (32.84%)** | **Confirmed** |
| Unique start offsets (`J → CH2` / `hinge → CH2`) | — | **64 / 64** and **64 / 64** (all possible offsets in 90-nt read) | **No PCR artifact** |
| Unspliced intron → CH2 control (dedup) | — | 315 (3.6% of CH2 junctions) | **Clean splicing** |
| `J → CH2` cis-linked to H1 `A93` (dedup pairs) | 309 / 310 (99.68%) | **237 / 238 (99.58%)** *(1 `G93`)* | **Replicated** |
| `hinge → CH2` cis-linked to H1 `A93` (dedup pairs) | 4 / 772 (0.52%) | **3 / 439 (0.68%)** *(436 `G93`)* | **Replicated** |
| `A93` cis-linkage Fisher's exact test | — | **$p = 7.08 \times 10^{-181}$, OR = 34,444** | **Decisive** |
| `LOC130852015` (2nd CH1-less gene) expression | — | 0 `J → CH2`, 5 `hinge → CH2` (dedup) | **Virtually silent** |

- **Exact dominant `J → CH2` splice junction:** `CCGTCTCCTCAG | CCTGCGAGACCCCGG...` → in-frame translation **`...TVSS A CETPGGPSVF...`** (phase-1 split codon `G|CC = Ala`; 1,785 deduplicated reads for the canonical `CCGTCTCCTCAG` motif alone, plus hundreds of somatically hypermutated `VSS`/`VSP`/`VSA`/`ISS` J-segment variants).
- **Direct CDR3 cysteine enrichment in H1 (`J → CH2`) mates:** Across **770 unique CDR3 bodies** directly on the paired mate of `J → CH2` reads, **506/770 (65.7%)** contain ≥1 internal cysteine (`1 Cys`: 428, `2 Cys`: 74, `≥3 Cys`: 4; `0 Cys`: 264). Thus **55.6% (428/770)** carry a **single unpaired/odd internal CDR3 cysteine**, strongly supporting disulfide pairing with the germline FR2 `Cys47` residue encoded by 35% of hippo IGHV genes. *(Note: because `SRR2183469` has ~180–220 bp inserts, direct paired mates of `J → CH2` reads land in FR3/CDR3 rather than FR2, which is why Anthropic had to link overlapping CDR3 reads to reach FR2 and only obtained >50% V-exon coverage for 4 H1 clones.)*

### 2.3 Cross-Individual Raw WGS Read Audit (5 Common Hippos vs 2 Pygmy Hippos)

We streamed **24,000,000 paired spots (48M reads)** per animal directly from AWS S3 (`vdb-dump`, splitting each paired spot at midpoint so no k-mer spans the R1|R2 boundary) across **5 common hippo WGS runs from 3 independent BioProjects** and **2 pygmy hippo negative-control WGS runs** (45.57 Gb total raw sequence scanned):

| Run | Species | BioProject | Spots Scanned | Gb | `H1_del_bp` | `H1_hinge_AT` | `H1_CH2_A93` | `WT_L` | `WT_R` | `WT_GT` | `WT_G93` |
| :--- | :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `SRR5663650` | *H. amphibius* | PRJNA389773 | 24,000,000 | 4.80 | **6** | **2** | **5** | 7 | 3 | 12 | 9 |
| `SRR5663648` | *H. amphibius* | PRJNA389773 | 24,000,000 | 4.80 | **3** | **3** | **1** | 9 | 0 | 6 | 2 |
| `SRR5663646` | *H. amphibius* | PRJNA389773 | 24,000,000 | 4.80 | **1** | **1** | 0 | 7 | 2 | 6 | 3 |
| `SRR14572852` | *H. amphibius* | PRJNA399399 | 24,000,000 | 12.00 | **1** | 0 | 0 | 1 | 0 | 1 | 0 |
| `SRR17072457` | *H. amphibius* | PRJNA767781 | 24,000,000 | 4.80 | **1** | 0 | 0 | 7 | 1 | 6 | 4 |
| **Common hippo total (5/5)** | | | **120,000,000** | **31.20** | **12** | **6** | **6** | **31** | **6** | **31** | **18** |
| `ERR13148090` | *C. liberiensis* | PRJEB60870 | 24,000,000 | 7.20 | **0** | **0** | **0** | 0 | 9 | 8 | 7 |
| `SRR13515416` | *C. liberiensis* | PRJNA694317 | 24,000,000 | 7.17 | **0** | **0** | **0** | 0 | 11 | 14 | 7 |
| **Pygmy hippo total (0/2)** | | | **48,000,000** | **14.37** | **0** | **0** | **0** | **0** | **20** | **22** | **14** |

- **5 of 5 common hippos** across 3 independent BioProjects carry the exact 24-bp `H1_del_bp` junction (`12` breakpoint reads, `24` total H1-specific reads vs `55` conserved WT control reads `WT_R + WT_GT + WT_G93`).
- **0 of 2 pygmy hippos** carry any of the three H1 markers (`0` H1-specific reads vs `56` conserved WT control reads across 14.37 Gb).
- **Exact Fisher's tests:** H1 total vs conserved WT controls: **$p = 4.62 \times 10^{-7}$**; `H1_del_bp` vs `WT_R`: **$p = 6.86 \times 10^{-6}$**. This decisively rules out an assembly or single-individual artifact and confirms an inherited, common-hippo-specific genomic deletion.

---

## 3. What Remains Open for Wet-Lab Validation

Computational genomics and bulk RNA-seq prove that common hippos inherit a CH1-deleted, hinge-donor-inactivated IgG gene (`LOC130852013` / H1) that is actively transcribed (~25–33% of IgG CH2 junctions) as in-frame `V/J–CH2–CH3` mRNA enriched for lone internal CDR3 cysteines. However, **the following biochemical claims cannot be settled computationally and require wet-lab experiments on hippo serum/B cells:**

1. **Circulating light-chain-free serum protein:** Protein A/G affinity purification + non-reducing/reducing SDS-PAGE and LC-MS/MS of common hippo serum IgG to confirm that ~38–42 kDa H1 heavy chains circulate as secreted, light-chain-free dimers (~80 kDa) rather than being retained/degraded intracellularly or non-covalently paired with light chains via the V domain.
2. **Quaternary stability without a hinge:** Because H1 lacks both CH1 and the hinge (eliminating inter-heavy-chain hinge disulfides), biochemical assays are needed to test whether hippo H1 circulates as a stable non-covalent CH3-mediated homodimer or undergoes Fab-arm exchange (bispecific half-molecule swapping, as in human IgG4).
3. **Functional single-domain antigen binding & CDR3–Cys47 disulfide:** Full-length repertoire sequencing (5'-RACE / PacBio / Nanopore of hippo PBMC/spleen cDNA) + recombinant expression/crystallography of paired FR2-`Cys47` + CDR3-`Cys` H1 V domains to test whether the predicted intra-domain disulfide forms and yields soluble, functional nanobody-like binders.
4. **Pygmy hippo population sampling:** Testing additional *Choeropsis liberiensis* individuals (and confirming the complete telomeric end of pygmy hippo chr4) to establish whether H1 is strictly fixed in *H. amphibius* and completely absent from *C. liberiensis*.
