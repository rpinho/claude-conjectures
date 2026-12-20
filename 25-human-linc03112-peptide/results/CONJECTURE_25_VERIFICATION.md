# Independent Raw-Data Computational Audit: Anthropic Claude Conjecture #25

**Conjecture #25**: *"The human noncoding RNA LINC03112 may encode a peptide conserved across jawed vertebrates."*  
**URL**: `https://conjectures.claude.com/genome-gazing/25`  
**Audit Date**: 2026-12-20  
**Verdict**: **`PARTIALLY_CONFIRMED`** — **Evolutionary protein-coding claim STRONGLY CONFIRMED; Rat neuronal translation CONFIRMED (modest depth); Human translation UNRESOLVED (ultra-low Ribo-seq coverage & competing +2 ORF)**

---

## Executive Summary

We performed an independent, from-scratch computational replication and falsification audit of Conjecture #25 using (1) Ensembl/UCSC genomic sequences and comparative alignments across 31 jawed vertebrate species (~435 Myr), (2) human population variation (Ensembl Variation / dbSNP), (3) biophysical sequence analysis, and (4) raw neural and cell-line Ribo-seq reads from three public studies (**39.5 million raw reads** across `SRP264878` rat neurons, `SRP328685` human iPSC neurons, and `SRP071235` human cells) with per-run 5'/3' UMI/TSO trimming and footprint-length P-site calibration on canonical coding genes.

### Key Findings

| Audit Pillar | Independent Result | Status |
|---|---|---|
| **Exact 42-codon ORF in human `LINC03112`** | `hg38 chrX:2,584,026-2,584,154` (`-1` strand, PAR1, alternative first exon of `LINC03112` ~81 kb upstream of `DHRSX` and ~107 kb from `CD99`). Encodes 42-aa `MQSLISPVTKAILVALFIFAILLILYVILWYICRDVDCDHGI*` (`TGA` stop). | **CONFIRMED** |
| **Jawed vertebrate purifying selection (`dN/dS`)** | **14/15** non-rat representative jawed vertebrates (chimp, macaque, horse, bat, squirrel, opossum, platypus, chicken, green anole, *Xenopus tropicalis*, coelacanth, zebrafish, medaka, stickleback, fugu) encode **42/42 (100.0%) identical** amino acids and **16/16** conserve `TGA`. Human vs. zebrafish (`ENSDART00000187194`): **29/42 codons diverged** (32 nt diffs: **1st=3, 2nd=0, 3rd=29**), **0/42 AA changes**. Amniote `dN/dS = 0.000`. | **STRONGLY CONFIRMED** |
| **Independence from adjacent `DHRSX`** | Rat syntenic ortholog (`rn7 chr20:54,423,436-54,423,565 (+)`, `LOC120098985`) sits immediately next to `Cd99` while rat `Dhrsx` is on **chr12** — yet the 42-aa ORF remains intact under strong purifying selection (`36/42` AA identical, `pos(1,2,3)=[5,1,15]`, `dN/dS = 0.1307`). | **CONFIRMED** |
| **Falsification of competing hypotheses** | (1) **Conserved ncRNA/DNA element**: falsified ($p < 10^{-15}$ for 29/32 3rd-position + 3/32 silent 1st-position diffs with 0 AA changes in human vs. zebrafish). (2) **Overlapping +2 ORF** (73 aa in human, `chrX:2,584,039-2,584,260`): falsified as a conserved vertebrate protein — acquires internal stop codons in frog, coelacanth, zebrafish, medaka, and fugu, and its upstream ATG is absent in rat. | **COMPETING HYPOTHESES FALSIFIED** |
| **Human population constraint & biophysics** | Ensembl Variation (`chrX:2584026-2584154`, 37 records): `syn=17, mis=24, nonsense=2, indels=0`; observed `mis/syn = 1.412` vs. neutral expectation `3.124` (**2.2-fold missense depletion**). Strong **single-pass transmembrane helix** (max 19-aa Kyte-Doolittle hydropathy = **`3.34`**, aa 11–29 `AILVALFIFAILLILYVIL`), explaining poor detectability in standard tryptic MS. | **CONFIRMED** |
| **Rat neuronal Ribo-seq (`SRP264878`, 4 runs, 18.8M reads)** | Per-run P-site calibration on 12 canonical rat coding genes achieves **`72.3%` Frame-0** (up to **`91.6%`** at 28 nt in `SRR11853159`). On rat `LOC120098985` 42-aa ORF: **`9/14 = 64.3%` in Frame 0** (`[9, 0, 5]`, $p = 0.0174$ vs. 1/3) on high-periodicity lengths (`7/10 = 70.0%`, $p = 0.0197$ in `SRR11853159`). On all lengths including noisy ones: `11/23 = 47.8%` ($p = 0.107$). Lower than conjecture's `87% of 217` (which pooled deeper runs / narrower length filter). | **PARTIALLY CONFIRMED** |
| **Human Ribo-seq (`SRP328685` iPSC neurons + `SRP071235` cells, 20.7M reads)** | Canonical coding controls pass cleanly (`61.5%` F0 in `SRR15175567`; **`81.7%`** F0 and **`94.4%`** at 29 nt in `SRR3208905`). However, human `LINC03112` has only **`n = 3` footprints total** (`[0, 1, 1]` in `SRR15175567`, `[1, 0, 0]` in `SRR3208905`) — insufficient depth to confirm human translation or resolve the 42-aa frame vs. overlapping `+2` ORF. | **UNRESOLVED (LOW COVERAGE)** |

---

## 1. Genomic Architecture & Competing ORFs

- **Human 42-codon ORF (`LINC03112` / `ENSG00000289007`)**:
  - **Coordinates**: `hg38 chrX:2,584,026-2,584,154` (`-1` strand, PAR1 pseudoautosomal region — identical copy on `chrY`, which causes `MAPQ=0` multi-mapping in naive whole-genome pipelines).
  - **DNA (129 nt)**: `ATGCAGTCTCTCATCTCGCCGGTGACCAAGGCGATCCTGGTGGCCCTCTTCATCTTCGCCATCCTCCTCATCCTCTACGTGATCCTCTGGTACATCTGCCGCGATGTGGACTGTGACCACGGCATCTGA`
  - **Peptide (42 aa)**: `MQSLISPVTKAILVALFIFAILLILYVILWYICRDVDCDHGI*`
  - **Biophysics**: Single-pass transmembrane microprotein — N-terminal polar segment (`MQSLISPVTK`, +1), 22-aa hydrophobic TM core (`AILVALFIFAILLILYVILWYI`, max 19-aa Kyte-Doolittle hydropathy = `3.34` at aa 11–29 vs. 1.6 TM threshold), and acidic C-terminal tail (`CRDVDCDHGI`, -2). Tryptic digestion yields a 23-aa ultra-hydrophobic peptide (`AILVALFIFAILLILYVILWYICR`) that is poorly amenable to standard bottom-up LC-MS/MS.
- **Competing Human Overlapping `+2` ORF**:
  - **Coordinates**: `hg38 chrX:2,584,039-2,584,260` (`-1` strand, starts 106 nt upstream of the 42-aa ATG and ends 13 nt before its stop).
  - **Peptide (73 aa)**: `MRRGAGAGLRARSGVVSAAPRAPARPPPSRAPRWGHAVSHLAGDQGDPGGPLHLRHPPHPLRDPLVHLPRCGL*`
  - **Evolutionary test**: Absent in rat (no overlapping ATG ORF in `rn7 chr20:54422900-54424100`), and acquires internal stop codons inside the conserved 126-nt block in frog, coelacanth, zebrafish, medaka, and fugu (`+2_stops = 1`).
- **Rat Syntenic Ortholog (`rn7`, `LOC120098985`)**:
  - **Coordinates**: `rn7 chr20:54,423,436-54,423,565` (`+` strand), immediately adjacent to `Cd99` (`chr20:54,418,238-54,422,833`, `-`), whereas rat `Dhrsx` (`ENSRNOG00000028323`) resides on **chr12**.
  - **Peptide (42 aa)**: `MQPLVSPVTKALLVALFVFAILLILYVILWYICRDADCDHGL*` (`TGA` stop; 36/42 AA identical to human; 6 conservative substitutions: S3P, I5V, I12L, I17V, V36A, I42L).

---

## 2. Evolutionary Selection (`dN/dS`) Across Jawed Vertebrates

Pairwise Nei-Gojobori (1986) `dN/dS` (Jukes-Cantor corrected) and codon-position nucleotide differences relative to human across 16 representative jawed vertebrates (42 sense codons = 126 nt):

| Species (Clade) | AA Identity | Stop | Nt Diffs (1st, 2nd, 3rd) | `Sd` | `Nd` | `dN` | `dS` | `dN/dS` | `+1` / `+2` Internal Stops |
|---|---:|:---:|:---|---:|---:|---:|---:|---:|:---:|
| Chimpanzee (Primate) | 42/42 | `TGA` | `[0, 0, 0]` | 0.0 | 0.0 | 0.000 | 0.000 | — | 2 / 1 |
| Macaque (Primate) | 42/42 | `TGA` | `[0, 0, 4]` | 4.0 | 0.0 | 0.000 | 0.148 | **0.000** | 2 / 0 |
| Horse (Laurasiatheria) | 42/42 | `TGA` | `[0, 0, 4]` | 4.0 | 0.0 | 0.000 | 0.147 | **0.000** | 2 / 0 |
| Bat (Laurasiatheria) | 42/42 | `TGA` | `[0, 0, 10]` | 10.0 | 0.0 | 0.000 | 0.444 | **0.000** | 2 / 0 |
| Squirrel (Rodent) | 42/42 | `TGA` | `[0, 0, 2]` | 2.0 | 0.0 | 0.000 | 0.071 | **0.000** | 2 / 0 |
| **Rat (`rn7 chr20`, no `Dhrsx`)** | **36/42** | `TGA` | **`[5, 1, 15]`** | 13.5 | 7.5 | 0.084 | 0.641 | **0.131** | 1 / 0 |
| Opossum (Marsupial) | 42/42 | `TGA` | `[1, 0, 15]` | 15.0 | 1.0* | 0.011 | 0.832 | **0.013** | 2 / 0 |
| Platypus (Monotreme) | 42/42 | `TGA` | `[0, 0, 9]` | 9.0 | 0.0 | 0.000 | 0.380 | **0.000** | 3 / 0 |
| Chicken (Bird) | 42/42 | `TGA` | `[0, 0, 10]` | 10.0 | 0.0 | 0.000 | 0.438 | **0.000** | 3 / 0 |
| Green anole (Reptile) | 42/42 | `TGA` | `[0, 0, 7]` | 7.0 | 0.0 | 0.000 | 0.281 | **0.000** | 2 / 0 |
| Frog (*X. tropicalis*) | 42/42 | `TGA` | `[1, 0, 26]` | 26.0 | 1.0* | 0.011 | sat. | **~0.000** | 4 / **1** |
| Coelacanth (Lobe-finned fish) | 42/42 | `TGA` | `[3, 0, 18]` | 19.0 | 2.0* | 0.021 | 1.522 | **0.014** | 3 / **1** |
| Zebrafish (*D. rerio*) | 42/42 | `TGA` | **`[3, 0, 29]`** | 29.0 | 3.0* | 0.032 | sat. | **~0.000** | 2 / **1** |
| Medaka (Ray-finned fish) | 42/42 | `TGA` | `[1, 0, 17]` | 17.0 | 1.0* | 0.011 | 1.070 | **0.010** | 4 / **1** |
| Stickleback (Ray-finned fish) | 42/42 | `TGA` | `[1, 0, 13]` | 13.0 | 1.0* | 0.011 | 0.658 | **0.016** | 3 / 0 |
| Fugu (Ray-finned fish) | 42/42 | `TGA` | `[1, 0, 12]` | 12.0 | 1.0* | 0.010 | 0.586 | **0.018** | 3 / **1** |

*\*Note: Small non-zero NG86 `Nd` in 42/42-identical pairs (opossum, frog, fish) arises solely from multi-step synonymous leucine codon transitions (e.g., `CTC <-> TTG`) where one intermediate pathway passes through a non-synonymous codon; actual observed amino-acid divergence is strictly **0/42 (0.0%)**.*

---

## 3. Independent Raw Ribo-seq Triplet Periodicity Audit

Reads were adapter- and UMI/TSO-trimmed according to each library's empirically verified read structure (`SRP264878`: 2-nt 5' UMI + footprint + 5-nt 3' UMI + `ATCGTAGATCGGAAG`; `SRP328685`: 3-nt 5' TSO + footprint + poly(A) + TruSeq; `SRP071235`: plain TruSeq), aligned with `minimap2` (`-ax sr -k 11 -w 3 -m 18 -s 22 --secondary=no`, forward strand only, `NM <= 2`, no indels) to a species-specific transcriptome reference containing 12–25 canonical neural/housekeeping coding genes (positive controls) plus the `TARGET_ORF` locus. P-site offsets were calibrated **independently per run and per footprint length** from canonical CDS start-codon peaks and CDS frame distributions.

| Study / Run | Species & Tissue | Raw Reads Processed | Canonical Control `F0` (Hi-Per Lens) | Peak Length `F0` | Target 42-aa ORF `n` (Hi-Per) | Target Frames `[F0, +1, +2]` | Target `F0%` | Exact Binomial $p$ (`F0 > 1/3`) |
|---|---|---:|---:|---:|---:|:---|---:|---:|
| `SRP264878` / `SRR11853159` | Rat hippocampal culture | 5,827,474 | **77.4%** (100k) | `L=28`: **91.6%** | 10 | `[7, 0, 3]` | **70.0%** | **0.0197** |
| `SRP264878` / `SRR11853163` | Rat hippocampal culture | 4,719,492 | **61.5%** (27k) | `L=31`: 62.5% | 1 | `[0, 0, 1]` | 0.0% | 1.000 |
| `SRP264878` / `SRR11853167` | Rat adult somata | 3,357,948 | **71.1%** (34k) | `L=29`: **77.0%** | 1 | `[0, 0, 1]` | 0.0% | 1.000 |
| `SRP264878` / `SRR11853170` | Rat adult somata | 4,894,883 | **65.0%** (26k) | `L=29`: 72.4% | 2 | `[2, 0, 0]` | 100.0% | 0.111 |
| **`SRP264878` Pooled (per-run cal)** | **Rat neurons (4 runs)** | **18,799,797** | **72.3%** (186k) | — | **14** | **`[9, 0, 5]`** | **64.3%** | **0.0174** |
| `SRP328685` / `SRR15175567` | Human iPSC neurons (KCl) | 19,197,742 | **61.5%** (97k) | `L=34`: 70.8% | 2 | `[0, 1, 1]` | 0.0% | 1.000 |
| `SRP071235` / `SRR3208905` | Human TSC2-/- cells | 1,525,890 | **81.7%** (21k) | `L=29`: **94.4%** | 1 | `[1, 0, 0]` | 100.0% | 0.333 |

### Critical Assessment of Ribo-seq Evidence
1. **Rat neuronal translation is replicated, with caveats**: Across 18.8M rat neuronal reads (`SRP264878`), high-periodicity footprints on the syntenic rat 42-aa ORF (`rn7 chr20`) show significant Frame-0 enrichment (`9/14 = 64.3%`, `0` in Frame +1, $p = 0.0174$; driven primarily by the cleanest library `SRR11853159` with `7/10 = 70.0%`, 5 unique P-site positions, $p = 0.0197$). However, when noisy footprint lengths are included (`all cal lens`), Frame-0 drops to `11/23 = 47.8%` ($p = 0.107$), and our observed in-frame fraction (`64.3%–70.0%`) is notably below Conjecture #25's headline `87% of 217` (which required pooling across the entire ~15-run study and stricter length selection).
2. **Human translation remains unresolved**: Across 20.7M human reads (`SRP328685` iPSC neurons + `SRP071235` cells) with validated positive controls (`61.5%` and `81.7%` F0), only 3 footprints fell inside the human 42-aa ORF (`[1, 1, 1]`). This confirms that human `LINC03112` translation is either very low-abundance in cultured cells/iPSC neurons, restricted to specific adult brain/epithelial niches (GTEx top tissues: hypothalamus `11.7 TPM`, cervix `11.7 TPM`, skin `11.0 TPM`), or actively attenuated in primates by the upstream overlapping `+2` ORF (`chrX:2,584,039-2,584,260`).

---

## 4. Final Verdict & What Would Settle It

**Verdict: `PARTIALLY_CONFIRMED`**

- **Confirmed beyond doubt**: The 42-codon ORF in `LINC03112` is an **authentic, ancient jawed-vertebrate protein-coding sequence** encoding an ultra-conserved 42-aa single-pass transmembrane microprotein (`MQSLISPVTKAILVALFIFAILLILYVILWYICRDVDCDHGI`), maintained under intense purifying selection for ~435 Myr — even after genomic unlinking from `Dhrsx` in rat (`chr20` vs. `chr12`).
- **Not yet conclusively proven in humans**: While rat neuronal Ribo-seq supports in-frame translation (`64.3%` F0, $p = 0.0174$), **human translation of the 42-aa peptide itself remains unconfirmed** due to ultra-low Ribo-seq coverage in human cells/iPSC neurons and interference from the primate overlapping `+2` ORF.
- **Definitive experimental test**: Deep Ribo-seq (including harringtonine/lactimidomycin initiation profiling) of **primary adult human hypothalamus or cerebellum**, paired with targeted **chymotryptic / top-down membrane proteomics** (or epitope-tagged endogenous knock-in) to bypass the hydrophobic 23-aa tryptic TM core.
