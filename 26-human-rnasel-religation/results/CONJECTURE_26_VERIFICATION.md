# Independent Raw-Data Verification Audit: Anthropic Claude Conjecture #26

**Claim:** *"Human cells may religate and translate mRNAs cleaved by the antiviral enzyme RNase L"* (`https://conjectures.claude.com/genome-gazing/26`)
**Verdict:** **`PARTIALLY_CONFIRMED`**
**Date:** 2026-12-20

---

## Executive Verdict Breakdown

| Pillar | Dataset & Technology | Independent Audit Result | Sub-Verdict |
| :--- | :--- | :--- | :--- |
| **1. RNase L-dependent `UU/UA` mRNA deletions** | `PRJNA510831` (Burke et al. 2019, A549 Bulk RNA-seq, 2× WT + poly(I:C) vs 2× RNase L KO + poly(I:C), 19.5M reads) | `49/288 (17.0%)` vs `7/236 (3.0%)` `UU/UA` unannotated deletions (`OR = 6.71`, $P = 4.7 \times 10^{-8}$); strict left-aligned `{TT,TA}×{TT,TA}` pairs **`24 vs 0`** ($P = 3.7 \times 10^{-7}$); excess over `+3..+8 nt` shifted control **`+33.34` vs `-3.50`**. Top dinucleotide pairs out of all 256 are literally `TT_TA`, `TA_TT`, `TG_TT`, `TT_TG`. | **CONFIRMED** |
| **2. Native RNA existence (no RT template switching)** | `PRJNA1269731` (Karasik et al. 2026, A549 Nanopore Direct RNA-seq, `SRR33793356` WT + 2-5A vs `SRR33793357` WT Control, 305k mapped reads) | After excluding all reads colinear to any annotated GENCODE v44 isoform: `176/4,385 (4.01%)` vs `69/4,952 (1.39%)` unannotated `UU/UA` CDS deletions ($P = 1.1 \times 10^{-15}$); strict `{TT,TA}×{TT,TA}` pairs **`63 vs 14`** (**5.02x** per mapped read, $P = 2.6 \times 10^{-10}$); excess over shifted control **`+53.5` vs `-37.0`**; out-of-frame `UU/UA` CDS deletions **`96 vs 26`**. | **CONFIRMED** |
| **3. In-vivo translation & A-site stop-codon pausing** | `PRJNA1021597` (Karasik et al. 2024, A549 Ribo-seq, 47.7M raw reads across WT + 2-5A, WT + poly(I:C), RNase L KO + poly(I:C), WT Control) | Exclusive `UU/UA` footprints are only modestly enriched (`27.5` vs `15.6 / 1M CDS`; motif fraction `23.0%` vs `16.1%`, $P = 0.018$). **Critical confounder:** while exclusive `UU/UA` stop-creating footprints show weak A-site enrichment (`3/5 = 60%`, `OR = 7.19`, $P = 0.048$; `2/4 = 50%` after removing canonical-stop-adjacent `KRT81`), **non-`UU/UA` control deletions (`CT/AC`, `GT/CC`, `CT/AA`, `TA/TC`) in the exact same samples show even stronger A-site stop enrichment (`4/5 = 80%`, `OR = 11.32`, $P = 0.0098$)**. | **WEAK / CONFOUNDED** |

**Bottom line:** The **RNA-level phenomenon is real and rock-solid** — RNase L activation genuinely generates `UU`/`UA`-bounded internal mRNA deletions in human A549 cells, cleanly abolished by `RNASEL` knockout and present in native RNA sequenced directly on Nanopore without reverse transcription. However, the **in-vivo translation claim rests on weak, non-specific Ribo-seq evidence**: in our independent audit of `PRJNA1021597`, non-RNase-L control deletions exhibit an *equal or stronger* ribosomal A-site stop-codon pausing signature than `UU/UA` junctions (independently confirming the red-flag caveat noted in Conjecture #26's Limitations), naive footprint counts are heavily confounded by polyubiquitin (`UBB`/`UBC`) 228-nt tandem-repeat indels, and no proteomic/mass-spec evidence of junction peptides exists.

---

## Pillar 1: Bulk RNA-seq WT vs RNase L KO (`PRJNA510831`)

**Method:** Streamed ~4.9M–5.5M single-end 75 bp reads per run from ENA (`SRR8356477`, `SRR8356478` WT + poly(I:C); `SRR8356471`, `SRR8356472` RNase L KO + poly(I:C)). Excluded all reads aligning colinearly (without `>=18 nt` soft-clip) to any annotated GENCODE v44 protein-coding isoform (`minimap2 -ax sr`), then scanned remaining reads with an exact 15-mer prefix/suffix split-read detector (`>=18 nt` exact anchors on both sides, deletions `15–3,000 nt`) across the top 500 expressed canonical A549 transcripts, evaluating microhomology-equivalent placements for `TT`/`TA` (`UU`/`UA`) motifs before both cuts and comparing against `+3..+8 nt` shifted background controls.

| Sample | Mapped Colinear Reads | Unannotated Deletions (All) | `UU/UA` Deletions | Shifted `+3..+8` Bg | Excess `UU/UA` | Excess / 1M Mapped | Strict `{TT,TA}×{TT,TA}` | Top Dinucleotide Pairs (of 256) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| `WT_pIC_rep1` (`SRR8356477`) | 1,831,199 | 125 | **24 (19.2%)** | 5.83 | **+18.17** | **+9.92** | **12** | `TT_TA` (7), `TA_TT` (5), `TG_TT` (4) |
| `WT_pIC_rep2` (`SRR8356478`) | 1,962,088 | 163 | **25 (15.3%)** | 9.83 | **+15.17** | **+7.73** | **12** | `TG_TT` (8), `TA_TT` (7), `TT_TG` (6), `TG_TA` (5), `TT_TA` (5) |
| `KO_pIC_rep1` (`SRR8356471`) | 3,547,167 | 138 | 3 (2.2%) | 6.00 | -3.00 | -0.85 | **0** | `AG_AA` (7), `AA_AG` (6), `AG_CA` (5) |
| `KO_pIC_rep2` (`SRR8356472`) | 2,039,648 | 98 | 4 (4.1%) | 4.50 | -0.50 | -0.25 | **0** | `AG_AA` (4), `AA_AG` (4), `GC_CA` (3) |

- **Pooled WT vs KO:** `49/288 (17.0%)` vs `7/236 (3.0%)`, `OR = 6.71`, one-sided Fisher $P = 4.70 \times 10^{-8}$.
- **Strict left-aligned `{TT,TA}×{TT,TA}` pairs:** **24 in WT vs 0 in KO** despite 47% more mapped reads in KO (5.59M vs 3.79M), Fisher $P = 3.68 \times 10^{-7}$.
- Notably, the minor RNase L cleavage motif `UG` (`TG_TT`, `TT_TG`, `TG_TA`) also surged exclusively in WT + poly(I:C) and vanished in KO.

---

## Pillar 2: Nanopore Direct RNA-seq (`PRJNA1269731`)

**Method:** Streamed ~220 MB (~250k reads) each from `SRR33793356` (`AK_N_008`, A549 WT + 5 µM 2-5A, 4.5 h) and `SRR33793357` (`AK_N_007`, A549 WT Control, 4.5 h). Excluded any read aligning colinearly (no `>=15 nt` `D`/`N`) to *any* annotated GENCODE v44 transcript isoform (`minimap2 -ax map-ont`), then called internal CDS deletions (`15–4,000 nt`, `>=25 nt` flanks, `MAPQ >= 20`, forward strand) with `minimap2 -ax splice -u n`.

| Sample | Mapped Reads | Unannotated CDS Dels | `UU/UA` CDS Dels | Shifted `+3..+8` Bg | Excess `UU/UA` | Strict `{TT,TA}×{TT,TA}` | Out-of-Frame `UU/UA` (`1+2`) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `WT + 2-5A` (`SRR33793356`) | 144,245 | 4,385 | **176 (4.01%)** | 122.5 | **+53.5** | **63** (`436.8 / 1M`) | **96** (48 + 48) |
| `WT Control` (`SRR33793357`) | 161,066 | 4,952 | 69 (1.39%) | 106.0 | -37.0 | **14** (`86.9 / 1M`) | **26** (12 + 14) |

- **Strict `{TT,TA}×{TT,TA}` CDS deletion enrichment:** **5.02x** per mapped read (`63` vs `14`, Fisher $P = 2.59 \times 10^{-10}$).
- **Overall unannotated `UU/UA` CDS fraction:** `4.01%` vs `1.39%`, Fisher $P = 1.15 \times 10^{-15}$.
- Because Nanopore direct RNA sequencing reads native RNA strands directly without reverse transcription, RT template switching is ruled out as the sole source of these junctions.

---

## Pillar 3: Ribosome Profiling & A-Site Stop-Codon Pausing (`PRJNA1021597`)

**Method:** Streamed 8.2M–15.0M raw reads each from `SRR28560293` (WT + 1 µM 2-5A), `SRR28560291` (WT + poly(I:C)), `SRR28560285` (RNase L KO + poly(I:C)), and `SRR28560292` (WT Lipofectamine Control). Empirical soft-clipping and start/stop-codon metagene calibration confirmed a 5-nt 3' UMI, a 2-nt 5' UMI plus frequent 1-nt untemplated 5' RT base (60% of reads), and a sharp ribosomal A-site peak at `+15..+17 nt` (peak `+15 nt` at annotated stop codons). After removing all footprints aligning colinearly to any GENCODE v44 isoform, we ran an exact 10-mer split-read search (`4–400 nt` deletions, `>=10 nt` exact flanks, 27–32 nt footprints, testing both 2-nt and 3-nt 5' trims) across the top 1,000 expressed CDSs, then separated **condition-exclusive** junctions (absent in the opposite group) to eliminate A549 cell-line background indels and polyubiquitin (`UBB`/`UBC`) 228-nt tandem-repeat artifacts.

### Key Findings & Confounders

1. **Tandem-repeat background dominates naive counts:** Before subtracting KO/Ctrl junctions, `UBB`/`UBC` 228-nt tandem-repeat deletions inflated `KO_pIC_Ribo` to `73.7` `UU/UA` fps / 1M CDS vs `43.9` in `WT_25A_Ribo`.
2. **Modest exclusive `UU/UA` footprint enrichment:** After excluding shared/background junctions, `WT_active_EXCLUSIVE` (`WT + 2-5A` + `WT + poly(I:C)`) showed `27.52` `UU/UA` fps / 1M CDS (`56/244 = 23.0%` of exclusive fps) vs `15.57` in `Inactive_KO_Ctrl_EXCLUSIVE` (`71/442 = 16.1%`, Fisher $P = 0.018$) — a modest **1.43x–1.77x** lift compared to 5–7x in RNA-seq / direct RNA.
3. **Non-`UU/UA` control junctions reproduce (and exceed!) the A-site stop-codon pausing signal:**

| Pooled Group (Exclusive Junctions) | Junction Motif Class | Stop in A-site (`15–17`) | Stop out of A-site | Sense in A-site (`15–17`) | Sense out of A-site | Haldane OR | One-sided Fisher $P$ |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `WT_active_EXCLUSIVE` | **`UU/UA` (RNase L)** | **3 (60.0%)*** | 2 | 7 (15.6%) | 38 | **7.19** | `0.048` |
| `WT_active_EXCLUSIVE` | **Non-`UU/UA` (Control)** | **4 (80.0%)** | 1 | 28 (20.7%) | 107 | **11.32** | **`0.0098`** |
| `Inactive_KO_Ctrl_EXCLUSIVE` | `UU/UA` (RNase L) | 0 (0.0%) | 1 | 7 (13.2%) | 46 | 2.07 | `1.0` |
| `Inactive_KO_Ctrl_EXCLUSIVE` | Non-`UU/UA` (Control) | 0 (0.0%) | 0 | 61 (23.6%) | 197 | 3.21 | `1.0` |

*\*Manual sequence inspection revealed that 1 of the 3 `UU/UA` A-site stop hits (`KRT81:1559-1583`, `del=24`) ends just **4 nt upstream of `KRT81`'s canonical annotated stop codon** (`CDS 69–1587`), leaving only **2/4 (50.0%)** bona fide internal `UU/UA` stop-creating footprints (`RDX:621-663` and `HSPA4:2178-2185`). Meanwhile, all 4 non-`UU/UA` A-site stop hits (`TUBB` `CT/AC`, `NFE2L1` `GT/CC`, `ITGB1` `CT/AA`, `SLC7A5` `TA/TC`) lie 98–1,015 nt inside the CDS and lack canonical `UU/UA` motifs at both cuts.*

---

## Conclusion

Conjecture #26 is **`PARTIALLY_CONFIRMED`**:
- **Confirmed:** RNase L-dependent, `UU`/`UA`-bounded internal mRNA deletions are unmistakably real in human A549 cells (`24 vs 0` strict pairs in WT vs `RNASEL` KO bulk RNA-seq; `5.02x` enrichment in Nanopore direct RNA-seq without reverse transcription).
- **Not confirmed / Confounded:** The leap from RNA-level junctions to **in-vivo translation of RNase L-religated mRNAs** is not robustly supported by `PRJNA1021597` Ribo-seq alone, because (i) exclusive `UU/UA` footprint enrichment is weak (`1.4–1.8x`), (ii) junction-created stop-codon counts in the A-site are tiny (`2/4` internal hits across 26.4M WT active reads), and (iii) **non-`UU/UA` control deletions show an even stronger A-site stop-codon enrichment (`4/5 = 80%`, `OR = 11.32`, $P = 0.0098$)** in the same RNase L-activated libraries, indicating a non-specific mechanism or library/selection confounder rather than clean proof of RNase L-specific religation-translation. Direct proteomic detection of junction peptides or orthogonal `RTCB` genetic rescue of specific translated neo-ORFs remains necessary to prove translation.
