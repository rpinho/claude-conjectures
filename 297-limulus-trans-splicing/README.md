# Conjecture 297 — *Limulus polyphemus* Inter-Chromosomal BTB–Zinc-Finger Trans-Splicing

Independent raw-data test of [Claude Conjecture #297](https://conjectures.claude.com/genome-gazing/297).

**Status:** **RNA-level confirmed across two independent horseshoe crabs and two sequencing technologies** (native ONT direct RNA + bulk Illumina HiSeq 2500). Genomic DNA verification (`SAMN38786785` / `PRJNA1051539`) to rule out structural rearrangements remains the next step.

## Public Datasets Used
- **Reference assembly:** *Limulus polyphemus* chromosome-level genome [`GCA_047678235.1`](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_047678235.1/) (1.8 GB)
- **Long-read native RNA (Crab 1):** [`SRR28963436`](https://www.ncbi.nlm.nih.gov/sra/SRR28963436) (Oxford Nanopore direct RNA, zero reverse transcription — physically immune to RT template-switching; 1,018,760 alignments via `minimap2 -ax splice -uf -k14`)
- **Independent bulk short-read RNA (Crab 2):** [`SRR2616680`](https://www.ncbi.nlm.nih.gov/sra/SRR2616680) (Illumina HiSeq 2500 whole-body RNA-seq; 13,743,526 valid 150-bp reads scanned before trailing archive CRC error)

## Key Verified Results
- **Single donor hub:** `CM106010.1:31707669 (-)` (chr10 BTB exon)
- **Replicated cross-chromosome junctions:** **23 deduplicated canonical `GT–AG` junctions** across **6 target chromosomes** (`CM106003.1`, `CM106004.1`, `CM106008.1`, `CM106016.1`, `CM106021.1`, `CM106023.1`)
- **In-frame C2H2 zinc-finger fusions:** **20 of 23 (87.0%)** encode a canonical `C-X2-4-C-X12-H-X3-5-H` zinc-finger motif in-frame with the chr10 BTB donor before the first stop codon
- **Full-read split & PCR-duplicate audit:** 50 donor-specific 150-bp Illumina reads spanning **46 distinct start offsets** (8.0% repeated starts, ruling out PCR duplication); **0 of 51** reads match contiguously anywhere in the 1.8 GB assembly (including all unplaced scaffolds, even allowing 3 edits)
- **Negative controls:** **0** scrambled donor–acceptor control probes hit across all 13.74M Illumina reads

## Files
- [`results/CONJECTURE_297_FINAL_VERIFICATION.md`](results/CONJECTURE_297_FINAL_VERIFICATION.md) — Final deduplicated full-read & translation audit
- [`results/stage1b_probes.tsv`](results/stage1b_probes.tsv) — All 392 strand-corrected GT–AG junction & scrambled control probes
- [`results/stage1b_SRR2616680_bothstrands.json`](results/stage1b_SRR2616680_bothstrands.json) — Exact Illumina 30-mer hit counts and sample read IDs
- [`scripts/`](scripts/) — `analyze_trans_splicing.py`, `stage1b_probes.py`, `stage1b_scan.cpp`
