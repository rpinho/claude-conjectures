Wrote the [final verification report](results/CONJECTURE_297_FINAL_VERIFICATION.md).

- The supplied calls resolve to **25 exact junctions, 51 distinct Illumina read IDs, and 6 acceptor chromosomes**.
- All **23 junctions** at `CM106010.1:31707669 (−)` have full-read split support. Of their 50 reads, **19 align exactly, 27 align within three edits, and 4 fail that threshold**. None of the 51 reads matched contiguously anywhere in the reference assembly, including unplaced scaffolds, even allowing three edits.
- The 50 donor-specific reads have **46 distinct start offsets**, an **8.0%** repeated-start estimate. **20 of 23** donor-frame models encode a C2H2 motif before the first in-frame stop.

Both FASTQ scans reproduced every reported positive count before a gzip CRC error. Coverage beyond the **13,743,526** readable records remains unverified.