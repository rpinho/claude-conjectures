# claude-conjectures

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25462059.svg)](https://doi.org/10.5281/zenodo.25462059)

Independent, raw-data verification hub for Anthropic's [Claude Conjectures](https://conjectures.claude.com) catalog. Each study lives in its own self-contained subfolder with reproducible scripts, raw-data accession numbers, negative controls, and explicit status labels.

## Index

| Conjecture | Organism / Topic | Status | Summary |
| :--- | :--- | :--- | :--- |
| [297](297-limulus-trans-splicing/) | *Limulus polyphemus* (Atlantic horseshoe crab) — inter-chromosomal BTB–zinc-finger trans-splicing | **RNA-level confirmed** (ONT direct RNA + bulk Illumina, 2 crabs) | One `chr10` BTB donor (`CM106010.1:31707669 (-)`) trans-splices via canonical `GT–AG` sites onto **23 distinct acceptors across 6 chromosomes** (`chr3, 4, 8, 16, 21, 23`); **20/23** encode in-frame C2H2 zinc-finger motifs before the first stop; **0/51** full reads match contiguously in the 1.8 GB genome (≤ 3 edits); **0** scrambled controls hit. |

## AI-Assistance Disclosure

AI agents under Ricardo Pinho's direction prepared the alignment scripts, probe generators, adversarial verification passes, and documentation; Ricardo Pinho directed the analysis and reviewed the results, and has not audited every generated line of code by hand. All raw datasets are public NCBI/ENA accessions and every count is independently reproducible from the scripts in each folder.
