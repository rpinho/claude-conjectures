# Claude Conjectures — Independent Raw-Data Verification Leaderboard (100 Audited)

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25508590.svg)](https://doi.org/10.5281/zenodo.25508590)

> **Interactive 270-Study Stack-Rank Explorer:** **[https://rpinho.github.io/claude-conjectures/](https://rpinho.github.io/claude-conjectures/)** — filter all 270 conjectures by raw-data truth (`150/270` audited), Opus 5.6 "Why Care?" impact (`43/247` survivors), wet-lab requirement, cost band, DIY tractability, biological cluster, and Anthropic's live lab status (`4` bench-confirmed · `18` in-lab).

**Are Anthropic's 270 [Claude Conjectures](https://conjectures.claude.com/) real biology or AI hype?**

This open-science hub independently audits Anthropic's Claude Conjectures against **primary public sequencing, genomic, and structural data** using canonical bioinformatics tools (`minimap2`, `bwa`, `samtools`, `BLAST+`, `DIAMOND`, `HMMER`, `MAFFT`, `IQ-TREE`, `BEDTools`, `Pyrodigal`), a **4-agent cross-model pipeline** (`2× Blind GPT-6.2 Sol` → `GPT-6.3 Astra` hostile referee → `Claude Fable 5.2` final judge), and an adversarial **Blue Team (Anthropic Defense Counsel) vs. Red Team court** before publishing any public criticism.

> **Zero wet-lab claims:** Every verdict strictly separates **public-sequence verification** (`SEQUENCE_VERIFIED`) from bench confirmation. Auditing raw sequencing data is not a wet-lab proof — it tells labs and independent researchers which claims hold up in primary data, which need revision, and which can be settled cheaply before anyone spends $500k.

---

## Executive Summary (N = 100 Audited)

![100 Claude Conjectures Audit Summary](claude_conjectures_100_card.png)

### 1. Public Verdict Breakdown (Post Blue Team vs. Red Team Stress-Test)
| Public Verdict | Count | Share | Meaning |
|---|---:|---:|---|
| **`SEQUENCE_VERIFIED`** | **48** | `48%` | Primary public genomic/RNA data directly support the core sequence claim (not yet wet-lab proven). |
| **`OVERSTATED_REVISED`** | **23** | `23%` | Real underlying anomaly, but headline scope, denominator, or mechanism needs revision before bench spend. |
| **`UNCHECKABLE_DATA_MISSING`** | **29** | `29%` | Listed public accessions lack the required raw reads, assemblies, or scan lists to independently verify. |
| **`FALSIFIED`** | **0** | `0%` | **0 of 66 criticisms survived Blue Team defense unsoftened** (see Methodological Finding below). |

### 2. What It Takes to Settle Them (First Decisive Check)
| Verification Tier | Count | Share | What It Means |
|---|---:|---:|---|
| **`DECIDABLE_BY_SEQUENCING`** | **33** | `33%` | First decisive check is computational / sequencing (proving cell/protein function still requires bench work). |
| **`NEEDS_WET_LAB_EASY`** | **31** | `31%` | Straightforward bench assay (serum mass spec, RT-PCR, recombinant enzyme assay). |
| **`NEEDS_WET_LAB_HARD`** | **36** | `36%` | Requires non-model/uncultured organisms, in vivo knockouts, or specialized long-term wet-lab work. |
| **Total requiring wet-lab experiments** | **67** | **`67%`** | Combining standard bench + hard/non-model wet-lab tiers. |

### 3. Key Methodological Finding: Blue Team vs. Red Team Court (66 Criticisms Stress-Tested)
One-sided AI red-teaming systematically over-criticizes. Across **66** criticisms put through our 3-agent court (**Blue Team** Anthropic Defense Counsel `GPT-6.3 Astra` vs. **Red Team** Traceability Re-Verifier `GPT-6.2 Sol` under a **Claude Fable 5.2 Arbiter**), **`0 / 66`** survived unsoftened (`46` `SOFTEN_CRITICISM`, `20` `WITHDRAW_CRITICISM`), upgrading dozens of initially flagged conjectures back to `SEQUENCE_VERIFIED` or honest `UNCHECKABLE_DATA_MISSING`.

`FALSIFIED = 0` is a statement about what **we** could show, not a clean bill of health: 29 of 100 could not be checked at all from the listed public files, and the four falsification calls we first made (#4, #24, #40, #295) were withdrawn by our own re-verifier, which found each one rested on a subsample of the reads rather than on the full public run.

### 4. Where the labels come from
Every row in `leaderboard_100.json` carries a `verdict_source` field naming the file the verdict comes from:
the Blue/Red arbiter's ruling, the conjecture's own `results/verdict.json`, or (for the five published deep dives) the
study folder in this repository. A reconciliation pass rebuilt the table from those files after v2.0.0 was published (that version shows 52 / 19 / 29); it corrected
**4** rows (#1, #30, #33, #252) that had been published as `SEQUENCE_VERIFIED` while every analysis file for them
recorded `PARTIALLY_CONFIRMED`, and replaced **5** stale `PENDING` court labels. #26 is marked `NOT_ARBITRATED`:
its criticism was never queued for the court, because its work lives in this repository rather than in the swarm's
conjecture tree. The log of every change is `results_takeover_1221/review_recheck/reconcile_log.json` in the
working repository.

### 5. What Anthropic and other labs are doing with the same 270
From Anthropic's own public catalog index (`https://conjectures.claude.com/data/index.json`, read 2026-12-22):

| Public state on the catalog | Count of 270 | In our audited 100 |
|---|---:|---:|
| `status: finding` — "Experimentally supported", tested by Anthropic | **4** (#31, #32, #33, #34) | 4 |
| `is_work_active: true` — "Being tested" right now | **18** | 14 |
| Neither | 248 | 82 |

Of the 18 under test, the catalog text names the lab: **9 at Anthropic** (#35, #39, #43, #50, #104, #115, #161, #168, #175),
**3 at Johns Hopkins** (#293, #294, #295), **2 at the Institute of Evolutionary Biology, Spain** (#296, #297),
**1 at Indiana University Bloomington** (#298), **1 at the University of Chicago** (#22), and 2 unattributed (#7, #18).
The four experimentally supported ones are cell-free cleavage and self-splicing assays, not organism-level proof.

---

## Actionable Shortlists

### Top Sequence-Verified Deep Dives (Dedicated Repositories & Zenodo DOIs)
| # | Conjecture | Verdict | What Settles It | Key Receipt |
|---:|---|---|---|---|
| **#38** | [Hummingbird MHC-I / CD8 + *NLRC5* loss](38-hummingbird-mhc1-nlrc5/) | `SEQUENCE_VERIFIED` | Sequencing / Flow cytometry | `>92%` *NLRC5* deleted across 7 clades (`0` vs `696` swift spleen reads). [DOI](https://doi.org/10.5281/zenodo.25465660) |
| **#111** | [Common hippo heavy-chain-only IgG](111-hippo-heavy-chain-igg/) | `SEQUENCE_VERIFIED` | Standard bench (1 zoo serum) | `1,091-bp` *CH1* deletion in `5/5` common vs `0/2` pygmy hippos (`32.8%` `J→CH2` RNA). [DOI](https://doi.org/10.5281/zenodo.25465999) |
| **#25** | [Human *LINC03112* 42-aa micropeptide](25-human-linc03112-peptide/) | `SEQUENCE_VERIFIED` | Standard bench (targeted MS) | `42/42` aa identical across `14/15` jawed vertebrates (~435 Myr). [DOI](https://doi.org/10.5281/zenodo.25466704) |
| **#297** | [Horseshoe crab trans-splicing](297-limulus-trans-splicing/) | `SEQUENCE_VERIFIED` | Sequencing-first | One gene leader pasted onto 23 partner genes across 6 chromosomes. [DOI](https://doi.org/10.5281/zenodo.25462059) |
| **#26** | [Human *RNase L* mRNA religation](26-human-rnasel-religation/) | `OVERSTATED_REVISED` | Standard bench (RT-PCR + *RtcB* KO) | RNA religation holds (`24` WT vs `0` KO; `5.02×` ONT), Ribo-seq pausing fails controls. [DOI](https://doi.org/10.5281/zenodo.25466706) |

### Standing on Shoulders ([COMMUNITY_PRIOR_ART.md](COMMUNITY_PRIOR_ART.md))
Cross-checked against Sergei Pond's [EvoMeter](https://spond.github.io/CV.js/blog/2026-12-18-claude-conjectures-scorecard.html), `jedhubbsBCH/claude-conjectures-audit`, `StephenGoldstein/claude-conjectures`, `Rahul-Gonal/MC38-Check` (PR #1 merged!), `GodSpeed313/cc233-replication`, `alexcritschristoph/claude_conjecture_checking`, and `@bio_chronicler`'s 270-study cost/novelty analysis.

---

## Full 100-Conjecture Multi-Dimensional Leaderboard

Machine-readable JSON: [`leaderboard_100.json`](leaderboard_100.json) *(50-study snapshot archived at [`leaderboard_50.json`](leaderboard_50.json))*

| Rank | # | Conjecture | Public Verdict | Verification Tier | Significance | Blue/Red Court | Plain-English Takeaway |
|---:|---:|---|---|---|---:|---|---|
| 1 | **#1** | Stalked ciliates splice long chains of 1- and 2-letter | `OVERSTATED_REVISED` | `NEEDS_WET_LAB_HARD` | **8/10** | NOT_ARBITRATED (criticism never queued) | Long chains of tiny exons are joined in RNA. Whether ribosomes translate the proposed codons remains unresolved. |
| 2 | **#38** | Hummingbirds lost MHC class I, CD8 T cells and the NLR | `SEQUENCE_VERIFIED` | `DECIDABLE_BY_SEQUENCING` | **8/10** | Verified | Hummingbirds appear to have thrown away a whole arm of the immune system: 0 spleen reads hit the NLRC5 switch gene in hummingbirds agai |
| 3 | **#111** | Common hippos make camel-style heavy-chain-only antibo | `SEQUENCE_VERIFIED` | `NEEDS_WET_LAB_EASY` | **8/10** | Verified | Hippos seem to have reinvented the camel 'nanobody' trick on their own: 5 of 5 common hippos carry the same gene deletion that makes it |
| 4 | **#14** | Unlike other mammals, some jerboas may lack gamma-delt | `SEQUENCE_VERIFIED` | `DECIDABLE_BY_SEQUENCING` | **7/10** | Verified | In a jerboa's spleen we found 817 reads from an ordinary T-cell gene and 0 from the two genes a gamma-delta T cell needs, while a gerbi |
| 5 | **#22** | Most shark smell receptors are an overlooked GPR139-li | `SEQUENCE_VERIFIED` | `NEEDS_WET_LAB_HARD` | **7/10** | Softened | In one cloudy catshark nose RNA-seq library (DRR111831), GPR139-like genes took 74.5% of exact read matches against the four classical  |
| 6 | **#25** | Human 'noncoding' LINC03112 hides a 42-amino-acid pept | `SEQUENCE_VERIFIED` | `NEEDS_WET_LAB_EASY` | **7/10** | Verified | A gene filed as non-coding carries a tiny protein kept letter-perfect for about 435 million years: 14 of 15 other vertebrates have all  |
| 7 | **#30** | Marine protist mitochondria write most prolines with f | `OVERSTATED_REVISED` | `NEEDS_WET_LAB_HARD` | **7/10** | NOT_ARBITRATED (criticism never queued) | Independent alignments support recurrent +1 shifts at conserved prolines. The translated residue, decoding mechanism and whole-proteome |
| 8 | **#49** | Moth and butterfly chromosomes may be partly built by  | `SEQUENCE_VERIFIED` | `DECIDABLE_BY_SEQUENCING` | **7/10** | Verified | One extra chromosome in a small grey moth is a patchwork of about 51,000 tiny pieces copied from all 30 of its other chromosomes, and t |
| 9 | **#66** | A fungal mitochondrial code splits AGU (Ser) from AGC  | `SEQUENCE_VERIFIED` | `NEEDS_WET_LAB_HARD` | **7/10** | Withdrawn | Our re-check of Claude Conjecture #66 supports the comparative pattern Anthropic described: Pfam ranked arginine first at all 10 AGC si |
| 10 | **#89** | Normally synonymous codons UGU and UGC may encode cyst | `SEQUENCE_VERIFIED` | `NEEDS_WET_LAB_EASY` | **7/10** | Verified | In four tiny woodlouse species, one three-letter DNA word shows up 67 times exactly where other animals need the building block tryptop |
| 11 | **#292** | Human ERFAD (FOXRED2) brominates tryptophan | `SEQUENCE_VERIFIED` | `NEEDS_WET_LAB_EASY` | **7/10** | Withdrawn | We reproduced the human genetic link between FOXRED2, its partner TXNDC16 and blood 6-bromotryptophan behind Claude Conjecture #292, an |
| 12 | **#297** | Horseshoe crabs splice one gene start onto partners on | `SEQUENCE_VERIFIED` | `DECIDABLE_BY_SEQUENCING` | **7/10** | Verified | A horseshoe crab gene piece gets pasted onto 23 different partner genes sitting on 6 other chromosomes. |
| 13 | **#5** | Genes of the alga Emiliania huxleyi may carry a modifi | `SEQUENCE_VERIFIED` | `NEEDS_WET_LAB_HARD` | **6/10** | Verified | When a sequencing machine reads this alga's untouched DNA it stumbles about 62 times more often on one strand of its genes than on the  |
| 14 | **#7** | CRISPR-like arrays capture whole foreign genes | `SEQUENCE_VERIFIED` | `DECIDABLE_BY_SEQUENCING` | **6/10** | Softened | We reproduced the flagship example of Claude Conjecture 7 from public data: a 2,180-bp block inside a CRISPR-like array in a deadwood m |
| 15 | **#8** | Lamprey antibody cells lose one chromosome copy from V | `SEQUENCE_VERIFIED` | `NEEDS_WET_LAB_HARD` | **6/10** | Withdrawn | In our reanalysis of part of one sea lamprey RNA library, barcodes carrying VLRB RNA more often showed coordinated allele bias at two g |
| 16 | **#9** | A mouse gut bacterium varies a surface protein by copy | `SEQUENCE_VERIFIED` | `DECIDABLE_BY_SEQUENCING` | **6/10** | Softened | In one public culture library (ERR2868779) we reproduced the read-level observation behind Claude Conjecture #9: 575 read pairs matched |
| 17 | **#11** | Some Bacteroides with a predicted defense cassette may | `SEQUENCE_VERIFIED` | `NEEDS_WET_LAB_EASY` | **6/10** | Verified | In one termite-gut bacterium, the DNA sequencer drops a letter at one specific six-letter word about 3.6% of the time, versus about 0.0 |
| 18 | **#17** | Paddle worms may trans-splice signal-peptide-like exon | `SEQUENCE_VERIFIED` | `NEEDS_WET_LAB_EASY` | **6/10** | Verified | In one paddle worm's RNA, the same short 'export tag' sequence was found stitched onto three different genes that sit on other chromoso |
| 19 | **#33** | Stony corals carry active copies of the bacterial rest | `OVERSTATED_REVISED` | `NEEDS_WET_LAB_EASY` | **6/10** | NOT_ARBITRATED (criticism never queued) | Bacterial Eco29kI independently matched all three coral candidate loci, but cleavage still rests on the original crude preparations. |
| 20 | **#34** | Inteins move between polymerase genes of Polinton tran | `SEQUENCE_VERIFIED` | `DECIDABLE_BY_SEQUENCING` | **6/10** | Softened | In the Phyllidia flava assembly GCA_964266695.1, two predicted intein inserts in Polinton-like polymerase genes differ at 1 of 83 fourf |
| 21 | **#35** | The common ancestor of sponges and cnidarians may have | `SEQUENCE_VERIFIED` | `DECIDABLE_BY_SEQUENCING` | **6/10** | Verified | Sponges and corals both carry all seven genes for making the amino acid histidine, and 34 of 40 gene-interruption spots in the coral co |
| 22 | **#39** | Mucorales molds inherit a giant-virus genome as hundre | `SEQUENCE_VERIFIED` | `NEEDS_WET_LAB_EASY` | **6/10** | Withdrawn | In one Rhizopus pedigree we detected sequence from all 316 candidate small DNAs we tested (of Anthropic's 521) in each of 21 descendant |
| 23 | **#52** | Sharks and their relatives may delete CD3 genes in som | `SEQUENCE_VERIFIED` | `NEEDS_WET_LAB_EASY` | **6/10** | Verified | In one shark's raw DNA we found 4 separate molecules where a 37,531-letter stretch of an immune gene region is cleanly cut out, next to |
| 24 | **#79** | Some deep-sea bristlemouth fishes may inherit just one | `SEQUENCE_VERIFIED` | `DECIDABLE_BY_SEQUENCING` | **6/10** | Verified | In about 61 million DNA fragments from ten bristlemouth fish we found ready-made antibody gene pieces in separate fish and 0 of the loo |
| 25 | **#144** | Human HSP70 mRNAs are trans-spliced onto hundreds of o | `SEQUENCE_VERIFIED` | `NEEDS_WET_LAB_EASY` | **6/10** | Withdrawn | Correction on Conjecture 144: our line that 'hundreds of genes' shrinks to 4 was wrong, because 4 was a strict-filter count in 3.6% of  |
| 26 | **#152** | De novo 3–4-bp duplications in human genomic hotspots  | `SEQUENCE_VERIFIED` | `DECIDABLE_BY_SEQUENCING` | **6/10** | Verified | New tiny DNA stutters in certain crowded spots came from the mother in 47 of the 51 cases where the parent could be told, while almost  |
| 27 | **#220** | ORF cXnorep39 is an extra retroviral gene kept by monk | `SEQUENCE_VERIFIED` | `DECIDABLE_BY_SEQUENCING` | **6/10** | Withdrawn | Our checks agree with Claude Conjecture #220 where we could test it: cXnorep39 has an intact reading frame in 19 of 21 primate assembly |
| 28 | **#252** | Pangolins and jerboas each lost the checkpoint recepto | `OVERSTATED_REVISED` | `DECIDABLE_BY_SEQUENCING` | **6/10** | NOT_ARBITRATED (criticism never queued) | Two Sunda assemblies lack the PDCD1 start exon, and a second Dipus animal supports the receptor disruptions. Functional loss remains un |
| 29 | **#273** | Five hair-cell genes were lost together repeatedly in  | `SEQUENCE_VERIFIED` | `DECIDABLE_BY_SEQUENCING` | **6/10** | Withdrawn | We recovered all 26 projected stop codons at the 7 porcupine and eastern-quoll loci we checked for Claude Conjecture #273 and found not |
| 30 | **#281** | A common human frameshift shortens the muscle protein  | `SEQUENCE_VERIFIED` | `NEEDS_WET_LAB_EASY` | **6/10** | Withdrawn | We reproduced the RNA result behind Claude Conjecture 281 in two public skeletal-muscle libraries (27 fragments with the marker linked  |
| 31 | **#291** | Gut Clostridia lost RF1 and read stop codon UAG as glu | `SEQUENCE_VERIFIED` | `NEEDS_WET_LAB_EASY` | **6/10** | Withdrawn | Our recheck of Claude Conjecture #291 found 198 internal TAG codons in protein alignments across four gut Clostridia assemblies (0 TAA, |
| 32 | **#296** | Retrotransposition scattered conserved genes off their | `SEQUENCE_VERIFIED` | `DECIDABLE_BY_SEQUENCING` | **6/10** | Withdrawn | In a copepod, a comb jelly and a sea squirt, our independent recount confirms the pattern behind Claude Conjecture #296: of gene pairs  |
| 33 | **#298** | Obelisk RNAs carry a stem-loop promoter inside Oblin-1 | `SEQUENCE_VERIFIED` | `NEEDS_WET_LAB_EASY` | **6/10** | Withdrawn | Our independent remap of one SK36 direct-RNA run reproduces the sharp minus-strand 3′ end in Conjecture 298 (650 of 704 tail-supported  |
| 34 | **#2** | Frameshifted chloroplast genes in some Cladophora alga | `SEQUENCE_VERIFIED` | `DECIDABLE_BY_SEQUENCING` | **5/10** | Softened | In partial public reads from three bioreactor samples, all 7 qualifying DNA fragments at a psbC-like junction had two extra A bases and |
| 35 | **#13** | Some bacteria may import the di-iron cofactor of their | `SEQUENCE_VERIFIED` | `NEEDS_WET_LAB_HARD` | **5/10** | Withdrawn | For Claude Conjecture #13 we rechecked one gut isolate, CC00311: in 1,000,000 read ends (19% of the library) we found 1,486 high-confid |
| 36 | **#28** | A landfill virus, and perhaps its clade, may replace m | `SEQUENCE_VERIFIED` | `NEEDS_WET_LAB_HARD` | **5/10** | Softened | In our re-analysis of 21 landfill-virus Nanopore reads, 39% of aligned adenine positions were substitutions or deletions against 15% fo |
| 37 | **#32** | E. coli's mystery enzyme Ebg eats a collagen sugar (Ga | `SEQUENCE_VERIFIED` | `NEEDS_WET_LAB_EASY` | **5/10** | Softened | More than 50 years after Ebg was first reported, Anthropic's Conjecture #32 has one unreplicated experiment showing purified Ebg cleavi |
| 38 | **#36** | Some bdelloid rotifers may make chorismate through a c | `SEQUENCE_VERIFIED` | `NEEDS_WET_LAB_HARD` | **5/10** | Verified | One tiny pond animal carries the instructions for all 7 steps of a recipe that animals normally cannot make, but nobody has yet checked |
| 39 | **#42** | Some large phages may read the quadruplet CGGN as a si | `SEQUENCE_VERIFIED` | `NEEDS_WET_LAB_HARD` | **5/10** | Softened | Our partial check of Claude Conjecture #42 on one river phage found the four-base CGGN motif intact in all 31 eligible read crossings f |
| 40 | **#43** | A natural glycine tRNA may read four-base codons in an | `SEQUENCE_VERIFIED` | `NEEDS_WET_LAB_HARD` | **5/10** | Softened | We replayed part of Claude Conjecture #43: all 133 qualifying mouse gut RNA observations at 46 candidate sites kept the extra C, 123 of |
| 41 | **#55** | Gar cells may switch expression between two CD2-family | `SEQUENCE_VERIFIED` | `NEEDS_WET_LAB_EASY` | **5/10** | Softened | In one spotted gar's blood-and-gill DNA, 4 of the 7 long reads that span our chosen flanks carry the shared exon flipped, on two differ |
| 42 | **#92** | Tandem arrays of one-codon exons may encode a variable | `SEQUENCE_VERIFIED` | `NEEDS_WET_LAB_EASY` | **5/10** | Softened | Public data we rechecked show one-codon exons spliced into RNA next to a HET domain in two fungi (two identical 35-base reads spanning  |
| 43 | **#103** | Some algae, protists, ferns, and conifers may have two | `SEQUENCE_VERIFIED` | `NEEDS_WET_LAB_HARD` | **5/10** | Softened | Our re-analysis supports two extra SMC families (SMC7 and SMC8) in the cedar, fern, green alga and chromerid we sampled, the evidence w |
| 44 | **#105** | A cyanobacterial CRISPR system may acquire spacers fro | `SEQUENCE_VERIFIED` | `NEEDS_WET_LAB_EASY` | **5/10** | Softened | We reproduced the array A stop-triplet bias in Claude Conjecture #105 (0.732 vs 1.009 in control array B); in our eight-reference panel |
| 45 | **#208** | Some bacteria may encode distant homologs of Orai, the | `SEQUENCE_VERIFIED` | `DECIDABLE_BY_SEQUENCING` | **5/10** | Softened | Two predicted proteins from soil and groundwater metagenomes pass the Pfam Orai gathering cutoff (33.1 and 44.7 bits against 25) and no |
| 46 | **#293** | Bacterial eukaryote-like tubulins fold without the cha | `SEQUENCE_VERIFIED` | `NEEDS_WET_LAB_EASY` | **5/10** | Withdrawn | We reproduced the adjacent α- and β-tubulin genes on a bacterial contig for Claude Conjecture #293, and we have no criticism of it: whe |
| 47 | **#294** | Copepod proteins fold into giant hairpins held by disu | `SEQUENCE_VERIFIED` | `NEEDS_WET_LAB_EASY` | **5/10** | Softened | Anthropic's Conjecture #294 says copepod proteins with mirrored cysteines may fold into long hairpins held by disulfide ladders and say |
| 48 | **#304** | RNA edits made by ADAR may be inherited as DNA changes | `SEQUENCE_VERIFIED` | `NEEDS_WET_LAB_HARD` | **5/10** | Softened | In our independent screen the A-to-G excess in Alu arms was small overall (403/4,650 vs 278/4,320 T-to-C) but clear in the ten copies w |
| 49 | **#19** | A freshwater myxobacterium may restore dozens of inter | `SEQUENCE_VERIFIED` | `DECIDABLE_BY_SEQUENCING` | **4/10** | Withdrawn | Correction on Claude Conjecture 19: our claim that no reads cross the two kinase joins we recovered held only for the first 2.4% of one |
| 50 | **#24** | A kinetoplastid builds mitochondrial mRNAs from guide  | `SEQUENCE_VERIFIED` | `DECIDABLE_BY_SEQUENCING` | **4/10** | Withdrawn | We checked part of Anthropic's Conjecture 24 on small samples of the public reads: the guide-like DNA matched the mitochondrial message |
| 51 | **#29** | Viral tRNAs with two anticodon loops read 8 to 16 lett | `SEQUENCE_VERIFIED` | `NEEDS_WET_LAB_HARD` | **4/10** | Softened | We found the 15-letter DNA insert in 6 sequencing fragments from the 3% of three runs we sampled (Anthropic reports 483 reads across se |
| 52 | **#48** | SR1 bacteria with a variant genetic code may carry gen | `SEQUENCE_VERIFIED` | `NEEDS_WET_LAB_HARD` | **4/10** | Withdrawn | We checked Conjecture 48 on the public SR1 genomes and the sequence pattern holds (in gene families that avoid UGA, CGA and CGG sites m |
| 53 | **#26** | Human cells religate RNase L-cut mRNAs; translation of | `OVERSTATED_REVISED` | `NEEDS_WET_LAB_EASY` | **7/10** | NOT_ARBITRATED (criticism never queued) | Cells do seem to glue virus-alarm-cut messages back together: 24 such repaired messages in normal cells, 0 in cells lacking the cutting |
| 54 | **#243** | Natural CRISPR arrays may acquire spacers from DNA mad | `OVERSTATED_REVISED` | `NEEDS_WET_LAB_HARD` | **6/10** | Softened | In one Streptococcus ruminantium library (OM1195), the CRISPR spacer sequence we traced also occurs as ordinary non-array genomic DNA i |
| 55 | **#290** | Public samples of the mouse cancer line MC38 may deriv | `OVERSTATED_REVISED` | `DECIDABLE_BY_SEQUENCING` | **6/10** | Softened | Rechecking Claude Conjecture #290 from raw public RNA-seq, we found four distinct driver-mutation profiles among samples labelled MC38  |
| 56 | **#6** | Short protein repeats may specify the DNA targets of s | `OVERSTATED_REVISED` | `NEEDS_WET_LAB_HARD` | **5/10** | Softened | In Claude Conjecture 6, the native-vs-PCR comparison (2.42 vs 0.91 times the expected uncertain base calls) uses separate samples, as t |
| 57 | **#12** | A gut phage recombinase may shuffle nonidentical repea | `OVERSTATED_REVISED` | `NEEDS_WET_LAB_HARD` | **5/10** | Softened | Anthropic's Conjecture #12 reports that short reads agreed on a single last repeat in 17 of 45 allele-study cases with a mutated neighb |
| 58 | **#31** | Phage nucleases use short RNA guides to cut DNA at 8-b | `OVERSTATED_REVISED` | `NEEDS_WET_LAB_EASY` | **5/10** | Softened | Anthropic's own published gels show four of 24 tested nucleases cutting their predicted DNA target more than both controls on each stra |
| 59 | **#44** | Long zinc-finger arrays in some giant viruses may dire | `OVERSTATED_REVISED` | `NEEDS_WET_LAB_HARD` | **5/10** | Softened | In all six late-infection giant-virus RNA-seq libraries, re-counted here under two independent aligners, reads span the annotated end o |
| 60 | **#57** | An uncultured kinetoplastid may insert guanosine or in | `OVERSTATED_REVISED` | `DECIDABLE_BY_SEQUENCING` | **5/10** | Softened | In our re-count of two public marine RNA runs that Anthropic's Conjecture #57 already cites, 20 of 101 reads spanning one short region  |
| 61 | **#58** | Some archaea may splice Cas12f tracrRNA to crRNA much  | `OVERSTATED_REVISED` | `NEEDS_WET_LAB_HARD` | **5/10** | Softened | Across 74.7 million cDNA read pairs from two groundwater-archaea RNA-seq libraries, a predicted Cas12f RNA junction appears in 10 read  |
| 62 | **#60** | Bdelloid rotifers may precisely excise hundreds of DNA | `OVERSTATED_REVISED` | `NEEDS_WET_LAB_EASY` | **5/10** | Softened | In public Adineta vaga long reads we found 760 candidate indel events (756 positions) with a rare long form and a common short form, 26 |
| 63 | **#69** | The tRNA-splicing enzymes EndA and RtcB may also splic | `OVERSTATED_REVISED` | `NEEDS_WET_LAB_HARD` | **5/10** | Softened | In RNA-seq from Lokiarchaeum ossiferum enrichments, two preselected coding loci show junctions that skip a short stretch (1,323 of 1,49 |
| 64 | **#108** | Some lake phages may encode part of a protein in CRISP | `OVERSTATED_REVISED` | `NEEDS_WET_LAB_HARD` | **5/10** | Softened | A predicted lake-phage gene carries a CRISPR-like repeat array, and one 30-base spacer in it exactly matches DNA in a Lake Mendota bact |
| 65 | **#140** | Rare reverse transcriptase–Cas1 fusions lacking neighb | `OVERSTATED_REVISED` | `DECIDABLE_BY_SEQUENCING` | **5/10** | Softened | In one metagenome assembly, two identical 36-base repeats 947 bases from the RT-Cas1 fusion flank 492 bases whose first 488 exactly mat |
| 66 | **#183** | CRISPR-associated transposons in Azospirillum, Endozoi | `OVERSTATED_REVISED` | `NEEDS_WET_LAB_HARD` | **5/10** | Softened | The jumping-gene DNA really is in these microbes' genomes, but for the marine family the paper counts matching ends separately (19 of 3 |
| 67 | **#218** | Some Bacillota prophages may direct host type III CRIS | `OVERSTATED_REVISED` | `NEEDS_WET_LAB_HARD` | **5/10** | Softened | In the one Pilibacter termitis isolate we could check, the candidate prophage CRISPR array's ~13 spacers all best-match that prophage's |
| 68 | **#300** | The retrotransposon LINE-1 may copy mature egg piRNAs  | `OVERSTATED_REVISED` | `NEEDS_WET_LAB_HARD` | **5/10** | Softened | In our own reconstruction of the guinea pig analysis (62 candidate inserts, not Anthropic's 639, whose coordinates are not released), o |
| 69 | **#98** | Some phages and mobile elements may use host CRISPR gu | `OVERSTATED_REVISED` | `NEEDS_WET_LAB_EASY` | **4/10** | Softened | In Anthropic's Conjecture 98, the native-versus-amplified comparison (Figure 4a) has one sample labeled amplified, from August 2021 (0  |
| 70 | **#272** | Some array-less mycobacterial CRISPR systems may encod | `OVERSTATED_REVISED` | `NEEDS_WET_LAB_HARD` | **4/10** | Softened | Across three independent butane-grown JOB5 RNA-seq libraries, mean fragment-span depth at the predicted ~92-nt guide interval was 2.35– |
| 71 | **#287** | Unusually long CRISPR repeats in some bacteria may hav | `OVERSTATED_REVISED` | `DECIDABLE_BY_SEQUENCING` | **4/10** | Softened | By Anthropic's own Figure 2, only one of the long-repeat CRISPR lineages it flagged (lineage A) cleared the stricter tracrRNA-homology  |
| 72 | **#15** | Some genes in the marine alga Storeatula may evolve by | `UNCHECKABLE_DATA_MISSING` | `DECIDABLE_BY_SEQUENCING` | **5/10** | Softened | In Storeatula K-1488, RNA reads confirm chains of 3-letter exons (5 arrays by full-read placement, 5 more as candidates), and two array |
| 73 | **#18** | A sesame L1 retrotransposon may copy many host mRNAs i | `UNCHECKABLE_DATA_MISSING` | `DECIDABLE_BY_SEQUENCING` | **5/10** | Withdrawn | In the first 0.4 to 4.5% of four public sesame long-read datasets we found one clear processed host-gene copy at the proposed 18S rDNA  |
| 74 | **#23** | Some repeat proteins of Wolbachia and insects may reco | `UNCHECKABLE_DATA_MISSING` | `NEEDS_WET_LAB_EASY` | **5/10** | Uncheckable | Fable 5.2 did not emit verdict.json |
| 75 | **#45** | Two proteins of some aquatic phages may pair residue b | `UNCHECKABLE_DATA_MISSING` | `NEEDS_WET_LAB_EASY` | **5/10** | Uncheckable | Fable 5.2 did not emit verdict.json |
| 76 | **#46** | Trans-splicing may provide hundreds of unrelated prote | `UNCHECKABLE_DATA_MISSING` | `DECIDABLE_BY_SEQUENCING` | **5/10** | Softened | For Claude Conjecture #46 we found the shared 16-base leader in front of many different cDNA sequences in public acantharian and seawat |
| 77 | **#56** | Some bacterial proteins may recognize phage genes usin | `UNCHECKABLE_DATA_MISSING` | `NEEDS_WET_LAB_HARD` | **5/10** | Softened | Anthropic's Conjecture 56 reports that bacterial repeats predicted 52% of hidden first and second codon bases against 27% from base fre |
| 78 | **#59** | Phage nuclease-like proteins may use tandem DUF7487 re | `UNCHECKABLE_DATA_MISSING` | `NEEDS_WET_LAB_HARD` | **5/10** | Softened | Anthropic's Conjecture 59 reports a repeat-to-codon match in 4,060 of 22,173 held-out protein clusters versus 214 with shuffled repeat  |
| 79 | **#77** | Polintons, DNA viruses of a tunicate, may store antise | `UNCHECKABLE_DATA_MISSING` | `DECIDABLE_BY_SEQUENCING` | **5/10** | Softened | For Claude Conjecture #77 we reproduced the repeat arrays and a backwards-match bias toward coding DNA in two public Oikopleura dioica  |
| 80 | **#87** | An RNA-editing enzyme wrote heritable mitochondrial DN | `UNCHECKABLE_DATA_MISSING` | `DECIDABLE_BY_SEQUENCING` | **5/10** | Softened | In a strict realignment covering 1.75% of the genome we found 8 C-to-T differences at 51 matched near-motif sites against 3.46 expected |
| 81 | **#131** | Some mucosal bacteria may acquire CRISPR spacers even  | `UNCHECKABLE_DATA_MISSING` | `NEEDS_WET_LAB_EASY` | **5/10** | Uncheckable | Fable 5.2 did not emit verdict.json |
| 82 | **#238** | Some CRISPR-Cas13a systems may use an inherited guide  | `UNCHECKABLE_DATA_MISSING` | `NEEDS_WET_LAB_EASY` | **5/10** | Uncheckable | Fable 5.2 did not emit verdict.json |
| 83 | **#283** | Nature fused Fanzor nucleases to DNA/RNA-modifying enz | `UNCHECKABLE_DATA_MISSING` | `NEEDS_WET_LAB_EASY` | **5/10** | Softened | For Claude Conjecture #283, short RNA reads support local continuity across the one candidate fusion we tested in depth (P003218; at le |
| 84 | **#4** | Soil bacteria read GAA as a 23rd amino acid | `UNCHECKABLE_DATA_MISSING` | `NEEDS_WET_LAB_HARD` | **4/10** | Withdrawn | We could not test Anthropic's Conjecture #4 (GAA read as a 23rd amino acid): in our own limited farm-soil GroEL search, adding one Gaie |
| 85 | **#20** | Ribosomes in amphipod testes may insert glutamine at s | `UNCHECKABLE_DATA_MISSING` | `NEEDS_WET_LAB_EASY` | **4/10** | Uncheckable | We could not check the claim because the list of 41 sites was never published, and the only 2 protein fragments our own search found th |
| 86 | **#21** | Treble-clef zinc fingers of some bacterial genomic isl | `UNCHECKABLE_DATA_MISSING` | `NEEDS_WET_LAB_HARD` | **4/10** | Withdrawn | Anthropic reports that its model ranked the known insertion site in the top 1,000 of 5 million decoys for 73 of 176 zinc-finger arrays, |
| 87 | **#40** | RNA editing turns stop-riddled algal transcripts into  | `UNCHECKABLE_DATA_MISSING` | `DECIDABLE_BY_SEQUENCING` | **4/10** | Softened | In our own targeted panel for Conjecture 40, 46 of 63 stop/sense codon comparisons had both RNA forms supported by primary alignments w |
| 88 | **#51** | Some phage GIY-YIG nucleases may recognize DNA through | `UNCHECKABLE_DATA_MISSING` | `NEEDS_WET_LAB_HARD` | **4/10** | Softened | Anthropic's Conjecture #51 itself reports that held-out phage repeat arrays predicted 39% of DNA bases versus 29% for repeat-shuffled a |
| 89 | **#54** | Naidid worms may precisely excise DNA between direct r | `UNCHECKABLE_DATA_MISSING` | `NEEDS_WET_LAB_HARD` | **4/10** | Uncheckable | Nobody has looked at DNA from the worms' nerve cells yet, and at the one spot we could test, all 3 shortened DNA reads came from one in |
| 90 | **#63** | Bacterial tRNAs with D loops exceeding 100 nucleotides | `UNCHECKABLE_DATA_MISSING` | `DECIDABLE_BY_SEQUENCING` | **4/10** | Uncheckable | We confirmed the one example gene the claim showed us, but it appears in 6 genomes as the same copied chunk of DNA, and 16 of the 17 ge |
| 91 | **#161** | X11, a mud microbe branching between Asgard archaea an | `UNCHECKABLE_DATA_MISSING` | `DECIDABLE_BY_SEQUENCING` | **4/10** | Uncheckable | Nobody outside can test this one yet: the release has 4 image files and no X11 sequences. |
| 92 | **#189** | CRISPR-like arrays inside phage TnpB/Cas12f-like genes | `UNCHECKABLE_DATA_MISSING` | `NEEDS_WET_LAB_HARD` | **4/10** | Softened | We could not re-check Anthropic's family-wide count for Conjecture 189 (67 of 72 inserts open in the gene's frame) because the v3 data  |
| 93 | **#223** | A deaminase of oomycetes and diatoms may contain a rel | `UNCHECKABLE_DATA_MISSING` | `DECIDABLE_BY_SEQUENCING` | **4/10** | Softened | The domain upstream of the deaminase does resemble known CARF structures in our replay (19 of 19 boundary settings with six CARF refere |
| 94 | **#295** | Proteins from SRP-less bacteria still need SRP in othe | `UNCHECKABLE_DATA_MISSING` | `NEEDS_WET_LAB_EASY` | **4/10** | Withdrawn | For Claude Conjecture #295 we could not test the claim itself, because we found no measurement of these proteins inserting in another h |
| 95 | **#10** | Some soil protists may recode their mitochondrial RNA  | `UNCHECKABLE_DATA_MISSING` | `DECIDABLE_BY_SEQUENCING` | **3/10** | Uncheckable | The claim says 386 of 387 RNA-versus-DNA differences are the same letter swap, but our check read only about 1.5% of the DNA and found  |
| 96 | **#27** | A wastewater phage replaces both A and T with modified | `UNCHECKABLE_DATA_MISSING` | `NEEDS_WET_LAB_HARD` | **3/10** | Uncheckable | We could not test this at all: the phage's 225,747-letter genome was never released. |
| 97 | **#37** | Wolbachia TALE-like proteins cause heritable mutations | `UNCHECKABLE_DATA_MISSING` | `NEEDS_WET_LAB_EASY` | **3/10** | Uncheckable | Nothing could be checked: 0 of the 10 listed datasets contain the insect reads needed. |
| 98 | **#50** | Sea cucumbers may expand their genome’s coding capacit | `UNCHECKABLE_DATA_MISSING` | `DECIDABLE_BY_SEQUENCING` | **3/10** | Uncheckable | Nobody could check this claim yet: the list of jumping-gene events was never published, and our own search of one animal's DNA saw only |
| 99 | **#53** | In some brown algae, an EsV-1-7 repeat protein may dir | `UNCHECKABLE_DATA_MISSING` | `NEEDS_WET_LAB_HARD` | **3/10** | Uncheckable | The gene is really there in both reference genomes, but our re-check of four extra offspring found the key DNA word at 6 candidate cros |
| 100 | **#233** | Magnetic fields from neuronal currents may directly sh | `UNCHECKABLE_DATA_MISSING` | `NEEDS_WET_LAB_HARD` | **3/10** | Uncheckable | We could not check this claim: our small test on 5 sleepers and 24 minutes of sleep found no brain-wave signal in the scanner data, but |
