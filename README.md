# Claude Conjectures — Independent Raw-Data Verification Leaderboard (50 Audited)

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25496958.svg)](https://doi.org/10.5281/zenodo.25496958)

**Are Anthropic's 270 [Claude Conjectures](https://conjectures.claude.com/) real biology or AI hype?**

This open-science hub independently audits Anthropic's Claude Conjectures against **primary public sequencing, genomic, and structural data** using canonical bioinformatics tools (`minimap2`, `bwa`, `samtools`, `BLAST+`, `DIAMOND`, `HMMER`, `MAFFT`, `IQ-TREE`, `BEDTools`, `Pyrodigal`), a **4-agent cross-model pipeline** (`2× Blind GPT-6.2 Sol` → `GPT-6.3 Astra` hostile referee → `Claude Fable 5.2` final judge), and an adversarial **Blue Team (Anthropic Defense Counsel) vs. Red Team court** before publishing any public criticism.

> **Zero wet-lab claims:** Every verdict strictly separates **public-sequence verification** (`SEQUENCE_VERIFIED`) from bench confirmation. Auditing raw sequencing data is not a wet-lab proof — it tells labs and independent researchers which claims hold up in primary data, which need revision, and which can be settled cheaply before anyone spends $500k.

---

## Executive Summary (N = 50 Audited · Next Milestone: 100)

![50 Claude Conjectures Audit Summary](claude_conjectures_50_card.png)

### 1. Public Verdict Breakdown (Post Blue Team vs. Red Team Stress-Test)
| Public Verdict | Count | Share | Meaning |
|---|---:|---:|---|
| **`SEQUENCE_VERIFIED`** | **17** | `34%` | Primary public genomic/RNA data directly support the core sequence claim (not yet wet-lab proven). |
| **`OVERSTATED_REVISED`** | **25** | `50%` | Real underlying anomaly, but headline scope, denominator, or mechanism needs revision before bench spend. |
| **`UNCHECKABLE_DATA_MISSING`** | **8** | `16%` | Listed public accessions lack the required raw reads, assemblies, or scan lists to independently verify. |
| **`FALSIFIED`** | **0** | `0%` | **0 of 4 initial falsification calls survived Blue Team defense** (see Methodological Finding below). |

### 2. What It Takes to Settle Them (Answering the $501k Median Wet-Lab Cost)
| Verification Tier | Count | Share | What It Means |
|---|---:|---:|---|
| **`DECIDABLE_BY_SEQUENCING`** | **18** | `36%` | Settleable purely from public/targeted sequencing or genomes (no wet-lab biochemistry needed). |
| **`NEEDS_WET_LAB_EASY`** | **21** | `42%` | Straightforward bench assay (`<$50k, <6 mo`: serum mass spec, RT-PCR, recombinant enzyme assay). |
| **`NEEDS_WET_LAB_HARD`** | **11** | `22%` | Requires non-model/uncultured organisms, in vivo knockouts, or specialized long-term wet-lab work (`>$150k`). |

### 3. Key Methodological Finding: Blue Team vs. Red Team Court
One-sided AI red-teaming systematically over-criticizes: our initial hostile referee flagged 4 conjectures (`#4`, `#24`, `#40`, `#295`) as `MYTH_BUSTED / FRAGILE` and 6 headline entries (`#22`, `#32`, `#144`, `#283`, `#290`, `#296`) as `OVERSTATED`. When we put an adversarial **Blue Team (Anthropic Defense Counsel)** against a **Red Team Traceability Re-Verifier** under a **Claude Fable 5.2 Arbiter**, **all 4 initial falsification calls were withdrawn or softened** (moving `#24` to `SEQUENCE_VERIFIED` and `#4/#40/#295` to honest `UNCHECKABLE_DATA_MISSING`), and **4 additional conjectures (`#22`, `#32`, `#144`, `#296`) were upgraded to `SEQUENCE_VERIFIED`** with tighter caveats.

---

## Actionable Shortlists

### For Academic Lab PIs (Highest Non-Anecdote Biological Significance)
| # | Conjecture | Verdict | What Settles It | Why It Matters |
|---:|---|---|---|---|
| **#38** | [Hummingbird MHC-I / CD8 + *NLRC5* loss](38-hummingbird-mhc1-nlrc5/) | `SEQUENCE_VERIFIED` | Sequencing (gene loss) / Flow cytometry (cells) | Land vertebrate missing MHC-I/CD8 + `>92%` *NLRC5* deleted across all 7 clades (`0` vs `696` swift spleen reads). [DOI](https://doi.org/10.5281/zenodo.25465660) |
| **#111** | [Common hippo heavy-chain-only IgG](111-hippo-heavy-chain-igg/) | `SEQUENCE_VERIFIED` | Cheap bench test (1 zoo serum sample) | Convergent camel-style nanobodies: `1,091-bp` *CH1* deletion in `5/5` common vs `0/2` pygmy hippos (`32.8%` `J→CH2` RNA). [DOI](https://doi.org/10.5281/zenodo.25465999) |
| **#1** | Stalked ciliate 1–2 nt exon arrays | `SEQUENCE_VERIFIED` | Hard wet lab (uncultured ciliate) | Single *Epistylis* RNA read spans **48 introns** on one exact genomic path. |
| **#14** | Jerboas lacking γδ T cells | `SEQUENCE_VERIFIED` | Decidable by sequencing | Jerboa spleen has `817` αβ T-cell reads vs **`0`** γδ receptor reads. |
| **#89** | Woodlouse mitochondrial UGU/UGC split | `SEQUENCE_VERIFIED` | Cheap bench test (targeted proteomics) | In 4 woodlouse species, `UGC` appears `67` times at conserved tryptophan sites. |
| **#25** | [Human *LINC03112* 42-aa micropeptide](25-human-linc03112-peptide/) | `SEQUENCE_VERIFIED` | Cheap bench test (targeted MS / knock-in) | `42/42` aa 100% identical across `14/15` jawed vertebrates (~435 Myr) despite 29/42 synonymous codon changes. [DOI](https://doi.org/10.5281/zenodo.25466704) |
| **#22** | Shark GPR139-like olfactory receptors | `SEQUENCE_VERIFIED` | Hard wet lab (shark olfactory neurons) | `74.5%` of exact reads vs classical ORs in cloudy catshark (`65–84%` in zebra/Greenland under full denominator; drops to `26.3%` in catshark when `MS4A` is added). |
| **#26** | [Human *RNase L* mRNA religation](26-human-rnasel-religation/) | `OVERSTATED_REVISED` | Cheap bench test (RT-PCR + *RtcB* KO) | RNA religation holds (`24` WT vs `0` KO; `5.02×` ONT direct-RNA), while Ribo-seq pausing fails non-`UU/UA` controls. [DOI](https://doi.org/10.5281/zenodo.25466706) |

### For Independent Open-Science-with-AI Researchers (Zero Wet Lab Needed)
- **Decidable purely from public sequencing (`18 / 50`):** `#38` (hummingbird MHC-I/*NLRC5*), `#14` (jerboa γδ T-cell loss), `#35` (sponge/coral 7-gene histidine pathway), `#79` (deep-sea bristlemouth single preassembled antibody gene across `61M` fragments), `#252` (pangolin/jerboa *PDCD1* deletion), `#296` (retrotransposition scattering ancestral linkage groups), `#297` ([horseshoe crab trans-splicing](297-limulus-trans-splicing/), [DOI](https://doi.org/10.5281/zenodo.25462059)), `#290` (MC38 cell-line heterogeneity).
- **Standing on shoulders ([COMMUNITY_PRIOR_ART.md](COMMUNITY_PRIOR_ART.md)):** Cross-checked against Sergei Pond's [EvoMeter (45 studies)](https://spond.github.io/CV.js/blog/2026-12-18-claude-conjectures-scorecard.html), `jedhubbsBCH/claude-conjectures-audit` (46 studies), `StephenGoldstein/claude-conjectures`, `Rahul-Gonal/MC38-Check`, `GodSpeed313/cc233-replication`, `alexcritschristoph/claude_conjecture_checking`, and `@bio_chronicler`'s 270-study cost analysis.

---

## Full 50-Conjecture Multi-Dimensional Leaderboard

Machine-readable JSON: [`leaderboard_50.json`](leaderboard_50.json)

| Rank | # | Conjecture | Public Verdict | Verification Tier | Significance | Blue/Red Court | Plain-English Takeaway |
|---:|---:|---|---|---|---:|---|---|
| 1 | **#1** | Stalked ciliates splice long chains of 1- and 2-lett | `SEQUENCE_VERIFIED` | `NEEDS_WET_LAB_HARD` | **8/10** | Verified | These pond ciliates really do stitch genes together from scraps one or two letters long: a single RNA read spans 48 of the joins. |
| 2 | **#38** | Hummingbirds lost MHC class I, CD8 T cells and the N | `SEQUENCE_VERIFIED` | `DECIDABLE_BY_SEQUENCING` | **8/10** | Verified | Hummingbirds appear to have thrown away a whole arm of the immune system: 0 spleen reads hit the NLRC5 switch gene in hummingbirds agai |
| 3 | **#111** | Common hippos make camel-style heavy-chain-only anti | `SEQUENCE_VERIFIED` | `NEEDS_WET_LAB_EASY` | **8/10** | Verified | Hippos seem to have reinvented the camel 'nanobody' trick on their own: 5 of 5 common hippos carry the same gene deletion that makes it |
| 4 | **#14** | Unlike other mammals, some jerboas may lack gamma-de | `SEQUENCE_VERIFIED` | `DECIDABLE_BY_SEQUENCING` | **7/10** | Verified | In a jerboa's spleen we found 817 reads from an ordinary T-cell gene and 0 from the two genes a gamma-delta T cell needs, while a gerbi |
| 5 | **#22** | Most shark smell receptors are an overlooked GPR139- | `SEQUENCE_VERIFIED` | `NEEDS_WET_LAB_HARD` | **7/10** | Softened | In one cloudy catshark nose RNA-seq library (DRR111831), GPR139-like genes took 74.5% of exact read matches against the four classical  |
| 6 | **#25** | Human 'noncoding' LINC03112 hides a 42-amino-acid pe | `SEQUENCE_VERIFIED` | `NEEDS_WET_LAB_EASY` | **7/10** | Verified | A gene filed as non-coding carries a tiny protein kept letter-perfect for about 435 million years: 14 of 15 other vertebrates have all  |
| 7 | **#30** | Marine protist mitochondria write most prolines with | `SEQUENCE_VERIFIED` | `NEEDS_WET_LAB_HARD` | **7/10** | Verified | In two sea microbes the genetic text skips a letter at prolines again and again: 72 of 74 such spots line up with proline in relatives. |
| 8 | **#89** | Normally synonymous codons UGU and UGC may encode cy | `SEQUENCE_VERIFIED` | `NEEDS_WET_LAB_EASY` | **7/10** | Verified | In four tiny woodlouse species, one three-letter DNA word shows up 67 times exactly where other animals need the building block tryptop |
| 9 | **#297** | Horseshoe crabs splice one gene start onto partners  | `SEQUENCE_VERIFIED` | `DECIDABLE_BY_SEQUENCING` | **7/10** | Verified | A horseshoe crab gene piece gets pasted onto 23 different partner genes sitting on 6 other chromosomes. |
| 10 | **#26** | Human cells stitch RNase L-cut mRNAs back together ( | `OVERSTATED_REVISED` | `NEEDS_WET_LAB_EASY` | **7/10** | Queued | Cells do seem to glue virus-alarm-cut messages back together: 24 such repaired messages in normal cells, 0 in cells lacking the cutting |
| 11 | **#66** | A fungal mitochondrial code splits AGU (Ser) from AG | `OVERSTATED_REVISED` | `NEEDS_WET_LAB_HARD` | **7/10** | Queued | One half of a never-seen genetic-code split holds up and the other does not: all 10 AGC spots match arginine, only 5 of 9 AGU spots mat |
| 12 | **#292** | Human ERFAD (FOXRED2) brominates tryptophan | `OVERSTATED_REVISED` | `NEEDS_WET_LAB_EASY` | **7/10** | Queued | People's genes point at a human enzyme that may attach bromine to an amino acid; the link holds across 13 matched genetic signals, but  |
| 13 | **#33** | Stony corals carry active copies of the bacterial re | `SEQUENCE_VERIFIED` | `NEEDS_WET_LAB_EASY` | **6/10** | Verified | Corals carry genes that look like a bacterial DNA-cutting enzyme at all 3 loci checked; whether they cut still rests on the original ro |
| 14 | **#35** | The common ancestor of sponges and cnidarians may ha | `SEQUENCE_VERIFIED` | `DECIDABLE_BY_SEQUENCING` | **6/10** | Verified | Sponges and corals both carry all seven genes for making the amino acid histidine, and 34 of 40 gene-interruption spots in the coral co |
| 15 | **#79** | Some deep-sea bristlemouth fishes may inherit just o | `SEQUENCE_VERIFIED` | `DECIDABLE_BY_SEQUENCING` | **6/10** | Verified | In about 61 million DNA fragments from ten bristlemouth fish we found ready-made antibody gene pieces in separate fish and 0 of the loo |
| 16 | **#144** | Human HSP70 mRNAs are trans-spliced onto hundreds of | `SEQUENCE_VERIFIED` | `NEEDS_WET_LAB_EASY` | **6/10** | Withdrawn | Correction on Conjecture 144: our line that 'hundreds of genes' shrinks to 4 was wrong, because 4 was a strict-filter count in 3.6% of  |
| 17 | **#252** | Pangolins and jerboas each lost the checkpoint recep | `SEQUENCE_VERIFIED` | `DECIDABLE_BY_SEQUENCING` | **6/10** | Verified | Sunda pangolins are missing the front of the gene cancer drugs target: a 5,163-letter chunk is gone in two separate genome assemblies. |
| 18 | **#296** | Retrotransposition scattered conserved genes off the | `SEQUENCE_VERIFIED` | `DECIDABLE_BY_SEQUENCING` | **6/10** | Withdrawn | In a copepod, a comb jelly and a sea squirt, our independent recount confirms the pattern behind Claude Conjecture #296: of gene pairs  |
| 19 | **#7** | CRISPR-like arrays capture whole foreign genes | `OVERSTATED_REVISED` | `DECIDABLE_BY_SEQUENCING` | **6/10** | Queued | One microbe really has a 2,180-letter block with two whole genes inside a CRISPR-like array; one example is all that was checked. |
| 20 | **#8** | Lamprey antibody cells lose one chromosome copy from | `OVERSTATED_REVISED` | `NEEDS_WET_LAB_HARD` | **6/10** | Queued | Lamprey immune cells favor one parent's gene copies across 7.81 million letters, but no one has checked the DNA itself. |
| 21 | **#9** | A mouse gut bacterium varies a surface protein by co | `OVERSTATED_REVISED` | `DECIDABLE_BY_SEQUENCING` | **6/10** | Queued | The gene slot does change a lot, but none of the 575 read pairs is long enough to show a full faithful copy. |
| 22 | **#34** | Inteins move between polymerase genes of Polinton tr | `OVERSTATED_REVISED` | `DECIDABLE_BY_SEQUENCING` | **6/10** | Queued | Two copies of the element are near-identical inside (1 difference in 83 sites) and different outside, which fits movement but does not  |
| 23 | **#39** | Mucorales molds inherit a giant-virus genome as hund | `OVERSTATED_REVISED` | `NEEDS_WET_LAB_EASY` | **6/10** | Queued | Hundreds of odd DNA pieces do pass down the mold family line (295 of 316 persist), but whether they float free is unknown. |
| 24 | **#220** | ORF cXnorep39 is an extra retroviral gene kept by mo | `OVERSTATED_REVISED` | `DECIDABLE_BY_SEQUENCING` | **6/10** | Queued | The little gene is kept intact across primates, but about half the human messages (53.4%) splice it out, and its viral origin is a gues |
| 25 | **#273** | Five hair-cell genes were lost together repeatedly i | `OVERSTATED_REVISED` | `DECIDABLE_BY_SEQUENCING` | **6/10** | Queued | The gene-killing mutations are there (26 of 26 found), but several species inherited them from one ancestor, so 'repeatedly' is unprove |
| 26 | **#281** | A common human frameshift shortens the muscle protei | `OVERSTATED_REVISED` | `NEEDS_WET_LAB_EASY` | **6/10** | Queued | A common DNA variant comes with less of the long muscle message (27 reads against 89), but nobody has measured the protein. |
| 27 | **#290** | Public samples of the mouse cancer line MC38 may der | `OVERSTATED_REVISED` | `DECIDABLE_BY_SEQUENCING` | **6/10** | Softened | Rechecking Claude Conjecture #290 from raw public RNA-seq, we found four distinct driver-mutation profiles among samples labelled MC38  |
| 28 | **#291** | Gut Clostridia lost RF1 and read stop codon UAG as g | `OVERSTATED_REVISED` | `NEEDS_WET_LAB_EASY` | **6/10** | Queued | Four gut bacteria carry stop signs inside working genes (198 of them), and glutamate is the best guess for what gets inserted, though h |
| 29 | **#298** | Obelisk RNAs carry a stem-loop promoter inside Oblin | `OVERSTATED_REVISED` | `NEEDS_WET_LAB_EASY` | **6/10** | Queued | The RNA does end at one sharp spot (650 of 704 reads), but that could be a cut, not a start signal. |
| 30 | **#32** | E. coli's mystery enzyme Ebg eats a collagen sugar ( | `SEQUENCE_VERIFIED` | `NEEDS_WET_LAB_EASY` | **5/10** | Softened | More than 50 years after Ebg was first reported, Anthropic's Conjecture #32 has one unreplicated experiment showing purified Ebg cleavi |
| 31 | **#31** | Phage nucleases use short RNA guides to cut DNA at 8 | `OVERSTATED_REVISED` | `NEEDS_WET_LAB_EASY` | **5/10** | Queued | The lab gels do show cutting in all 8 comparisons, but our check only re-measured the same pictures. |
| 32 | **#77** | Polintons, DNA viruses of a tunicate, may store anti | `OVERSTATED_REVISED` | `DECIDABLE_BY_SEQUENCING` | **5/10** | Queued | The repeating DNA patterns are real, but in the best genome the long ones that are supposed to sit inside the viruses matched a gene ba |
| 33 | **#87** | An RNA-editing enzyme wrote heritable mitochondrial  | `OVERSTATED_REVISED` | `DECIDABLE_BY_SEQUENCING` | **5/10** | Queued | There are a few more DNA changes near the enzyme's favorite motif than chance predicts (8 against about 3.5), and the read-level check  |
| 34 | **#92** | Tandem arrays of one-codon exons may encode a variab | `OVERSTATED_REVISED` | `NEEDS_WET_LAB_EASY` | **5/10** | Queued | Two raw RNA reads show a bread-mould gene stitching in six tiny pieces, four of them only three letters long, but nobody has yet shown  |
| 35 | **#103** | Some algae, protists, ferns, and conifers may have t | `OVERSTATED_REVISED` | `NEEDS_WET_LAB_HARD` | **5/10** | Queued | The two extra chromosome-folding gene families are real in the plants and algae we checked, but nobody has shown they work together, an |
| 36 | **#105** | A cyanobacterial CRISPR system may acquire spacers f | `OVERSTATED_REVISED` | `NEEDS_WET_LAB_EASY` | **5/10** | Queued | The stop-triplet bias reproduces (0.732 vs 1.009 in control arrays), but 4 of 5 positive spacer hits sit in a single assembly and vanis |
| 37 | **#283** | Nature fused Fanzor nucleases to DNA/RNA-modifying e | `UNCHECKABLE_DATA_MISSING` | `NEEDS_WET_LAB_EASY` | **5/10** | Softened | For Claude Conjecture #283, short RNA reads support local continuity across the one candidate fusion we tested in depth (P003218; at le |
| 38 | **#293** | Bacterial eukaryote-like tubulins fold without the c | `OVERSTATED_REVISED` | `NEEDS_WET_LAB_EASY` | **5/10** | Queued | The bacterial tubulin genes are real, but the hint that they skip the usual folding helper disappears with a fairer comparison (p goes  |
| 39 | **#294** | Copepod proteins fold into giant hairpins held by di | `OVERSTATED_REVISED` | `NEEDS_WET_LAB_EASY` | **5/10** | Queued | The giant hairpin is a computer prediction, and the same rule got 6 of 7 bonds wrong on a protein with a known structure. |
| 40 | **#300** | The retrotransposon LINE-1 may copy mature egg piRNA | `OVERSTATED_REVISED` | `NEEDS_WET_LAB_HARD` | **5/10** | Queued | Guinea pig DNA does hold small pasted-in snippets that look like egg RNAs, but the one snippet behind three quarters of the supporting  |
| 41 | **#24** | A kinetoplastid builds mitochondrial mRNAs from guid | `SEQUENCE_VERIFIED` | `DECIDABLE_BY_SEQUENCING` | **4/10** | Withdrawn | We checked part of Anthropic's Conjecture 24 on small samples of the public reads: the guide-like DNA matched the mitochondrial message |
| 42 | **#4** | Soil bacteria read GAA as a 23rd amino acid | `UNCHECKABLE_DATA_MISSING` | `NEEDS_WET_LAB_HARD` | **4/10** | Withdrawn | We could not test Anthropic's Conjecture #4 (GAA read as a 23rd amino acid): in our own limited farm-soil GroEL search, adding one Gaie |
| 43 | **#29** | Viral tRNAs with two anticodon loops read 8 to 16 le | `OVERSTATED_REVISED` | `NEEDS_WET_LAB_HARD` | **4/10** | Queued | A 15-letter insert in the DNA is real (6 reads), but nothing shows it is read as one amino acid. |
| 44 | **#40** | RNA editing turns stop-riddled algal transcripts int | `UNCHECKABLE_DATA_MISSING` | `DECIDABLE_BY_SEQUENCING` | **4/10** | Softened | In our own targeted panel for Conjecture 40, 46 of 63 stop/sense codon comparisons had both RNA forms supported by primary alignments w |
| 45 | **#98** | Some phages and mobile elements may use host CRISPR  | `OVERSTATED_REVISED` | `NEEDS_WET_LAB_EASY` | **4/10** | Queued | The key comparison behind this idea rests on just 1 sample out of 5, collected in a different month from all the others, so it cannot y |
| 46 | **#161** | X11, a mud microbe branching between Asgard archaea  | `UNCHECKABLE_DATA_MISSING` | `DECIDABLE_BY_SEQUENCING` | **4/10** | Queued | Nobody outside can test this one yet: the release has 4 image files and no X11 sequences. |
| 47 | **#295** | Proteins from SRP-less bacteria still need SRP in ot | `UNCHECKABLE_DATA_MISSING` | `NEEDS_WET_LAB_EASY` | **4/10** | Withdrawn | For Claude Conjecture #295 we could not test the claim itself, because we found no measurement of these proteins inserting in another h |
| 48 | **#27** | A wastewater phage replaces both A and T with modifi | `UNCHECKABLE_DATA_MISSING` | `NEEDS_WET_LAB_HARD` | **3/10** | Queued | We could not test this at all: the phage's 225,747-letter genome was never released. |
| 49 | **#37** | Wolbachia TALE-like proteins cause heritable mutatio | `UNCHECKABLE_DATA_MISSING` | `NEEDS_WET_LAB_EASY` | **3/10** | Queued | Nothing could be checked: 0 of the 10 listed datasets contain the insect reads needed. |
| 50 | **#233** | Magnetic fields from neuronal currents may directly  | `UNCHECKABLE_DATA_MISSING` | `NEEDS_WET_LAB_HARD` | **3/10** | Queued | We could not check this claim: our small test on 5 sleepers and 24 minutes of sleep found no brain-wave signal in the scanner data, but |

---

## Deep-Dive Published Bundles (Individual Zenodo DOIs)
- [#38 Hummingbird MHC-I / CD8 + NLRC5](38-hummingbird-mhc1-nlrc5/) — DOI: `10.5281/zenodo.25465660`
- [#111 Common Hippo Heavy-Chain-Only IgG](111-hippo-heavy-chain-igg/) — DOI: `10.5281/zenodo.25465999`
- [#25 Human LINC03112 42-aa Peptide](25-human-linc03112-peptide/) — DOI: `10.5281/zenodo.25466704`
- [#26 Human RNase L mRNA Religation](26-human-rnasel-religation/) — DOI: `10.5281/zenodo.25466706`
- [#297 Limulus Cross-Chromosome Trans-Splicing](297-limulus-trans-splicing/) — DOI: `10.5281/zenodo.25462059`

*AI-assistance disclosure: Computational audits, negative controls, and Blue/Red adversarial reviews were executed using multi-model AI agents (GPT-6.2 Sol, GPT-6.3 Astra, Claude Fable 5.2, Gemini) running canonical open-source bioinformatics tools under human supervision (Ricardo Pinho, PhD).*
