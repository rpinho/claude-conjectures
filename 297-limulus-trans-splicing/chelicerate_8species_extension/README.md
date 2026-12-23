# c/297 across chelicerates: is BTB–zinc-finger trans-splicing conserved?

2026-12-23. Computational analysis of public data. **Not refereed, no wet-lab evidence.**

## Answer

**Yes in horseshoe crabs, and it also appears in spiders and a tick.** RNA joining a BTB exon to partner exons on other
chromosomes shows up in all 8 species tested. The evidence is thin in *Carcinoscorpius* (4 junctions) and inconclusive in
*Argiope* (1 junction, 2 reads). This covers chelicerates, not the whole arthropod phylum.

Across 160M reads there are 144 interchromosomal junctions from BTB loci; 108 of them enter an exon that can
encode a C2H2 zinc finger. Housekeeping genes put through the same code gave 8 of 3,536.

## Why c/297 and not c/104

c/297 can be tested with ordinary RNA-seq plus a good assembly, and both exist for these species. c/104 is a rare somatic DNA
event (7 joined reads in one animal); testing it needs deep PCR-free long-read DNA from each species. c/104 was not analysed.

## Results

| Species | Group | BTB loci | Junctions | Inter-chromosomal | Zinc-finger acceptor | Target sequences | Donors with ≥3 partners | Housekeeping inter-chr. | Replicated in second sample |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| *Limulus polyphemus* | Xiphosura | 13 | 197 | **58** | 42/58 | 10 | 5 | 4/541 | not run |
| *Tachypleus tridentatus* | Xiphosura | 14 | 50 | **9** | 7/9 | 7 | 1 | 2/476 | not run |
| *Tachypleus gigas* | Xiphosura | 12 | 128 | **24** | 21/24 | 4 | 1 | 0/598 | 7/24 (22 reads) |
| *Carcinoscorpius rotundicauda* | Xiphosura | 13 | 34 | **4** | 2/4 | 3 | 1 | 0/563 | 1/4 (1 reads) |
| *Parasteatoda tepidariorum* | Araneae (Theridiidae) | 5 | 41 | **20** | 16/20 | 7 | 3 | 2/449 | not run |
| *Argiope bruennichi* | Araneae (Araneidae) | 4 | 6 | **1** | 1/1 | 1 | 0 | 0/124 | not run |
| *Uloborus diversus* | Araneae (Uloboridae) | 5 | 15 | **8** | 6/8 | 6 | 2 | 0/368 | 1/8 (1 reads) |
| *Ixodes scapularis* | Ixodida (tick) | 5 | 38 | **20** | 13/20 | 7 | 2 | 0/417 | 9/20 (23 reads) |

*Ixodes* counts are between scaffolds. 17 of its 20 join two of the 14 largest scaffolds (each ≥90 Mb).

1. **The horseshoe crab donor is unchanged.** The last 24 nt of the published *Limulus* donor exon are identical in all four
   species, and in each one that site joins to many different sequences.
2. **Some individual joins are conserved.** 7 of 56 *Limulus* interchromosomal acceptors match one in *T. gigas* (≤3 mismatches in
   24 nt; shuffled expectation 0). One, `GTTATCCTCGCTACCAGTGGTCTA`, is interchromosomal in *Limulus*, *T. tridentatus* and *T. gigas*.
3. **The tick is the most interesting new case.** Two BTB donors account for all 20 joins. In an independent tick sample
   9 of 20 recur (23 reads), against 0 of 100 control probes. The conjecture's title and summary name only
   spiders and horseshoe crabs.
4. **They look spliced, not like chimeras.** 144 of 151 uniquely placed interchromosomal joins sit right after an `AG`; random
   joining would give about 1 in 16.

## What is new and what is not

The [original conjecture](https://conjectures.claude.com/genome-gazing/297) already reports joined RNA in *Limulus*, golden orb-weavers, a tarantula, a velvet spider and the
house spider, and compared *T. tridentatus* zinc-finger exons at the DNA level. *Limulus* and *Parasteatoda* here are therefore
controls. As far as that page and one web search show, the additions are RNA joins in *T. tridentatus*, *T. gigas*,
*Carcinoscorpius*, *Uloborus* and *Ixodes*. A proper literature search is still needed before claiming priority.

## Method

- 10M read pairs from one run per species. BTB loci found with miniprot using the *Limulus* donor BTB domain (≥35% identity).
- Donors: unique 24-mers ending at a genomic `GT`, from the BTB hit to 8 kb downstream. Reads carrying one were split there.
- A junction needs the next 24 nt to occur exactly once in the genome, directly after `AG`, with ≥2 different read offsets.
- Interchromosomal means a different sequence, and the joined 24-mer must be absent from the assembly.
- Background control: exon ends of up to 150 conserved housekeeping genes. Replication control: a housekeeping donor paired
  with the same acceptor.
- Thresholds were set before any non-*Limulus* species was scanned. The splice-site count, chunked alignment and
  best-hit-per-gene choice were added later; no threshold changed.

| Species | Assembly | RNA run | Reads |
|---|---|---|---:|
| *Limulus polyphemus* | GCA_047678235.1 | SRR2616680 | 20,000,000 |
| *Tachypleus tridentatus* | GCA_004210375.1 | DRR345812 | 20,000,000 |
| *Tachypleus gigas* | GCA_014155125.1 | SRR11233738 | 20,000,000 |
| *Carcinoscorpius rotundicauda* | GCA_011833715.1 | SRR14663353 | 20,000,000 |
| *Parasteatoda tepidariorum* | GCA_982258835.1 | SRR23434848 | 20,000,000 |
| *Argiope bruennichi* | GCA_947563725.1 | SRR11610571 | 20,000,000 |
| *Uloborus diversus* | GCA_026930045.1 | SRR19626865 | 20,000,000 |
| *Ixodes scapularis* | GCA_016920785.2 | SRR30691972 | 20,000,000 |

## Limits

- **Assembly and individual differences remain possible.** RNA and genome mostly come from different animals. A missing local
  exon copy could mimic a join, though it would have to recur in independently built assemblies. Matched DNA was not tested.
- *Limulus*, *T. tridentatus* and the spiders were searched on assembled chromosomes only, without unplaced scaffolds.
- Homology between horseshoe crab, spider and tick donors is by BTB similarity; no gene tree was built. No interchromosomal
  acceptor is shared between crabs and spiders at this threshold, so one ancient origin versus repeated origins is **unresolved**.
- "Zinc-finger acceptor" means the motif is open in any of three frames, not proven in frame with the BTB domain.
- Replication is weak in *Uloborus* (1 read) and *Carcinoscorpius* (1 read), and was not run for four species.
- Same-chromosome joins over 500 kb or in inverted order are common in the crabs and are excluded from the counts above.
- No insect or other non-chelicerate was run. No protein evidence.

## Next checks

1. Matched DNA and RNA from one tick, to rule out missing local copies.
2. A BTB gene tree plus a scorpion, a harvestman and an insect, to settle one origin versus several.
3. An independent referee before any public claim.

## Files

`results/cross_species.json` (all numbers above), `results/junctions_*.json` (every junction with an example read),
`results/replication.json`, `results/horseshoe_acceptor_conservation.json`, `scripts/`.
