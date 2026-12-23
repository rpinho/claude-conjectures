"""Adds totals + replication to results/cross_species.json and writes REPORT.md from it."""
import json
d=json.load(open('results/cross_species.json'));R=json.load(open('results/replication.json'));d['independent_sample_replication']=R
key={'Ixodes scapularis':'Isca','Uloborus diversus':'Udiv','Tachypleus gigas':'Tgig','Carcinoscorpius rotundicauda':'Crot'}
S=d['species'];T=lambda f:sum(f(s) for s in S)
tot=dict(inter=T(lambda s:s['btb']['inter']),zf=T(lambda s:s['btb']['inter_c2h2']),hki=T(lambda s:s['housekeeping']['inter']),hkn=T(lambda s:s['housekeeping']['junctions']),ag=T(lambda s:s['btb']['ag_vs_nonag_ge2reads']['inter'][0]),nag=T(lambda s:s['btb']['ag_vs_nonag_ge2reads']['inter'][1]),reads=T(lambda s:s['reads_scanned']))
isc=[j for j in json.load(open('results/junctions_Isca.json'))['junctions'] if j['kind']=='BTB' and j['cls']=='inter' and j['offsets']>=2 and not j['junction_contiguous_in_genome']]
big={f'JADPSH0200000{i:02d}.1' for i in range(1,15)};tick_big=sum(j['acceptor'][0] in big and j['donor'][0] in big for j in isc)
tot['tick_between_14_largest_scaffolds']=tick_big;d['totals']=tot
d['verdict']='Conserved in horseshoe crabs; present in house spider, Uloborus and tick; Argiope inconclusive. Sequence-level only, not refereed.'
json.dump(d,open('results/cross_species.json','w'),indent=1)
rows=[]
for s in S:
    b,h=s['btb'],s['housekeeping'];r=R.get(key.get(s['species']))
    rows.append(f"| *{s['species']}* | {s['clade']} | {b['loci_scanned']} | {b['junctions']} | **{b['inter']}** | {b['inter_c2h2']}/{b['inter']} | {b['inter_target_seqs']} | {s['hubs_ge3_partners']} | {h['inter']}/{h['junctions']} | "+(f"{r['replicated']}/{r['junctions_tested']} ({r['reads_on_junctions']} reads)" if r else 'not run')+" |")
P=d['pairwise'];LT=P['Lpol-Tgig'];I=R['Isca']
hs='\n'.join(f"| *{s['species']}* | {s['assembly']} | {s['rna_run']} | {s['reads_scanned']:,} |" for s in S)
nl='\n'
open('REPORT.md','w').write(f"""# c/297 across chelicerates: is BTB–zinc-finger trans-splicing conserved?

2026-12-23. Computational analysis of public data. **Not refereed, no wet-lab evidence.**

## Answer

**Yes in horseshoe crabs, and it also appears in spiders and a tick.** RNA joining a BTB exon to partner exons on other
chromosomes shows up in all 8 species tested. The evidence is thin in *Carcinoscorpius* (4 junctions) and inconclusive in
*Argiope* (1 junction, 2 reads). This covers chelicerates, not the whole arthropod phylum.

Across {tot['reads']/1e6:.0f}M reads there are {tot['inter']} interchromosomal junctions from BTB loci; {tot['zf']} of them enter an exon that can
encode a C2H2 zinc finger. Housekeeping genes put through the same code gave {tot['hki']} of {tot['hkn']:,}.

## Why c/297 and not c/104

c/297 can be tested with ordinary RNA-seq plus a good assembly, and both exist for these species. c/104 is a rare somatic DNA
event (7 joined reads in one animal); testing it needs deep PCR-free long-read DNA from each species. c/104 was not analysed.

## Results

| Species | Group | BTB loci | Junctions | Inter-chromosomal | Zinc-finger acceptor | Target sequences | Donors with ≥3 partners | Housekeeping inter-chr. | Replicated in second sample |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
{nl.join(rows)}

*Ixodes* counts are between scaffolds. {tick_big} of its {len(isc)} join two of the 14 largest scaffolds (each ≥90 Mb).

1. **The horseshoe crab donor is unchanged.** The last 24 nt of the published *Limulus* donor exon are identical in all four
   species, and in each one that site joins to many different sequences.
2. **Some individual joins are conserved.** {LT['shared_acceptors_le3mm']} of {LT['interchrom_acceptors'][0]} *Limulus* interchromosomal acceptors match one in *T. gigas* (≤3 mismatches in
   24 nt; shuffled expectation {LT['shuffled_null_mean']:.0f}). One, `GTTATCCTCGCTACCAGTGGTCTA`, is interchromosomal in *Limulus*, *T. tridentatus* and *T. gigas*.
3. **The tick is the most interesting new case.** Two BTB donors account for all {len(isc)} joins. In an independent tick sample
   {I['replicated']} of {I['junctions_tested']} recur ({I['reads_on_junctions']} reads), against {I['control_hit']} of {I['control_probes']} control probes. The conjecture's title and summary name only
   spiders and horseshoe crabs.
4. **They look spliced, not like chimeras.** {tot['ag']} of {tot['ag']+tot['nag']} uniquely placed interchromosomal joins sit right after an `AG`; random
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
{hs}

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
""")
print(tot)
