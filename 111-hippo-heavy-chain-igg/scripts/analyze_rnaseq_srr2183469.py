#!/usr/bin/env python3
"""
Independent raw-read analysis of SRR2183469 (Hippopotamus amphibius pooled tissues RNA-seq)
for Conjecture #111:
1. Classify all reads crossing the 5' start of IgG CH2 exons:
   - J -> CH2 (CH1 + hinge skipped, H1-type heavy-chain-only junction)
   - hinge -> CH2 (canonical IgG junction)
   - unspliced intron -> CH2 (gDNA / pre-mRNA control)
   - other / ambiguous
2. Quantify both total reads and deduplicated read pairs, unique start offsets (anti-PCR-dup check),
   and exact translated splice junctions.
3. Measure exact cis-linkage of CH2 position 93 (H1-diagnostic A93 vs paralog G93) on informative
   read pairs crossing J -> CH2 vs hinge -> CH2.
4. Measure V-domain Framework 2 (Kabat 44, 45, 47) amino acid composition on read pairs linked
   to J -> CH2 (H1) vs J -> CH1 (conventional IgG).
5. Check expression of the second CH1-less gene (LOC130852015).
"""
import json, re
from collections import Counter, defaultdict

def rc(s):
    return s.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]

CODON = {
    'TTT':'F','TTC':'F','TTA':'L','TTG':'L','CTT':'L','CTC':'L','CTA':'L','CTG':'L',
    'ATT':'I','ATC':'I','ATA':'I','ATG':'M','GTT':'V','GTC':'V','GTA':'V','GTG':'V',
    'TCT':'S','TCC':'S','TCA':'S','TCG':'S','CCT':'P','CCC':'P','CCA':'P','CCG':'P',
    'ACT':'T','ACC':'T','ACA':'T','ACG':'T','GCT':'A','GCC':'A','GCA':'A','GCG':'A',
    'TAT':'Y','TAC':'Y','TAA':'*','TAG':'*','CAT':'H','CAC':'H','CAA':'Q','CAG':'Q',
    'AAT':'N','AAC':'N','AAA':'K','AAG':'K','GAT':'D','GAC':'D','GAA':'E','GAG':'E',
    'TGT':'C','TGC':'C','TGA':'*','TGG':'W','CGT':'R','CGC':'R','CGA':'R','CGG':'R',
    'AGT':'S','AGC':'S','AGA':'R','AGG':'R','GGT':'G','GGC':'G','GGA':'G','GGG':'G',
}
def tr(dna, frame=0):
    dna = dna[frame:]
    return ''.join(CODON.get(dna[i:i+3], 'X') for i in range(0, len(dna)-2, 3))

# Exact 15-bp CH2 exon starts for all 9 hippo IGHG genes in GCF_030028045.1
CH2_STARTS = {
    "H1_12_14": "CCTGCGAGACCCCGG",  # LOC130852013 (H1), LOC130852012, LOC130852014
    "G10":      "CCTGTGAGACCCCGG",  # LOC130852010
    "G09":      "CCTGTGAGACCCTGG",  # LOC130852009
    "G07":      "CCTGTGAGATCCGGG",  # LOC130852007
    "G08":      "CCCCTGAGCTCCTCG",  # LOC130852008
    "G11":      "CCCCTGAGCTCATCA",  # LOC130852011
    "G15":      "CCCCTGAGCTGCTCA",  # LOC130852015 (2nd CH1-less gene)
}
CH2_RC = {k: rc(v) for k, v in CH2_STARTS.items()}

# Canonical hinge 3' ends (last 12bp before CH2 splice): all end with ...CPKCP / ...CPRCP / ...CPTCP -> CCCAG or CCCAC or CCAAG
# J-segment 3' ends (last 12bp before CH2 splice): ...TVSS(G) -> e.g. CGTCTCCTCAG, CGTCACCTCAG, CGTCTCTTCAG, CGTCTCCTCCG, etc.
# Intron 3' ends immediately upstream of CH2 (negative control): ends with ...CCCCAG / ...TCCCAG / ...CTGCAG (check exact genomic!)
LOCUS_START = 187620000
with open("data/hippo_hap2_ighc_locus.fa") as f:
    locus = "".join(l.strip() for l in f if not l.startswith(">")).upper()
def get_m(s1, e1): return rc(locus[s1 - LOCUS_START : e1 - LOCUS_START + 1])

INTRON_ENDS = set()
for ch2_e in [187786215, 187775154, 187764495, 187753339, 187743818, 187732407, 187722568, 187712379, 187691320]:
    INTRON_ENDS.add(get_m(ch2_e + 1, ch2_e + 12))

# A93 vs G93 19-mers (100% specific within CH2)
A93_FWD, A93_RC = "GTCACCTGCTTAGTGGTGG", rc("GTCACCTGCTTAGTGGTGG")
G93_FWD, G93_RC = "GTCACCTGCTTGGTGGTGG", rc("GTCACCTGCTTGGTGGTGG")

# Classify a 12-bp prefix immediately upstream of CH2 start
def classify_prefix(pre12, full_up):
    if pre12 in INTRON_ENDS:
        return "unspliced_intron"
    # Translate last 12bp in phase-1 (so pre12[-1] is first base of split codon, pre12[-10:-1] is 3 complete codons)
    aa3 = tr(pre12[-10:-1], 0)  # e.g. VSS, TSS, ASS for J; KCP, RCP, PCP, TCP for hinge
    if aa3 in ("VSS", "TSS", "VSA", "VST", "LSS", "ISS", "VTS", "ASS", "VSN", "VSP") or re.search(r'TVS[SA]|LVS[SA]|TVT[SA]', tr(full_up[-25:-1], 0)):
        return "J_to_CH2"
    if "CP" in aa3 or "C" in aa3 or pre12.endswith(("GCCCAG", "GCCCAC", "GCCCCC", "GCCCAA", "CCCAAG", "GCCCGG")):
        return "hinge_to_CH2"
    # Check wider upstream translation (up to 30bp) for WG.GT...TVSS or CPSC/CPKC
    if len(full_up) >= 16:
        aa_w = tr(full_up[-(len(full_up)-1)//3*3 - 1 : -1], 0)
        if re.search(r'WG.GT|TVSS|LVTV|VTVS', aa_w):
            return "J_to_CH2"
        if re.search(r'CP.C|PKCP|PRCP|PTCP|PSCP', aa_w):
            return "hinge_to_CH2"
    return "other"

def orient_to_ch2(read):
    for grp, seq15 in CH2_STARTS.items():
        idx = read.find(seq15)
        if idx >= 12:
            return grp, idx, read[:idx], read[idx:]
        idx2 = read.find(CH2_RC[grp])
        if idx2 != -1 and idx2 + 15 + 12 <= len(read):
            r = rc(read)
            nidx = len(read) - (idx2 + 15)
            return grp, nidx, r[:nidx], r[nidx:]
    return None

def has_a93_or_g93(r1, r2):
    a = (A93_FWD in r1 or A93_RC in r1 or A93_FWD in r2 or A93_RC in r2)
    g = (G93_FWD in r1 or G93_RC in r1 or G93_FWD in r2 or G93_RC in r2)
    if a and not g: return "A93"
    if g and not a: return "G93"
    return None

# Scan data/srr2183469_igg_pairs_FULL.tsv
seen_pairs = set()
total_reads_ch2 = Counter()
dedup_reads_ch2 = Counter()
by_group_class = Counter()
unique_offsets_j_ch2 = set()
unique_offsets_hinge_ch2 = set()
j_ch2_prefixes = Counter()
hinge_ch2_prefixes = Counter()
other_prefixes = Counter()
a93_linkage = Counter()  # (junc_class, A93/G93) on dedup pairs

# For FR2 (Kabat 44, 47) analysis on dedup pairs
fr2_re = re.compile(r'W[IVFYLMA]RQ[APTSVGDN][PSTR][GE][KQERDG]([A-Z])([A-Z])([A-Z])([A-Z])[IVLMFAG]')
CH1_START = "AGTGTGACAGCCCC"  # SVTAP (canonical hippo CH1 start)
CH1_START_RC = rc(CH1_START)
fr2_h1 = Counter()
fr2_conv = Counter()
fr2_h1_44, fr2_h1_47 = Counter(), Counter()
fr2_conv_44, fr2_conv_47 = Counter(), Counter()
h1_cdr3_fr2 = set()
conv_cdr3_fr2 = set()

n_lines = 0
n_dedup = 0
with open("data/srr2183469_igg_pairs_FULL.tsv") as f:
    for line in f:
        n_lines += 1
        spot, r1, r2 = line.rstrip("\n").split("\t")
        pair_key = (r1, r2) if r1 <= r2 else (r2, r1)
        is_new = pair_key not in seen_pairs
        if is_new:
            seen_pairs.add(pair_key)
            n_dedup += 1

        pair_classes = set()
        for r in (r1, r2):
            hit = orient_to_ch2(r)
            if hit:
                grp, idx, up, down = hit
                pre12 = up[-12:]
                cls = classify_prefix(pre12, up)
                total_reads_ch2[cls] += 1
                if is_new:
                    dedup_reads_ch2[cls] += 1
                    by_group_class[(grp, cls)] += 1
                    pair_classes.add(cls)
                    if cls == "J_to_CH2":
                        unique_offsets_j_ch2.add(idx)
                        j_ch2_prefixes[(grp, pre12)] += 1
                    elif cls == "hinge_to_CH2":
                        unique_offsets_hinge_ch2.add(idx)
                        hinge_ch2_prefixes[(grp, pre12)] += 1
                    elif cls == "other":
                        other_prefixes[(grp, pre12)] += 1

        if is_new:
            # A93/G93 linkage
            allele = has_a93_or_g93(r1, r2)
            if allele and len(pair_classes) == 1:
                c0 = next(iter(pair_classes))
                if c0 in ("J_to_CH2", "hinge_to_CH2"):
                    a93_linkage[(c0, allele)] += 1

            # V-domain FR2 on J->CH2 (H1) vs J->CH1 (conventional) pairs
            is_h1_pair = ("J_to_CH2" in pair_classes)
            is_conv_pair = (not is_h1_pair) and (CH1_START in r1 or CH1_START_RC in r1 or CH1_START in r2 or CH1_START_RC in r2)
            if is_h1_pair or is_conv_pair:
                for r in (r1, r2):
                    for s in (r, rc(r)):
                        for frame in range(3):
                            aa = tr(s, frame)
                            m = fr2_re.search(aa)
                            if m:
                                r44, r45, r46, r47 = m.group(1), m.group(2), m.group(3), m.group(4)
                                # deduplicate roughly by FR2 + surrounding 20aa sequence
                                sig = aa[max(0, m.start()-4):m.end()+8]
                                if is_h1_pair and sig not in h1_cdr3_fr2:
                                    h1_cdr3_fr2.add(sig)
                                    fr2_h1[(r44, r45, r46, r47)] += 1
                                    fr2_h1_44[r44] += 1
                                    fr2_h1_47[r47] += 1
                                elif is_conv_pair and sig not in conv_cdr3_fr2:
                                    conv_cdr3_fr2.add(sig)
                                    fr2_conv[(r44, r45, r46, r47)] += 1
                                    fr2_conv_44[r44] += 1
                                    fr2_conv_47[r47] += 1

spliced_tot = total_reads_ch2["J_to_CH2"] + total_reads_ch2["hinge_to_CH2"]
spliced_dedup = dedup_reads_ch2["J_to_CH2"] + dedup_reads_ch2["hinge_to_CH2"]

print(f"=== SRR2183469 FULL-RUN RAW-READ AUDIT ===")
print(f"Extracted IgG pairs: {n_lines:,} total ({n_dedup:,} deduplicated)")
print(f"\n1. Spliced reads at start of CH2 (TOTAL): {dict(total_reads_ch2)}")
if spliced_tot:
    print(f"   J -> CH2 share (total): {total_reads_ch2['J_to_CH2']:,} / {spliced_tot:,} = {100*total_reads_ch2['J_to_CH2']/spliced_tot:.2f}%")
print(f"   Spliced reads at start of CH2 (DEDUP): {dict(dedup_reads_ch2)}")
if spliced_dedup:
    print(f"   J -> CH2 share (dedup): {dedup_reads_ch2['J_to_CH2']:,} / {spliced_dedup:,} = {100*dedup_reads_ch2['J_to_CH2']/spliced_dedup:.2f}%")
print(f"   Unique start offsets (anti-PCR-artifact check): J->CH2 = {len(unique_offsets_j_ch2)}, hinge->CH2 = {len(unique_offsets_hinge_ch2)}")

print("\n2. Breakdown by CH2 paralog group (DEDUP):")
for (grp, cls), cnt in sorted(by_group_class.items()):
    print(f"   {grp:10s} {cls:18s}: {cnt:,}")

print("\n3. Top 10 J -> CH2 junctions (12bp upstream | CH2):")
for (grp, pre), cnt in j_ch2_prefixes.most_common(10):
    print(f"   {grp:10s} {pre} ({tr(pre[-10:-1])}) | CH2 : {cnt:,}")

print("\n4. Top 10 hinge -> CH2 junctions:")
for (grp, pre), cnt in hinge_ch2_prefixes.most_common(10):
    print(f"   {grp:10s} {pre} ({tr(pre[-10:-1])}) | CH2 : {cnt:,}")

print("\n5. Top 10 'other' junctions (diagnostic check):")
for (grp, pre), cnt in other_prefixes.most_common(10):
    print(f"   {grp:10s} {pre} | CH2 : {cnt:,}")

print("\n6. CIS-LINKAGE OF H1-DIAGNOSTIC CH2 A93 (DEDUP PAIRS):")
j_a93 = a93_linkage[("J_to_CH2", "A93")]
j_g93 = a93_linkage[("J_to_CH2", "G93")]
h_a93 = a93_linkage[("hinge_to_CH2", "A93")]
h_g93 = a93_linkage[("hinge_to_CH2", "G93")]
print(f"   J -> CH2     pairs: A93 = {j_a93:,}, G93 = {j_g93:,}  ({100*j_a93/max(1,j_a93+j_g93):.2f}% A93)")
print(f"   hinge -> CH2 pairs: A93 = {h_a93:,}, G93 = {h_g93:,}  ({100*h_a93/max(1,h_a93+h_g93):.2f}% A93)")

print("\n7. V-DOMAIN FR2 (KABAT 44 & 47) ON LINKED READ PAIRS (UNIQUE FR2 CONTEXTS):")
print(f"   H1 (J->CH2)    unique FR2s = {len(h1_cdr3_fr2)} | Kabat 44: {fr2_h1_44.most_common(6)} | Kabat 47: {fr2_h1_47.most_common(6)}")
print(f"   Conv (J->CH1)  unique FR2s = {len(conv_cdr3_fr2)} | Kabat 44: {fr2_conv_44.most_common(6)} | Kabat 47: {fr2_conv_47.most_common(6)}")

out = {
    "extracted_pairs_total": n_lines,
    "extracted_pairs_dedup": n_dedup,
    "ch2_junction_total": dict(total_reads_ch2),
    "ch2_junction_dedup": dict(dedup_reads_ch2),
    "j_to_ch2_share_total_pct": round(100*total_reads_ch2["J_to_CH2"]/max(1,spliced_tot), 2),
    "j_to_ch2_share_dedup_pct": round(100*dedup_reads_ch2["J_to_CH2"]/max(1,spliced_dedup), 2),
    "unique_offsets_j_to_ch2": len(unique_offsets_j_ch2),
    "unique_offsets_hinge_to_ch2": len(unique_offsets_hinge_ch2),
    "by_group_class_dedup": {f"{g}:{c}": v for (g, c), v in by_group_class.items()},
    "a93_linkage_dedup": {
        "J_to_CH2_A93": j_a93, "J_to_CH2_G93": j_g93,
        "hinge_to_CH2_A93": h_a93, "hinge_to_CH2_G93": h_g93,
    },
    "fr2_h1_kabat44": dict(fr2_h1_44), "fr2_h1_kabat47": dict(fr2_h1_47),
    "fr2_conv_kabat44": dict(fr2_conv_44), "fr2_conv_kabat47": dict(fr2_conv_47),
}
with open("results/rnaseq_srr2183469_audit.json", "w") as outf:
    json.dump(out, outf, indent=2)
