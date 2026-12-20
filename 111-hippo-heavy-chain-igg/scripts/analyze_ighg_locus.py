#!/usr/bin/env python3
"""Detailed exon, ORF, splice-site, and deletion breakpoint analysis of all 9 hippo IGHG genes."""
import difflib, re

LOCUS_START = 187620000

def revcomp(s):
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

def translate(dna, frame=0):
    dna = dna.upper()[frame:]
    return ''.join(CODON.get(dna[i:i+3], 'X') for i in range(0, len(dna)-2, 3))

with open("data/hippo_hap2_ighc_locus.fa") as f:
    seq = "".join(l.strip() for l in f if not l.startswith(">")).upper()

def get_minus(start1, end1):
    return revcomp(seq[start1 - LOCUS_START : end1 - LOCUS_START + 1])

genes = [
    ("LOC130852015", 187785886, 187786215, 187785482, 187785802),
    ("LOC130852014", 187774825, 187775154, 187774421, 187774741),
    ("LOC130852013", 187764166, 187764495, 187763762, 187764082),
    ("LOC130852012", 187753010, 187753339, 187752606, 187752926),
    ("LOC130852011", 187743489, 187743818, 187743085, 187743405),
    ("LOC130852010", 187732078, 187732407, 187731674, 187731994),
    ("LOC130852009", 187722239, 187722568, 187721835, 187722155),
    ("LOC130852008", 187712050, 187712379, 187711646, 187711966),
    ("LOC130852007", 187690991, 187691320, 187690586, 187690906),
]

print("=== 1. CH2 & CH3 ORF / SPLICE / A93 CHECK (frame=2, IgG phase-1 exons) ===")
print(f"{'Gene':14s} {'Acc':4s} {'Don':4s} {'Pos93':6s} {'CH2_aa[:20]':22s} {'CH3_end_aa':18s} {'CH2_stops':9s} {'CH3_stops':9s}")
upstreams = {}
ch2_dict = {}
for name, ch2_s, ch2_e, ch3_s, ch3_e in genes:
    acc = get_minus(ch2_e + 1, ch2_e + 2)
    ch2 = get_minus(ch2_s, ch2_e)
    don = get_minus(ch2_s - 2, ch2_s - 1)
    ch3 = get_minus(ch3_s, ch3_e)
    ch2_aa = translate(ch2, 2)
    ch3_aa = translate(ch3, 2)
    # Also check secreted stop codon right after CH3 (ch3 ends with ...GK* or similar)
    ch3_ext = get_minus(ch3_s - 6, ch3_e)
    ch3_ext_aa = translate(ch3_ext, 2)
    pos93 = ch2[2 + 92]  # 1-based position 93 from first complete codon (index 2)
    print(f"{name:14s} {acc:4s} {don:4s} {pos93:6s} {ch2_aa[:20]:22s} {ch3_ext_aa[-15:]:18s} {ch2_aa.count('*'):9d} {ch3_aa[:-1].count('*'):9d}")
    upstreams[name] = get_minus(ch2_e + 1, ch2_e + 2500)
    ch2_dict[name] = ch2

print("\n=== 2. CH1 & HINGE SCAN (2.5 kb upstream of CH2) ===")
for name, ch2_s, ch2_e, ch3_s, ch3_e in genes:
    up = upstreams[name]
    hits = []
    for frame in range(3):
        aa = translate(up, frame)
        for motif in ["SVFPL", "VFPLA", "CLVKD", "SWNSG", "HTFPA", "YTCNV", "ASTTA", "ASTKG"]:
            for m in re.finditer(motif, aa):
                nt_pos = frame + m.start()*3
                dist = len(up) - nt_pos
                hits.append((motif, dist))
    print(f"{name:14s}: {hits}")

print("\n=== 3. ALIGN LOC130852013 (H1) AND LOC130852015 UPSTREAM TO LOC130852012 (CLOSEST PARALOG) ===")
# First check pairwise CH2 identity of H1 (LOC130852013) to all other genes
for name, *_ in genes:
    if name == "LOC130852013": continue
    diffs = sum(a != b for a, b in zip(ch2_dict["LOC130852013"], ch2_dict[name]))
    print(f"CH2 diffs LOC130852013 vs {name}: {diffs}/330 ({100*(1-diffs/330):.1f}%)")

# Compare LOC130852013 upstream vs LOC130852012 upstream using difflib on 2500bp
ref = upstreams["LOC130852012"]
h1  = upstreams["LOC130852013"]
sm = difflib.SequenceMatcher(None, ref, h1, autojunk=False)
print("\nBlocks matching LOC130852012 (ref) vs LOC130852013 (H1) in 2500bp upstream of CH2:")
for tag, i1, i2, j1, j2 in sm.get_opcodes():
    if (i2 - i1) >= 20 or (j2 - j1) >= 20 or tag == 'equal' and (i2 - i1) >= 15:
        print(f"  {tag:8s} ref[{i1:4d}:{i2:4d}] ({i2-i1:4d}bp, dist_CH2={2500-i2:4d}..{2500-i1:4d}) -> h1[{j1:4d}:{j2:4d}] ({j2-j1:4d}bp, dist_CH2={2500-j2:4d}..{2500-j1:4d})")

# Also check hinge region (last 600bp before CH2) in LOC130852012 vs LOC130852013
print("\n=== 4. HINGE REGION (300-600bp upstream of CH2) IN LOC130852012 vs LOC130852013 ===")
# Find where hinge exon is in LOC130852012 and LOC130852013
# In LOC130852009, hinge was 187722693-187722767 (75bp), which is 124bp-198bp upstream of CH2? Wait: CH2_e=187722568, 187722693-187722568=125bp!
# Wait: 187722693 - 187722568 = 125bp? No, 125bp intron! Let's check 100..550bp upstream of CH2 for all genes!
for name, ch2_s, ch2_e, ch3_s, ch3_e in genes:
    # Look at region 400..550bp upstream of CH2 and 100..250bp upstream of CH2
    up = upstreams[name]
    # Search for CPPC / CPSC / CPKC / EPKS / VPKC / THTCP / KCP in all frames in last 700bp
    sub = up[-700:]
    chits = []
    for f in range(3):
        aa = translate(sub, f)
        for m in re.finditer(r'C.{1,3}C', aa):
            pos = len(sub) - (f + m.start()*3)
            # grab 20aa context
            ctx = aa[max(0,m.start()-6):m.end()+8]
            chits.append((pos, ctx))
    print(f"{name:14s} hinge Cys motifs (dist upstream of CH2): {chits[:4]}")
