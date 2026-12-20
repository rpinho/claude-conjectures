#!/usr/bin/env python3
"""
Exact base-level alignment of B2M exon 2, CD8A/CD8B exons + splice sites,
and NLRC5 6-frame translated audit across Common Swift and 7 hummingbird species
(including basal Topaz, basal Hermit, and two frame-restored Sabrewings).
"""
import os, json, subprocess, re

WORK = os.environ.get("WORK_DIR", str(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
OUT = f"{WORK}/results/synteny"

GENOMES = [
    ("GCF_020740795.1", "Common swift (Apus apus)"),
    ("GCF_003957555.1", "Anna's hummingbird (Calypte anna)"),
    ("GCF_036169615.1", "Tourmaline sunangel (Heliangelus exortis)"),
    ("GCA_023079485.1", "Ruby-throated hummingbird (Archilochus colubris)"),
    ("GCA_023637945.2", "Long-tailed hermit (Phaethornis superciliosus)"),
    ("GCA_038090715.1", "Black jacobin (Florisuga fusca)"),
    ("GCA_055772915.1", "Violet sabrewing (Campylopterus hemileucurus)"),
    ("GCA_055772935.1", "Gray-breasted sabrewing (Campylopterus largipennis)"),
]

RC = str.maketrans("ACGTNacgtn", "TGCANtgcan")
def revcomp(s):
    return s.translate(RC)[::-1]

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
    return "".join(CODON.get(dna[i:i+3], "X") for i in range(0, len(dna)-2, 3))

def read_fa_dict(path):
    d = {}
    with open(path) as f:
        h, b = None, []
        for l in f:
            if l.startswith(">"):
                if h: d[h] = "".join(b).upper()
                h = l[1:].strip().split()[0]
                b = []
            else:
                b.append(l.strip())
        if h: d[h] = "".join(b).upper()
    return d

def sw_local_align(q, t, match=2, mismatch=-2, gap_open=-5, gap_ext=-1):
    """Exact affine-gap local alignment (Gotoh) in pure Python for short exons (<=400bp vs <=1500bp)."""
    m, n = len(q), len(t)
    NEG = -10**9
    H = [[0]*(n+1) for _ in range(m+1)]
    E = [[NEG]*(n+1) for _ in range(m+1)]
    F = [[NEG]*(n+1) for _ in range(m+1)]
    best = (0, 0, 0)
    for i in range(1, m+1):
        qi = q[i-1]
        Hi, Hi1 = H[i], H[i-1]
        Ei, Ei1 = E[i], E[i-1]
        Fi = F[i]
        for j in range(1, n+1):
            e = Ei1[j] + gap_ext
            e2 = Hi1[j] + gap_open + gap_ext
            if e2 > e: e = e2
            Ei[j] = e
            f = Fi[j-1] + gap_ext
            f2 = Hi[j-1] + gap_open + gap_ext
            if f2 > f: f = f2
            Fi[j] = f
            d = Hi1[j-1] + (match if qi == t[j-1] else mismatch)
            v = d
            if e > v: v = e
            if f > v: v = f
            if v < 0: v = 0
            Hi[j] = v
            if v > best[0]:
                best = (v, i, j)
    score, i, j = best
    aq, at = [], []
    qend, tend = i, j
    state = 0
    while i > 0 and j > 0:
        if state == 0:
            if H[i][j] == 0:
                break
            d = H[i-1][j-1] + (match if q[i-1] == t[j-1] else mismatch)
            if H[i][j] == d:
                aq.append(q[i-1]); at.append(t[j-1]); i -= 1; j -= 1
            elif H[i][j] == E[i][j]:
                state = 1
            else:
                state = 2
        elif state == 1:
            aq.append(q[i-1]); at.append("-")
            if E[i][j] == H[i-1][j] + gap_open + gap_ext:
                state = 0
            i -= 1
        else:
            aq.append("-"); at.append(t[j-1])
            if F[i][j] == H[i][j-1] + gap_open + gap_ext:
                state = 0
            j -= 1
    return score, i, qend, j, tend, "".join(reversed(aq)), "".join(reversed(at))

exons = read_fa_dict(f"{OUT}/swift_exons.fa")
b2m_e2 = exons["B2M_exon2"]

print("=== 1. EXACT BASE-LEVEL ALIGNMENT OF B2M EXON 2 (first 95 bp where the 5-bp deletion lies) ===")
b2m_results = {}
for acc, label in GENOMES:
    lfa = f"{OUT}/{acc}_B2M_locus.fa"
    if not os.path.exists(lfa):
        print(f"  {acc}: missing B2M_locus.fa")
        continue
    seq = list(read_fa_dict(lfa).values())[0]
    # Find approximate B2M_exon2 position via a conserved 15-mer in the second half of exon 2
    # or scan both strands with minimap2 hit from synteny_summary.json
    with open(f"{OUT}/synteny_summary.json") as f:
        syn = json.load(f)
    eh = syn.get(acc, {}).get("loci", {}).get("B2M_locus", {}).get("exon_hits", {}).get("B2M_exon2")
    if not eh:
        print(f"  {acc}: no B2M_exon2 hit in synteny_summary.json")
        continue
    ts, te, st = eh["ts"], eh["te"], eh["st"]
    win_s = max(0, ts - 150)
    win_e = min(len(seq), te + 150)
    win = seq[win_s:win_e] if st == "+" else revcomp(seq[win_s:win_e])
    sc, qs, qe, t_s, t_e, aq, at = sw_local_align(b2m_e2, win)
    # Extract aligned target DNA without gaps to check reading frame (phase=2 -> skip first 2 bases of exon 2)
    t_ungapped = at.replace("-", "")
    # Splice acceptor and donor around aligned exon 2
    acc_di = win[t_s-2:t_s] if t_s >= 2 else "??"
    don_di = win[t_e:t_e+2] if t_e+2 <= len(win) else "??"
    # Count net indel length relative to swift (279 bp)
    net_indel = len(t_ungapped) - (qe - qs)
    # Find exact deletion/insertion positions in alignment
    indels = []
    idx = 0
    while idx < len(aq):
        if at[idx] == "-":
            j = idx
            while j < len(aq) and at[j] == "-": j += 1
            qpos = len(aq[:idx].replace("-", "")) + qs
            indels.append(f"DEL_{j-idx}bp@q{qpos}({aq[idx:j]})")
            idx = j
        elif aq[idx] == "-":
            j = idx
            while j < len(aq) and aq[j] == "-": j += 1
            qpos = len(aq[:idx].replace("-", "")) + qs
            indels.append(f"INS_{j-idx}bp@q{qpos}({at[idx:j]})")
            idx = j
        else:
            idx += 1
    aa = translate(t_ungapped, frame=2)
    stops = [k for k, c in enumerate(aa) if c == "*"]
    print(f"\n  {acc} | {label}")
    print(f"    q={qs}-{qe}/279 len_t={len(t_ungapped)} net_indel={net_indel:+d}bp splice={acc_di}..{don_di} indels={indels} stops_in_exon2={len(stops)}@{stops}")
    print(f"    SWIFT: {aq[:95]}")
    print(f"    QUERY: {at[:95]}")
    print(f"    AA   : {aa}")
    b2m_results[acc] = {
        "label": label, "q_range": [qs, qe], "t_len": len(t_ungapped),
        "net_indel_bp": net_indel, "splice": f"{acc_di}..{don_di}",
        "indels": indels, "stops_in_exon2": len(stops), "aa": aa,
        "aln_swift_95": aq[:95], "aln_query_95": at[:95]
    }

print("\n=== 2. EXACT CD8A & CD8B EXON AUDIT (via DIAMOND blastx of each CD8_locus vs Swift CD8A/CD8B) ===")
# Build tiny swift CD8A/CD8B + NLRC5 protein DB
cd8_nlrc5_fa = f"{OUT}/swift_cd8_nlrc5.faa"
import gzip
with gzip.open(f"{WORK}/data/refseq/GCF_020740795.1_protein.faa.gz", "rt") as f, open(cd8_nlrc5_fa, "w") as out:
    h, b = None, []
    want = {"XP_051474270.1": "CD8A", "XP_051475525.1": "CD8B", "XP_051485382.1": "NLRC5"}
    for l in f:
        if l.startswith(">"):
            if h and h.split()[0] in want:
                out.write(f">{want[h.split()[0]]}|{h.split()[0]}\n{''.join(b)}\n")
            h = l[1:].strip(); b = []
        else:
            b.append(l.strip())
    if h and h.split()[0] in want:
        out.write(f">{want[h.split()[0]]}|{h.split()[0]}\n{''.join(b)}\n")
subprocess.run(["diamond", "makedb", "--in", cd8_nlrc5_fa, "-d", f"{OUT}/swift_cd8_nlrc5.dmnd", "--quiet"], check=True)

cd8_nlrc5_results = {}
for acc, label in GENOMES:
    rec = {"label": label}
    for lname, target_prefix in [("CD8_locus", ("CD8A", "CD8B")), ("NLRC5_locus", ("NLRC5",))]:
        lfa = f"{OUT}/{acc}_{lname}.fa"
        if not os.path.exists(lfa): continue
        tsv = f"{OUT}/{acc}_{lname}.blastx.tsv"
        subprocess.run([
            "diamond", "blastx", "--very-sensitive", "-d", f"{OUT}/swift_cd8_nlrc5.dmnd",
            "-q", lfa, "-o", tsv, "-e", "1e-3",
            "-f", "6", "sseqid", "pident", "length", "sstart", "send", "slen", "qstart", "qend", "evalue", "bitscore", "qseq",
            "--quiet"
        ], check=True)
        hits = []
        with open(tsv) as f:
            for line in f:
                p = line.rstrip("\n").split("\t")
                gene = p[0].split("|")[0]
                if gene not in target_prefix: continue
                hits.append(dict(gene=gene, pident=float(p[1]), alen=int(p[2]), sstart=int(p[3]), send=int(p[4]), slen=int(p[5]), qstart=int(p[6]), qend=int(p[7]), ev=float(p[8]), stops=p[10].count("*")))
        # Summarize coverage per gene
        for g in target_prefix:
            gh = [h for h in hits if h["gene"] == g]
            if not gh:
                rec[g] = {"n_hsps": 0, "cov_aa": 0, "cov_pct": 0.0, "max_send": 0, "slen": 0, "internal_stops": 0}
            else:
                slen = gh[0]["slen"]
                covered = set()
                for h in gh:
                    for pos in range(h["sstart"], h["send"]+1):
                        covered.add(pos)
                rec[g] = {
                    "n_hsps": len(gh),
                    "cov_aa": len(covered),
                    "cov_pct": round(100.0 * len(covered) / slen, 1),
                    "s_ranges": sorted([(h["sstart"], h["send"], h["stops"]) for h in gh]),
                    "slen": slen,
                    "internal_stops": sum(h["stops"] for h in gh),
                }
    cd8_nlrc5_results[acc] = rec
    print(f"  {acc:15s} | CD8A: {rec.get('CD8A',{}).get('cov_pct',0):5.1f}% {rec.get('CD8A',{}).get('s_ranges',[])} | CD8B: {rec.get('CD8B',{}).get('cov_pct',0):5.1f}% {rec.get('CD8B',{}).get('s_ranges',[])} | NLRC5: {rec.get('NLRC5',{}).get('cov_pct',0):5.1f}% ({rec.get('NLRC5',{}).get('n_hsps',0)} HSPs, stops={rec.get('NLRC5',{}).get('internal_stops',0)})")

with open(f"{OUT}/base_level_audit.json", "w") as f:
    json.dump({"b2m": b2m_results, "cd8_nlrc5": cd8_nlrc5_results}, f, indent=2)
print("\nSaved base_level_audit.json")
