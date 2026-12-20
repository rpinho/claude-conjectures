#!/usr/bin/env python3
"""
Independent syntenic locus & lesion audit for Conjecture #38:
- B2M (PATL2..TERB2)
- CD8A & CD8B (RMND5A..KRCC1)
- NLRC5 (CPNE2..CETP)
across Common Swift (outgroup) and hummingbird genomes.
"""
import gzip, os, subprocess, json, re

WORK = os.environ.get("WORK_DIR", str(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
GDIR = f"{WORK}/data/genomes"
REF = f"{WORK}/data/refseq"
OUT = f"{WORK}/results/synteny"
os.makedirs(OUT, exist_ok=True)

GENOMES = [
    ("GCF_020740795.1", "Common swift (Apus apus) [OUTGROUP]"),
    ("GCF_003957555.1", "Anna's hummingbird (Calypte anna)"),
    ("GCF_036169615.1", "Tourmaline sunangel (Heliangelus exortis)"),
    ("GCA_023079485.1", "Ruby-throated hummingbird (Archilochus colubris)"),
    ("GCA_023637945.2", "Long-tailed hermit (Phaethornis superciliosus) [BASAL HERMIT]"),
    ("GCA_038090715.1", "Black jacobin (Florisuga fusca) [BASAL TOPAZ]"),
    ("GCA_055772915.1", "Violet sabrewing (Campylopterus hemileucurus) [SABREWING]"),
    ("GCA_055772935.1", "Gray-breasted sabrewing (Campylopterus largipennis) [SABREWING]"),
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

def fetch_regions_from_fna_gz(fna_gz, regions):
    """regions: dict of name -> (chrom, start_1based, end_1based, strand)"""
    needed = set(v[0] for v in regions.values())
    seqs = {}
    with gzip.open(fna_gz, "rt") as f:
        cur = None
        buf = []
        for line in f:
            if line.startswith(">"):
                if cur in needed:
                    seqs[cur] = "".join(buf)
                cur = line[1:].split()[0]
                buf = [] if cur in needed else None
            elif buf is not None:
                buf.append(line.strip())
        if cur in needed:
            seqs[cur] = "".join(buf)
    out = {}
    for name, (ch, s, e, st) in regions.items():
        if ch not in seqs:
            continue
        sub = seqs[ch][max(0, s-1):e].upper()
        if st == "-":
            sub = revcomp(sub)
        out[name] = sub
    return out

# 1. Extract swift reference anchor regions & target exons
swift_fna = f"{GDIR}/GCF_020740795.1_genomic.fna.gz"
swift_regions = {
    "PATL2_anchor": ("NC_067291.1", 864723, 870268, "+"),
    "TERB2_anchor": ("NC_067291.1", 877458, 881788, "+"),
    "B2M_locus":    ("NC_067291.1", 873500, 875500, "+"),
    "B2M_exon1":    ("NC_067291.1", 873873, 873942, "+"),
    "B2M_exon2":    ("NC_067291.1", 874086, 874364, "+"),
    "B2M_exon3":    ("NC_067291.1", 874855, 874868, "+"),
    "RMND5A_anchor":("NC_067285.1", 109360998, 109389617, "+"),
    "KRCC1_anchor": ("NC_067285.1", 109447356, 109455657, "+"),
    "CD8A_exon1":   ("NC_067285.1", 109403556, 109403601, "-"),
    "CD8A_exon2":   ("NC_067285.1", 109402654, 109403022, "-"),
    "CD8A_exon3":   ("NC_067285.1", 109402026, 109402112, "-"),
    "CD8A_exon4":   ("NC_067285.1", 109401445, 109401561, "-"),
    "CD8A_exon5":   ("NC_067285.1", 109400431, 109400461, "-"),
    "CD8A_exon6":   ("NC_067285.1", 109398030, 109398084, "-"),
    "CD8B_exon1":   ("NC_067285.1", 109424206, 109424251, "-"),
    "CD8B_exon2":   ("NC_067285.1", 109420816, 109421166, "-"),
    "CD8B_exon3":   ("NC_067285.1", 109418382, 109418477, "-"),
    "CD8B_exon4":   ("NC_067285.1", 109417734, 109417823, "-"),
    "CD8B_exon5":   ("NC_067285.1", 109417576, 109417616, "-"),
    "CPNE2_anchor": ("NC_067292.1", 20445394, 20499870, "+"),
    "CETP_anchor":  ("NC_067292.1", 20562566, 20572777, "+"),
    "NLRC5_exon4":  ("NC_067292.1", 20539406, 20541146, "-"),
}
print("Extracting swift reference anchors and exons...")
sseqs = fetch_regions_from_fna_gz(swift_fna, swift_regions)

anchor_fa = f"{OUT}/swift_anchors.fa"
with open(anchor_fa, "w") as f:
    for k in ["PATL2_anchor", "TERB2_anchor", "RMND5A_anchor", "KRCC1_anchor", "CPNE2_anchor", "CETP_anchor"]:
        f.write(f">{k}\n{sseqs[k]}\n")

exon_fa = f"{OUT}/swift_exons.fa"
with open(exon_fa, "w") as f:
    for k, v in sseqs.items():
        if "_exon" in k:
            f.write(f">{k}\n{v}\n")

# Save swift B2M exon 2 for reference
print(f"Swift B2M_exon2 ({len(sseqs['B2M_exon2'])} bp, phase=2):")
print("  DNA:", sseqs["B2M_exon2"][:120])
print("  AA :", translate(sseqs["B2M_exon2"], frame=2))

# 2. For each available genome, locate syntenic anchors with minimap2 (-I 300M --split-prefix)
available = []
for acc, label in GENOMES:
    p = f"{GDIR}/{acc}_genomic.fna.gz"
    if os.path.exists(p) and os.path.getsize(p) > 200_000_000:
        # quick gzip integrity check of trailer via gzip -t? No, check if still being written by checking lsof or size
        available.append((acc, label, p))
print(f"\nFound {len(available)} genomes >= 200 MB:", [a[0] for a in available])

summary = {}
for acc, label, fna in available:
    print(f"\n================ {acc}: {label} ================")
    paf = f"{OUT}/{acc}_anchors.paf"
    cmd = ["minimap2", "-x", "asm20", "-I", "300M", "--split-prefix", f"{OUT}/tmp_{acc}", "-t", "6", fna, anchor_fa]
    r = subprocess.run(cmd, stdout=open(paf, "w"), stderr=subprocess.PIPE, text=True)
    if r.returncode != 0:
        print("  minimap2 failed (maybe still downloading?):", r.stderr[:200])
        continue
    # Parse best hit per anchor
    best = {}
    with open(paf) as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            q, qlen, qs, qe, st, t, tlen, ts, te, nmatch, alen, mapq = p[0], int(p[1]), int(p[2]), int(p[3]), p[4], p[5], int(p[6]), int(p[7]), int(p[8]), int(p[9]), int(p[10]), int(p[11])
            if q not in best or nmatch > best[q]["nmatch"]:
                best[q] = dict(t=t, ts=ts, te=te, st=st, nmatch=nmatch, alen=alen, mapq=mapq)
    
    # Extract the 3 syntenic loci windows from this genome
    loci_to_fetch = {}
    sp_rec = {"label": label, "anchors": best, "loci": {}}
    for lname, a1, a2, pad in [
        ("B2M_locus", "PATL2_anchor", "TERB2_anchor", 2000),
        ("CD8_locus", "RMND5A_anchor", "KRCC1_anchor", 2000),
        ("NLRC5_locus", "CPNE2_anchor", "CETP_anchor", 2000),
    ]:
        if a1 in best and a2 in best and best[a1]["t"] == best[a2]["t"]:
            ch = best[a1]["t"]
            # intergenic span between a1 and a2
            lo_outer = min(best[a1]["ts"], best[a2]["ts"])
            hi_outer = max(best[a1]["te"], best[a2]["te"])
            if best[a1]["te"] < best[a2]["ts"]:
                ig_s, ig_e = best[a1]["te"], best[a2]["ts"]
                orient = "+"
            else:
                ig_s, ig_e = best[a2]["te"], best[a1]["ts"]
                orient = "-"
            loci_to_fetch[lname] = (ch, ig_s - pad, ig_e + pad, orient)
            print(f"  {lname:12s}: {ch}:{ig_s}-{ig_e} ({orient}) intergenic={(ig_e-ig_s)/1e3:.2f} kb")
            sp_rec["loci"][lname] = {"chrom": ch, "ig_start": ig_s, "ig_end": ig_e, "orient": orient, "ig_kb": round((ig_e-ig_s)/1e3, 2)}
        else:
            print(f"  {lname:12s}: anchors not on same scaffold: {a1}={best.get(a1,{}).get('t')} {a2}={best.get(a2,{}).get('t')}")

    lseqs = fetch_regions_from_fna_gz(fna, loci_to_fetch)
    for lname, seq in lseqs.items():
        n_count = seq.count("N")
        sp_rec["loci"][lname]["n_count"] = n_count
        lpath = f"{OUT}/{acc}_{lname}.fa"
        with open(lpath, "w") as f:
            f.write(f">{acc}_{lname}\n{seq}\n")
        print(f"    -> extracted {len(seq)} bp, N_count={n_count}")

        # Align swift exons to this locus using minimap2 -x splice / asm20 -c --cs -k 9 -w 3
        epaf = f"{OUT}/{acc}_{lname}_exons.paf"
        subprocess.run(
            ["minimap2", "-x", "asm20", "-k", "9", "-w", "3", "-n", "1", "-m", "15", "-s", "25", "-c", "--cs=long", lpath, exon_fa],
            stdout=open(epaf, "w"), stderr=subprocess.DEVNULL
        )
        ex_hits = {}
        with open(epaf) as f:
            for line in f:
                p = line.rstrip("\n").split("\t")
                q = p[0]
                if lname == "B2M_locus" and not q.startswith("B2M_"): continue
                if lname == "CD8_locus" and not q.startswith("CD8"): continue
                if lname == "NLRC5_locus" and not q.startswith("NLRC5"): continue
                cs = [x for x in p[12:] if x.startswith("cs:Z:")][0][5:]
                nmatch = int(p[9])
                if q not in ex_hits or nmatch > ex_hits[q]["nmatch"]:
                    ex_hits[q] = dict(qlen=int(p[1]), qs=int(p[2]), qe=int(p[3]), st=p[4], ts=int(p[7]), te=int(p[8]), nmatch=nmatch, alen=int(p[10]), cs=cs)
        sp_rec["loci"][lname]["exon_hits"] = ex_hits
        for q, h in sorted(ex_hits.items()):
            # Check splice acceptor (2bp before) and donor (2bp after) in locus
            ts, te, st = h["ts"], h["te"], h["st"]
            if st == "+":
                acc_di = seq[ts-2:ts]
                don_di = seq[te:te+2]
            else:
                acc_di = revcomp(seq[te:te+2])
                don_di = revcomp(seq[ts-2:ts])
            # Summarize indels from cs string
            indels = re.findall(r'[+-][acgtn]+', h["cs"])
            print(f"    EXON {q:12s}: q={h['qs']}-{h['qe']}/{h['qlen']} st={st} t={ts}-{te} match={h['nmatch']}/{h['alen']} splice={acc_di}..{don_di} indels={indels[:8]}")
    summary[acc] = sp_rec

with open(f"{OUT}/synteny_summary.json", "w") as f:
    json.dump(summary, f, indent=2)
print("\nSaved synteny_summary.json")
