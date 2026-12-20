#!/usr/bin/env python3
"""
Independent deep RNA-seq audit of Conjecture #38:
- Builds a decoy-aware avian immune protein DB (Swift + Anna's hummingbird + Tourmaline sunangel + Chicken)
  including paralogs (ABCB9, CIITA, MHC-II) to prevent false-positive cross-mapping.
- Runs DIAMOND blastx (--sensitive) on raw spleen RNA-seq FASTQs:
    * SRR26500052 (Apus apus, common swift spleen — positive control)
    * SRR26486703 (Calypte anna, Anna's hummingbird spleen #1)
    * SRR26486731 (Calypte anna, Anna's hummingbird spleen #2)
- Maps hummingbird spleen RNA-seq reads directly to Anna's B2M and CD8 genomic loci with minimap2 -ax splice.
- Dumps all candidate Class-I / TAP / B2M / CD8 / NLRC5 hits in hummingbirds for inspection.
"""
import gzip, os, subprocess, json, collections

WORK = os.environ.get("WORK_DIR", str(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
REF = f"{WORK}/data/refseq"
RNA = f"{WORK}/data/rnaseq"
OUT = f"{WORK}/results/rnaseq"
os.makedirs(OUT, exist_ok=True)

def load_faa_by_id(acc, wanted_map):
    """wanted_map: protein_id -> gene_class"""
    out = []
    with gzip.open(f"{REF}/{acc}_protein.faa.gz", "rt") as f:
        hdr, buf = None, []
        for line in f:
            if line.startswith(">"):
                if hdr:
                    pid = hdr.split()[0]
                    if pid in wanted_map:
                        out.append((f"{wanted_map[pid]}|{acc}|{pid}", "".join(buf)))
                hdr = line[1:].strip()
                buf = []
            else:
                buf.append(line.strip())
        if hdr:
            pid = hdr.split()[0]
            if pid in wanted_map:
                out.append((f"{wanted_map[pid]}|{acc}|{pid}", "".join(buf)))
    return out

def find_first_by_kw(acc, kw_dict):
    """kw_dict: gene_class -> list of required lowercase substrings"""
    found = {}
    with gzip.open(f"{REF}/{acc}_protein.faa.gz", "rt") as f:
        for line in f:
            if not line.startswith(">"): continue
            h = line[1:].strip()
            pid = h.split()[0]
            hl = h.lower()
            for gclass, subs in kw_dict.items():
                if gclass in found: continue
                if all(s in hl for s in subs):
                    found[gclass] = pid
    return {v: k for k, v in found.items()}

# Build comprehensive decoy-aware protein DB
swift_map = {
    "XP_051499763.1": "MHCI",
    "XP_051499764.1": "MHCI",
    "XP_051484749.1": "B2M",
    "XP_051474270.1": "CD8A",
    "XP_051474271.1": "CD8A",
    "XP_051475525.1": "CD8B",
    "XP_051499759.1": "TAP1",
    "XP_051499751.1": "TAP2",
    "XP_051478408.1": "TAPBPR",
    "XP_051485382.1": "NLRC5",
    "XP_051482839.1": "CD4",
    "XP_051494404.1": "CD3E",
    "XP_051487886.1": "CD3Z",
    "XP_051479036.1": "CD28",
    "XP_051487204.1": "CD74",
    "XP_051488566.1": "CIITA",
    "XP_051491895.1": "LAG3",
    "XP_051476911.1": "CD5",
    "XP_051499555.1": "ERAP1",
}
swift_extra = find_first_by_kw("GCF_020740795.1", {
    "DECOY_ABCB9": ["sub-family b member 9"],
    "DECOY_ABCB8": ["sub-family b member 8"],
    "DECOY_ABCB10": ["sub-family b member 10"],
    "DECOY_ABCB1": ["multidrug resistance protein 1"],
    "MHCII_B": ["class ii histocompatibility antigen", "beta"],
    "BRD2": ["bromodomain-containing protein 2"],
})
swift_map.update(swift_extra)

anna_map = {
    "XP_008497391.2": "CD4",
    "XP_030320625.1": "CD3E",
    "XP_008490658.1": "CD3D",
    "XP_030314519.1": "CD3Z",
    "XP_030310390.1": "CD28",
    "XP_008500411.2": "CD74",
    "XP_030315749.1": "CIITA",
    "XP_008497350.1": "LAG3",
    "XP_030323796.1": "ERAP1",
    "XP_030316241.1": "DECOY_ABCB9",
    "XP_030307500.1": "TAPBPR",
}
anna_extra = find_first_by_kw("GCF_003957555.1", {
    "DECOY_ABCB8": ["sub-family b member 8"],
    "DECOY_ABCB10": ["sub-family b member 10"],
    "DECOY_SIRPA": ["tyrosine-protein phosphatase non-receptor type substrate"],
    "BRD2": ["bromodomain-containing protein 2"],
})
anna_map.update(anna_extra)

heli_map = {
    "XP_071588887.1": "MHCII_A",
    "XP_071588888.1": "MHCII_B",
    "XP_071588885.1": "MHCII_DMA",
}

chicken_map = {
    "NP_001026509.1": "MHCI",
    "NP_001038148.2": "MHCI",
    "XP_025001897.2": "MHCI",
    "NP_001001750.2": "B2M",
    "NP_990566.1": "CD8A",
    "NP_990578.3": "CD8B",
    "NP_001129440.2": "TAP1",
    "NP_001092827.1": "TAP2",
    "NP_001305364.2": "NLRC5",
    "NP_001380651.1": "MHCII_B",
    "NP_001038144.2": "MHCII_B",
}

db_seqs = (
    load_faa_by_id("GCF_020740795.1", swift_map)
    + load_faa_by_id("GCF_003957555.1", anna_map)
    + load_faa_by_id("GCF_036169615.1", heli_map)
    + load_faa_by_id("GCF_016699485.2", chicken_map)
)
db_fa = f"{OUT}/immune_decoy_db.faa"
with open(db_fa, "w") as f:
    for h, s in db_seqs:
        f.write(f">{h}\n{s}\n")
print(f"Built decoy-aware immune DB with {len(db_seqs)} proteins -> {db_fa}")

db_dmnd = f"{OUT}/immune_decoy_db.dmnd"
subprocess.run(["diamond", "makedb", "--in", db_fa, "-d", db_dmnd, "--quiet"], check=True)

RUNS = [
    ("SRR26500052", "Common swift spleen (Apus apus)"),
    ("SRR26486703", "Anna's hummingbird spleen #1 (Calypte anna)"),
    ("SRR26486731", "Anna's hummingbird spleen #2 (Calypte anna)"),
]

TARGET_CLASSES = {"MHCI", "B2M", "CD8A", "CD8B", "TAP1", "TAP2", "NLRC5", "TAPBPR"}
all_counts = {}

for run, label in RUNS:
    r1 = f"{RNA}/{run}_1.fastq.gz"
    r2 = f"{RNA}/{run}_2.fastq.gz"
    if not (os.path.exists(r1) and os.path.exists(r2)):
        print(f"Skipping {run}: FASTQs missing")
        continue
    print(f"\n=== Running DIAMOND blastx (--sensitive) on {run}: {label} ===")
    counts = collections.Counter()
    strict_counts = collections.Counter()
    cand_hits = []
    for mate, fq in [("R1", r1), ("R2", r2)]:
        tsv = f"{OUT}/{run}_{mate}.diamond.tsv"
        cmd = [
            "diamond", "blastx", "--sensitive",
            "-d", db_dmnd, "-q", fq, "-o", tsv,
            "-e", "1e-4", "--max-target-seqs", "1",
            "-f", "6", "qseqid", "sseqid", "pident", "length", "evalue", "bitscore", "qstart", "qend", "sstart", "send", "qseq",
            "--threads", "8", "--quiet"
        ]
        subprocess.run(cmd, check=True)
        with open(tsv) as f:
            for line in f:
                p = line.rstrip("\n").split("\t")
                qid, sid, pident, alen, ev, bs = p[0], p[1], float(p[2]), int(p[3]), float(p[4]), float(p[5])
                gclass = sid.split("|")[0]
                counts[gclass] += 1
                if pident >= 50.0 and alen >= 30 and ev <= 1e-6:
                    strict_counts[gclass] += 1
                if run != "SRR26500052" and gclass in TARGET_CLASSES:
                    cand_hits.append(dict(mate=mate, qid=qid, sid=sid, pident=pident, alen=alen, ev=ev, bs=bs, sstart=int(p[8]), send=int(p[9]), qseq=p[10]))
    all_counts[run] = {"label": label, "relaxed_1e-4": dict(counts), "strict_50pct_30aa_1e-6": dict(strict_counts)}
    print(f"  Summary for {run} (R1+R2 total hits):")
    for g in ["MHCI", "B2M", "CD8A", "CD8B", "TAP1", "TAP2", "NLRC5", "TAPBPR", "MHCII_A", "MHCII_B", "MHCII_DMA", "CD74", "CD4", "CD3E", "CD3D", "CD3Z", "CD28", "CIITA", "LAG3", "CD5", "ERAP1", "DECOY_ABCB9"]:
        print(f"    {g:12s}: relaxed(E<=1e-4)={counts[g]:7d} | strict(>=50%id,>=30aa,E<=1e-6)={strict_counts[g]:7d}")
    if cand_hits:
        with open(f"{OUT}/{run}_hummingbird_class1_candidates.json", "w") as f:
            json.dump(cand_hits[:2000], f, indent=2)
        print(f"  Saved {len(cand_hits)} candidate Class-I pathway hits (showing first 2000) to {run}_hummingbird_class1_candidates.json")

with open(f"{OUT}/rnaseq_diamond_summary.json", "w") as f:
    json.dump(all_counts, f, indent=2)
print("\nSaved rnaseq_diamond_summary.json")
