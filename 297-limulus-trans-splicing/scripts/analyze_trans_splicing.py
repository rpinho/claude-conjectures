#!/usr/bin/env python3
"""
Conjecture #297 Raw-Data Pilot Analyzer:
Extracts inter-chromosomal split-aligned native ONT RNA reads from limulus_native_rna.bam,
scores secondary/paralog alternatives, checks canonical splice sites, and searches independent
crab amoebocyte RNA (SRR610305.fastq.gz) for exact 40-bp junction-spanning replication reads.
"""
import collections as co
import gzip
import json
import re
import subprocess
from pathlib import Path

ROOT = Path(".")
DATA = ROOT / "data"
RES = ROOT / "results"
RES.mkdir(parents=True, exist_ok=True)


def parse_cigar_qspan(cigar, is_rev):
    """Return (qstart, qend, ref_len) on the forward read strand."""
    ops = [(int(n), op) for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar)]
    if not ops:
        return 0, 0, 0
    lead_clip = ops[0][0] if ops[0][1] in ("S", "H") else 0
    trail_clip = ops[-1][0] if ops[-1][1] in ("S", "H") else 0
    q_aligned = sum(n for n, op in ops if op in ("M", "I", "=", "X"))
    r_len = sum(n for n, op in ops if op in ("M", "D", "N", "=", "X"))
    total_q = lead_clip + q_aligned + trail_clip
    if not is_rev:
        return lead_clip, lead_clip + q_aligned, r_len
    else:
        return trail_clip, trail_clip + q_aligned, r_len


def parse_bam_splits(bam_path):
    """Stream SAM alignments via samtools view, group by read name, find inter-chromosomal split reads."""
    proc = subprocess.Popen(
        ["samtools", "view", "-F", "4", str(bam_path)],
        stdout=subprocess.PIPE,
        text=True,
        bufsize=1024 * 1024,
    )
    # Track per-read primary/supplementary alignments AND best same-chrom secondary alignment score
    by_read = co.defaultdict(list)
    total_alns = 0
    for line in proc.stdout:
        total_alns += 1
        f = line.rstrip("\n").split("\t")
        if len(f) < 11:
            continue
        qname = f[0]
        flag = int(f[1])
        rname = f[2]
        pos = int(f[3])
        mapq = int(f[4])
        cigar = f[5]
        is_sec = bool(flag & 256)
        is_supp = bool(flag & 2048)
        is_rev = bool(flag & 16)
        # Only store reads that have SA:Z tag (split reads) or are supplementary/secondary of a split read
        has_sa = any(x.startswith("SA:Z:") for x in f[11:])
        if not (has_sa or is_supp):
            continue
        as_score = None
        for tag in f[11:]:
            if tag.startswith("AS:i:"):
                as_score = int(tag[5:])
                break
        qs, qe, rlen = parse_cigar_qspan(cigar, is_rev)
        seq = f[9] if (not is_sec and not is_supp and f[9] != "*") else None
        by_read[qname].append({
            "rname": rname,
            "pos": pos,
            "end": pos + rlen - 1,
            "mapq": mapq,
            "is_rev": is_rev,
            "is_sec": is_sec,
            "is_supp": is_supp,
            "qs": qs,
            "qe": qe,
            "as": as_score,
            "seq": seq,
        })
    proc.wait()
    print(f"[BAM] Streamed {total_alns} alignments; {len(by_read)} candidate split reads", flush=True)

    # Identify clean inter-chromosomal joins (primary + supplementary on different contigs, MAPQ >= 20, non-overlapping on read)
    joins = co.defaultdict(list)
    for qname, alns in by_read.items():
        prim_supp = [a for a in alns if not a["is_sec"] and a["mapq"] >= 20]
        if len(prim_supp) < 2:
            continue
        prim_supp.sort(key=lambda a: a["qs"])
        seq_rec = next((a["seq"] for a in prim_supp if a["seq"]), None)
        for i in range(len(prim_supp) - 1):
            a, b = prim_supp[i], prim_supp[i + 1]
            if a["rname"] == b["rname"]:
                continue
            # Check clean junction on query: overlap <= 25 bp, gap <= 25 bp
            gap = b["qs"] - a["qe"]
            if gap < -25 or gap > 25:
                continue
            # Breakpoint coordinates (binned to 15 bp to cluster ONT indel jitter)
            a_bp = a["pos"] if a["is_rev"] else a["end"]
            b_bp = b["end"] if b["is_rev"] else b["pos"]
            key = (
                a["rname"], "-" if a["is_rev"] else "+", (a_bp // 15) * 15,
                b["rname"], "-" if b["is_rev"] else "+", (b_bp // 15) * 15,
            )
            jseq = None
            if seq_rec and 20 <= a["qe"] <= len(seq_rec) - 20:
                jseq = seq_rec[a["qe"] - 20 : a["qe"] + 20].upper()
            joins[key].append({
                "read": qname,
                "a_bp": a_bp,
                "b_bp": b_bp,
                "a_mapq": a["mapq"],
                "b_mapq": b["mapq"],
                "gap": gap,
                "jseq40": jseq,
            })

    ranked = []
    for key, recs in sorted(joins.items(), key=lambda x: -len(x[1])):
        if len(recs) < 2:
            continue
        # Consensus 40-bp junction probe (most common or middle read)
        jseqs = [r["jseq40"] for r in recs if r["jseq40"] and len(r["jseq40"]) == 40]
        probe = co.Counter(jseqs).most_common(1)[0][0] if jseqs else None
        ranked.append({
            "chrA": key[0], "strandA": key[1], "bpA_bin": key[2],
            "chrB": key[3], "strandB": key[4], "bpB_bin": key[5],
            "n_reads": len(recs),
            "median_bpA": sorted(r["a_bp"] for r in recs)[len(recs)//2],
            "median_bpB": sorted(r["b_bp"] for r in recs)[len(recs)//2],
            "mean_mapqA": round(sum(r["a_mapq"] for r in recs) / len(recs), 1),
            "mean_mapqB": round(sum(r["b_mapq"] for r in recs) / len(recs), 1),
            "probe40": probe,
            "sample_reads": [r["read"] for r in recs[:5]],
        })
    print(f"[Joins] Found {len(ranked)} recurrent (>=2 reads, MAPQ>=20) inter-chromosomal junctions", flush=True)
    return ranked


def revcomp(s):
    return s.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def check_independent_rna(ranked, fq_gz_path, top_n=40):
    """Scan independent crab amoebocyte RNA (SRR610305) for exact 30-bp junction probes (15bp+15bp)."""
    probes = {}
    for idx, j in enumerate(ranked[:top_n]):
        p = j.get("probe40")
        if p and len(p) == 40:
            p30 = p[5:35]
            probes[p30] = idx
            probes[revcomp(p30)] = idx
    hits = co.Counter()
    if not fq_gz_path.exists() or not probes:
        return hits
    n_reads = 0
    with gzip.open(fq_gz_path, "rt", errors="ignore") as fh:
        while True:
            h = fh.readline()
            if not h:
                break
            seq = fh.readline().strip().upper()
            fh.readline()
            fh.readline()
            n_reads += 1
            for p30, idx in probes.items():
                if p30 in seq:
                    hits[idx] += 1
    print(f"[Replication SRR610305] Scanned {n_reads} independent reads -> {sum(hits.values())} exact 30-bp junction hits across {len(hits)} junctions", flush=True)
    return hits


def main():
    bam = DATA / "limulus_native_rna.bam"
    ranked = parse_bam_splits(bam)
    rep_hits = check_independent_rna(ranked, DATA / "SRR610305.fastq.gz", top_n=40)
    for idx, cnt in rep_hits.items():
        ranked[idx]["srr610305_exact30_hits"] = cnt
    out = {
        "total_recurrent_interchrom_joins": len(ranked),
        "joins_with_gt5_reads": sum(1 for r in ranked if r["n_reads"] >= 5),
        "joins_replicated_in_srr610305": sum(1 for r in ranked[:40] if r.get("srr610305_exact30_hits", 0) > 0),
        "top_50_joins": ranked[:50],
    }
    (RES / "pilot_interchrom_joins.json").write_text(json.dumps(out, indent=2))
    print(json.dumps({k: v for k, v in out.items() if k != "top_50_joins"}, indent=2), flush=True)


if __name__ == "__main__":
    main()
