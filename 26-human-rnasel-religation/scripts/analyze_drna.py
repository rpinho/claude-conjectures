#!/usr/bin/env python3
"""
Independent audit of Nanopore Direct RNA-seq (PRJNA1269731: WT +2-5A vs WT Control)
for RNase L-dependent mRNA internal deletion / religation junctions.
"""
import collections
import json
import os
import re
import subprocess
import sys

DATA = "./data"
REF_FA = f"{DATA}/canonical_pc.fa"
REF_TSV = f"{DATA}/canonical_pc_cds.tsv"
OUT_JSON = "./results/drna_audit.json"

CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
RNASEL_MOTIFS = {"TT", "TA"}

def load_ref():
    seqs = {}
    cds = {}
    with open(REF_TSV) as fh:
        next(fh)
        for line in fh:
            name, gene, tx_len, cs, ce = line.strip().split("\t")
            cds[name] = (gene, int(tx_len), int(cs), int(ce))
    cur = None
    buf = []
    with open(REF_FA) as fh:
        for line in fh:
            if line.startswith(">"):
                if cur:
                    seqs[cur] = "".join(buf)
                cur = line[1:].strip().split()[0]
                buf = []
            else:
                buf.append(line.strip())
        if cur:
            seqs[cur] = "".join(buf)
    return seqs, cds

def equivalent_placements(seq, d1, d2):
    """Return all (a, b) with b-a == d2-d1 producing the identical spliced sequence."""
    L = len(seq)
    # Slide left while seq[a-1] == seq[b-1]
    a, b = d1, d2
    while a > 2 and seq[a - 1] == seq[b - 1]:
        a -= 1
        b -= 1
    out = [(a, b)]
    # Slide right while seq[a] == seq[b]
    while b < L and seq[a] == seq[b]:
        a += 1
        b += 1
        out.append((a, b))
    return out

def has_motif_pair(seq, placements, motif_set):
    for a, b in placements:
        if a >= 2 and b >= 2 and seq[a-2:a] in motif_set and seq[b-2:b] in motif_set:
            return True, (a, b), (seq[a-2:a], seq[b-2:b])
    return False, placements[0], (seq[placements[0][0]-2:placements[0][0]], seq[placements[0][1]-2:placements[0][1]])

def analyze_sample(fq_path, label, seqs, cds):
    cmd = [
        "minimap2", "-ax", "splice", "-u", "n", "-k", "14", "-G", "5000",
        "--secondary=no", "-t", "8", REF_FA, fq_path
    ]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)

    mapped_reads = 0
    total_cds_dels = 0
    distinct_all_cds = set()
    distinct_rnasel_cds = set()
    distinct_non_rnasel_cds = set()
    distinct_rnasel_tx = set()
    distinct_all_tx = set()
    # Shifted control (+3..+8 nt)
    shifted_rnasel_cds = {sh: set() for sh in range(3, 9)}
    # 16x16 dinucleotide matrix (using canonical left-most placement of each distinct CDS deletion)
    dinuc_pairs_distinct = collections.Counter()
    rnasel_cds_reads = 0
    non_rnasel_cds_reads = 0
    del_lengths_rnasel = []
    frame_rnasel = collections.Counter()
    frame_non_rnasel = collections.Counter()
    gene_counts_rnasel = collections.Counter()
    example_juncs = []

    for line in proc.stdout:
        if line.startswith("@"):
            continue
        cols = line.split("\t")
        flag = int(cols[1])
        if flag & (4 | 256 | 2048 | 16):  # unmapped, secondary, supplementary, reverse strand
            continue
        mapq = int(cols[4])
        if mapq < 20:
            continue
        rname = cols[2]
        if rname not in seqs:
            continue
        mapped_reads += 1
        cigar = cols[5]
        if "D" not in cigar and "N" not in cigar:
            continue

        pos = int(cols[3]) - 1  # 0-based
        ops = [(int(n), op) for n, op in CIGAR_RE.findall(cigar)]
        # Track aligned match bases before and after each D/N
        ref_pos = pos
        aligned_before = 0
        total_aligned = sum(n for n, op in ops if op in ("M", "=", "X"))

        seq = seqs[rname]
        gene, tx_len, cs, ce = cds[rname]

        for n, op in ops:
            if op in ("M", "=", "X"):
                ref_pos += n
                aligned_before += n
            elif op in ("D", "N"):
                d1 = ref_pos
                d2 = ref_pos + n
                aligned_after = total_aligned - aligned_before
                ref_pos = d2
                if n >= 15 and n <= 4000 and aligned_before >= 25 and aligned_after >= 25:
                    if d1 >= 10 and d2 <= tx_len - 10:
                        pl = equivalent_placements(seq, d1, d2)
                        canon_key = (rname, pl[0][0], pl[0][1])
                        is_rl, chosen, (m1, m2) = has_motif_pair(seq, pl, RNASEL_MOTIFS)
                        distinct_all_tx.add(canon_key)
                        if is_rl:
                            distinct_rnasel_tx.add(canon_key)
                        in_cds = (d1 >= cs and d2 <= ce)
                        if in_cds:
                            total_cds_dels += 1
                            is_new = canon_key not in distinct_all_cds
                            distinct_all_cds.add(canon_key)
                            if is_rl:
                                rnasel_cds_reads += 1
                                if canon_key not in distinct_rnasel_cds:
                                    distinct_rnasel_cds.add(canon_key)
                                    del_lengths_rnasel.append(n)
                                    frame_rnasel[n % 3] += 1
                                    gene_counts_rnasel[gene] += 1
                                    if len(example_juncs) < 20:
                                        example_juncs.append({
                                            "gene": gene, "d1": chosen[0], "d2": chosen[1],
                                            "del_len": n, "m5": m1, "m3": m2,
                                            "left_ctx": seq[chosen[0]-10:chosen[0]],
                                            "del_end_ctx": seq[chosen[1]-6:chosen[1]],
                                            "right_ctx": seq[chosen[1]:chosen[1]+10]
                                        })
                            else:
                                non_rnasel_cds_reads += 1
                                if canon_key not in distinct_non_rnasel_cds:
                                    distinct_non_rnasel_cds.add(canon_key)
                                    frame_non_rnasel[n % 3] += 1
                            if is_new:
                                # Record left-most dinucleotide pair for unbiased 256-cell test
                                a0, b0 = pl[0]
                                dinuc_pairs_distinct[f"{seq[a0-2:a0]}_{seq[b0-2:b0]}"] += 1
                                # Shifted controls
                                for sh in range(3, 9):
                                    pl_sh = [(a + sh, b + sh) for a, b in pl if b + sh <= tx_len]
                                    if pl_sh:
                                        ok_sh, _, _ = has_motif_pair(seq, pl_sh, RNASEL_MOTIFS)
                                        if ok_sh:
                                            shifted_rnasel_cds[sh].add(canon_key)
            elif op in ("I", "S", "H", "P"):
                pass

    proc.wait()
    shifted_mean = sum(len(v) for v in shifted_rnasel_cds.values()) / len(shifted_rnasel_cds)
    # Count exact 4 RNase L pairs in left-aligned 256-cell matrix
    rl_4_exact = sum(dinuc_pairs_distinct[f"{x}_{y}"] for x in ("TT", "TA") for y in ("TT", "TA"))
    top10_pairs = dinuc_pairs_distinct.most_common(10)

    res = {
        "label": label,
        "fastq": os.path.basename(fq_path),
        "mapped_fwd_mapq20_reads": mapped_reads,
        "distinct_all_tx_dels": len(distinct_all_tx),
        "distinct_rnasel_tx_dels": len(distinct_rnasel_tx),
        "distinct_all_cds_dels": len(distinct_all_cds),
        "distinct_rnasel_cds_dels": len(distinct_rnasel_cds),
        "distinct_non_rnasel_cds_dels": len(distinct_non_rnasel_cds),
        "rnasel_cds_fraction": round(len(distinct_rnasel_cds) / max(1, len(distinct_all_cds)), 4),
        "shifted_3to8_rnasel_cds_mean": round(shifted_mean, 2),
        "excess_rnasel_cds_over_shifted": round(len(distinct_rnasel_cds) - shifted_mean, 2),
        "rnasel_cds_per_1M_mapped": round(1e6 * len(distinct_rnasel_cds) / max(1, mapped_reads), 2),
        "rnasel_cds_reads": rnasel_cds_reads,
        "non_rnasel_cds_reads": non_rnasel_cds_reads,
        "left_aligned_4_rl_pairs": rl_4_exact,
        "left_aligned_top10_dinuc_pairs": top10_pairs,
        "frame_rnasel": dict(frame_rnasel),
        "frame_non_rnasel": dict(frame_non_rnasel),
        "distinct_genes_rnasel_cds": len(gene_counts_rnasel),
        "top_genes_rnasel_cds": gene_counts_rnasel.most_common(15),
        "median_del_len_rnasel": sorted(del_lengths_rnasel)[len(del_lengths_rnasel)//2] if del_lengths_rnasel else None,
        "example_juncs": example_juncs[:10],
    }
    return res

def main():
    seqs, cds = load_ref()
    print(f"Loaded {len(seqs)} canonical transcripts.", flush=True)
    samples = [
        ("WT_25A_dRNA", f"{DATA}/SRR33793356_dRNA_WT_25A.600k.fq.gz"),
        ("WT_Ctrl_dRNA", f"{DATA}/SRR33793357_dRNA_WT_Ctrl.600k.fq.gz"),
    ]
    out = {}
    for label, path in samples:
        print(f"Analyzing {label} ({path})...", flush=True)
        out[label] = analyze_sample(path, label, seqs, cds)
        print(json.dumps({k: v for k, v in out[label].items() if k != "example_juncs"}, indent=2), flush=True)

    with open(OUT_JSON, "w") as fh:
        json.dump(out, fh, indent=2)
    print(f"Saved {OUT_JSON}")

if __name__ == "__main__":
    main()
