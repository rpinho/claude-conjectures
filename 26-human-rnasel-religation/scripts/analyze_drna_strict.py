#!/usr/bin/env python3
"""
Splice-filtered Nanopore Direct RNA-seq audit (PRJNA1269731: WT +2-5A vs WT Control).
First excludes any read that aligns WITHOUT a >=15nt internal deletion to ANY annotated
GENCODE v44 transcript isoform (removing alternative splicing confounders), then tests
unannotated CDS internal deletions for RNase L UU/UA cleavage motifs.
"""
import collections
import json
import os
import re
import subprocess

DATA = "./data"
ALL_GENCODE = f"{DATA}/gencode.v44.pc_transcripts.fa.gz"
REF_FA = f"{DATA}/canonical_pc.fa"
REF_TSV = f"{DATA}/canonical_pc_cds.tsv"
OUT_JSON = "./results/drna_strict_audit.json"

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
    L = len(seq)
    a, b = d1, d2
    while a > 2 and seq[a - 1] == seq[b - 1]:
        a -= 1
        b -= 1
    out = [(a, b)]
    while b < L and seq[a] == seq[b]:
        a += 1
        b += 1
        out.append((a, b))
    return out

def has_motif_pair(seq, placements, motif_set):
    for a, b in placements:
        if a >= 2 and b >= 2 and seq[a-2:a] in motif_set and seq[b-2:b] in motif_set:
            return True, (a, b), (seq[a-2:a], seq[b-2:b])
    a0, b0 = placements[0]
    return False, (a0, b0), (seq[a0-2:a0], seq[b0-2:b0])

def get_colinear_isoform_reads(fq_path):
    """Return set of read IDs that align cleanly (no >=15nt D/N) to ANY annotated GENCODE v44 isoform."""
    cmd = [
        "minimap2", "-ax", "map-ont", "-k", "14", "--secondary=no", "-t", "8",
        ALL_GENCODE, fq_path
    ]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    clean_reads = set()
    for line in proc.stdout:
        if line.startswith("@"):
            continue
        cols = line.split("\t")
        flag = int(cols[1])
        if flag & (4 | 16 | 256 | 2048):
            continue
        ops = [(int(n), op) for n, op in CIGAR_RE.findall(cols[5])]
        max_del = max((n for n, op in ops if op in ("D", "N")), default=0)
        if max_del < 15:
            clean_reads.add(cols[0])
    proc.wait()
    return clean_reads

def analyze_sample(fq_path, label, seqs, cds):
    clean_isoform_reads = get_colinear_isoform_reads(fq_path)
    cmd = [
        "minimap2", "-ax", "splice", "-u", "n", "-k", "14", "-G", "5000",
        "--secondary=no", "-t", "8", REF_FA, fq_path
    ]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)

    mapped_reads = 0
    distinct_all_cds = set()
    distinct_rnasel_cds = set()
    distinct_non_rnasel_cds = set()
    distinct_all_tx = set()
    distinct_rnasel_tx = set()
    shifted_rnasel_cds = {sh: set() for sh in range(3, 9)}
    dinuc_pairs_cds = collections.Counter()
    rnasel_cds_reads = 0
    frame_rnasel = collections.Counter()
    frame_non_rnasel = collections.Counter()
    genes_rnasel = collections.Counter()

    for line in proc.stdout:
        if line.startswith("@"):
            continue
        cols = line.split("\t")
        flag = int(cols[1])
        if flag & (4 | 16 | 256 | 2048):
            continue
        if int(cols[4]) < 20:
            continue
        rname = cols[2]
        if rname not in seqs:
            continue
        mapped_reads += 1
        if cols[0] in clean_isoform_reads:
            continue
        cigar = cols[5]
        if "D" not in cigar and "N" not in cigar:
            continue

        pos = int(cols[3]) - 1
        ops = [(int(n), op) for n, op in CIGAR_RE.findall(cigar)]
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
                if 15 <= n <= 4000 and aligned_before >= 25 and aligned_after >= 25 and d1 >= 10 and d2 <= tx_len - 10:
                    pl = equivalent_placements(seq, d1, d2)
                    canon_key = (rname, pl[0][0], pl[0][1])
                    is_rl, _, _ = has_motif_pair(seq, pl, RNASEL_MOTIFS)
                    distinct_all_tx.add(canon_key)
                    if is_rl:
                        distinct_rnasel_tx.add(canon_key)
                    if d1 >= cs and d2 <= ce:
                        is_new = canon_key not in distinct_all_cds
                        distinct_all_cds.add(canon_key)
                        if is_rl:
                            rnasel_cds_reads += 1
                            if canon_key not in distinct_rnasel_cds:
                                distinct_rnasel_cds.add(canon_key)
                                frame_rnasel[n % 3] += 1
                                genes_rnasel[gene] += 1
                        else:
                            if canon_key not in distinct_non_rnasel_cds:
                                distinct_non_rnasel_cds.add(canon_key)
                                frame_non_rnasel[n % 3] += 1
                        if is_new:
                            a0, b0 = pl[0]
                            dinuc_pairs_cds[f"{seq[a0-2:a0]}_{seq[b0-2:b0]}"] += 1
                            for sh in range(3, 9):
                                pl_sh = [(a + sh, b + sh) for a, b in pl if b + sh <= tx_len]
                                if pl_sh:
                                    ok_sh, _, _ = has_motif_pair(seq, pl_sh, RNASEL_MOTIFS)
                                    if ok_sh:
                                        shifted_rnasel_cds[sh].add(canon_key)
    proc.wait()
    sh_mean = sum(len(v) for v in shifted_rnasel_cds.values()) / 6.0
    rl_4_exact = sum(dinuc_pairs_cds[f"{x}_{y}"] for x in ("TT", "TA") for y in ("TT", "TA"))

    return {
        "label": label,
        "mapped_reads": mapped_reads,
        "isoform_colinear_excluded": len(clean_isoform_reads),
        "unannotated_all_tx_dels": len(distinct_all_tx),
        "unannotated_rnasel_tx_dels": len(distinct_rnasel_tx),
        "unannotated_all_cds_dels": len(distinct_all_cds),
        "unannotated_rnasel_cds_dels": len(distinct_rnasel_cds),
        "rnasel_cds_fraction": round(len(distinct_rnasel_cds) / max(1, len(distinct_all_cds)), 4),
        "shifted_3to8_rnasel_cds_mean": round(sh_mean, 2),
        "excess_rnasel_cds_over_shifted": round(len(distinct_rnasel_cds) - sh_mean, 2),
        "rnasel_cds_per_1M_mapped": round(1e6 * len(distinct_rnasel_cds) / max(1, mapped_reads), 2),
        "rnasel_cds_reads": rnasel_cds_reads,
        "left_aligned_4_rl_pairs": rl_4_exact,
        "left_aligned_top10_dinuc_pairs": dinuc_pairs_cds.most_common(10),
        "frame_rnasel": dict(frame_rnasel),
        "frame_non_rnasel": dict(frame_non_rnasel),
        "distinct_genes_rnasel_cds": len(genes_rnasel),
        "top_genes": genes_rnasel.most_common(10),
    }

def main():
    seqs, cds = load_ref()
    out = {}
    for label, path in [
        ("WT_25A_dRNA", f"{DATA}/SRR33793356_dRNA_WT_25A.600k.fq.gz"),
        ("WT_Ctrl_dRNA", f"{DATA}/SRR33793357_dRNA_WT_Ctrl.600k.fq.gz"),
    ]:
        print(f"Running splice-filtered dRNA audit on {label}...", flush=True)
        out[label] = analyze_sample(path, label, seqs, cds)
        print(json.dumps(out[label], indent=2), flush=True)
    with open(OUT_JSON, "w") as fh:
        json.dump(out, fh, indent=2)

if __name__ == "__main__":
    main()
