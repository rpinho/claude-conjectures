#!/usr/bin/env python3
"""
Independent audit of Bulk RNA-seq WT vs RNase L KO (PRJNA510831, Burke et al. 2019)
using an exact k-mer split-read deletion detector after excluding reads colinear to ANY
annotated GENCODE v44 protein-coding isoform (eliminating alternative-splicing confounders).
"""
import collections
import gzip
import json
import os
import subprocess

DATA = "./data"
ALL_GENCODE = f"{DATA}/gencode.v44.pc_transcripts.fa.gz"
REF_FA = f"{DATA}/canonical_pc.fa"
REF_TSV = f"{DATA}/canonical_pc_cds.tsv"
OUT_JSON = "./results/rnaseq_audit.json"

RNASEL_MOTIFS = {"TT", "TA"}
COMP = str.maketrans("ACGTN", "TGCAN")

def revcomp(s):
    return s.translate(COMP)[::-1]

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

def build_top_panel(seqs, cds, fq_paths):
    """Identify the top 500 expressed canonical transcripts using 500k reads from WT+KO."""
    counts = collections.Counter()
    for fq in fq_paths[:2]:
        cmd = f"gzcat {fq} | head -n 1000000 | minimap2 -ax sr --secondary=no -t 8 {REF_FA} - 2>/dev/null"
        p = subprocess.Popen(cmd, shell=True, stdout=subprocess.PIPE, text=True)
        for line in p.stdout:
            if line.startswith("@"):
                continue
            cols = line.split("\t")
            if int(cols[1]) & (4 | 256 | 2048):
                continue
            counts[cols[2]] += 1
        p.wait()
    top_txs = [tx for tx, _ in counts.most_common(500) if tx in seqs]
    return top_txs

def analyze_sample(fq_path, label, seqs, cds, top_txs, kmer_idx, tx_list):
    print(f"[{label}] Step 1: Filtering out reads colinear to any GENCODE v44 isoform...", flush=True)
    # Run minimap2 -ax sr against ALL GENCODE v44 protein-coding transcripts
    # Keep only reads that are unmapped OR soft-clipped >= 15 nt (split reads cannot map full-length colinearly!)
    cmd = [
        "minimap2", "-ax", "sr", "--secondary=no", "-t", "8",
        ALL_GENCODE, fq_path
    ]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)

    total_reads = 0
    colinear_mapped = 0
    candidate_reads = collections.Counter()  # seq -> count (deduplicate for blazing speed)
    import re
    S_RE = re.compile(r"(\d+)S")

    for line in proc.stdout:
        if line.startswith("@"):
            continue
        cols = line.split("\t")
        flag = int(cols[1])
        if flag & (256 | 2048):
            continue
        total_reads += 1
        seq = cols[9]
        if "N" in seq or len(seq) < 60:
            continue
        if flag & 4:
            # Unmapped -> candidate split read
            candidate_reads[seq] += 1
        else:
            cigar = cols[5]
            max_s = max((int(x) for x in S_RE.findall(cigar)), default=0)
            if max_s >= 18:
                # Soft-clipped >= 18 nt -> candidate split read (revert to original orientation if rev)
                orig = revcomp(seq) if (flag & 16) else seq
                candidate_reads[orig] += 1
            else:
                colinear_mapped += 1
    proc.wait()

    print(f"[{label}] total={total_reads:,}, colinear_mapped={colinear_mapped:,}, unique_candidates={len(candidate_reads):,}", flush=True)

    K = 15
    distinct_all_tx = set()
    distinct_rnasel_tx = set()
    distinct_all_cds = set()
    distinct_rnasel_cds = set()
    distinct_non_rnasel_cds = set()
    shifted_rnasel_tx = {sh: set() for sh in range(3, 9)}
    shifted_rnasel_cds = {sh: set() for sh in range(3, 9)}
    dinuc_pairs_tx = collections.Counter()
    rnasel_tx_reads = 0
    non_rnasel_tx_reads = 0
    rnasel_cds_reads = 0
    gene_counts = collections.Counter()
    del_lengths = []
    examples = []

    for raw_s, rcnt in candidate_reads.items():
        L = len(raw_s)
        found = None
        for orient_s in (raw_s, revcomp(raw_s)):
            pref = orient_s[:K]
            suff = orient_s[-K:]
            hits_l = kmer_idx.get(pref)
            if not hits_l:
                continue
            hits_r = kmer_idx.get(suff)
            if not hits_r:
                continue
            r_by_tid = {}
            for tid, pr in hits_r:
                r_by_tid.setdefault(tid, []).append(pr)
            matches = []
            for tid, pl in hits_l:
                prs = r_by_tid.get(tid)
                if not prs:
                    continue
                rname, gene, tseq, cs, ce = tx_list[tid]
                for pr in prs:
                    del_len = pr - pl - L + K
                    if del_len < 15 or del_len > 3000:
                        continue
                    ml = K
                    while ml < L and pl + ml < len(tseq) and tseq[pl + ml] == orient_s[ml]:
                        ml += 1
                    mr = K
                    while mr < L and pr - (mr - K) - 1 >= 0 and tseq[pr - (mr - K) - 1] == orient_s[L - mr - 1]:
                        mr += 1
                    if ml + mr >= L:
                        j = max(18, L - mr)
                        if j <= ml and L - j >= 18:
                            d1 = pl + j
                            d2 = d1 + del_len
                            if d1 >= 10 and d2 <= len(tseq) - 10:
                                matches.append((tid, d1, d2, del_len))
            if len(matches) == 1:
                found = matches[0]
                break
        if not found:
            continue

        tid, d1, d2, del_len = found
        rname, gene, tseq, cs, ce = tx_list[tid]
        pls = equivalent_placements(tseq, d1, d2)
        canon_key = (rname, pls[0][0], pls[0][1])
        is_rl, chosen, (m1, m2) = has_motif_pair(tseq, pls, RNASEL_MOTIFS)

        is_new_tx = canon_key not in distinct_all_tx
        distinct_all_tx.add(canon_key)
        if is_rl:
            rnasel_tx_reads += rcnt
            distinct_rnasel_tx.add(canon_key)
        else:
            non_rnasel_tx_reads += rcnt

        if is_new_tx:
            a0, b0 = pls[0]
            dinuc_pairs_tx[f"{tseq[a0-2:a0]}_{tseq[b0-2:b0]}"] += 1
            for sh in range(3, 9):
                pl_sh = [(a + sh, b + sh) for a, b in pls if b + sh <= len(tseq)]
                if pl_sh:
                    ok_sh, _, _ = has_motif_pair(tseq, pl_sh, RNASEL_MOTIFS)
                    if ok_sh:
                        shifted_rnasel_tx[sh].add(canon_key)

        in_cds = (d1 >= cs and d2 <= ce)
        if in_cds:
            is_new_cds = canon_key not in distinct_all_cds
            distinct_all_cds.add(canon_key)
            if is_rl:
                rnasel_cds_reads += rcnt
                if canon_key not in distinct_rnasel_cds:
                    distinct_rnasel_cds.add(canon_key)
                    gene_counts[gene] += 1
                    del_lengths.append(del_len)
                    if len(examples) < 15:
                        examples.append({
                            "gene": gene, "d1": chosen[0], "d2": chosen[1],
                            "del_len": del_len, "m5": m1, "m3": m2, "reads": rcnt
                        })
            else:
                distinct_non_rnasel_cds.add(canon_key)
            if is_new_cds:
                for sh in range(3, 9):
                    pl_sh = [(a + sh, b + sh) for a, b in pls if b + sh <= len(tseq)]
                    if pl_sh:
                        ok_sh, _, _ = has_motif_pair(tseq, pl_sh, RNASEL_MOTIFS)
                        if ok_sh:
                            shifted_rnasel_cds[sh].add(canon_key)

    sh_tx = sum(len(v) for v in shifted_rnasel_tx.values()) / 6.0
    sh_cds = sum(len(v) for v in shifted_rnasel_cds.values()) / 6.0
    rl_4_exact = sum(dinuc_pairs_tx[f"{x}_{y}"] for x in ("TT", "TA") for y in ("TT", "TA"))

    return {
        "label": label,
        "fastq": os.path.basename(fq_path),
        "total_reads": total_reads,
        "colinear_mapped_reads": colinear_mapped,
        "distinct_all_tx_dels": len(distinct_all_tx),
        "distinct_rnasel_tx_dels": len(distinct_rnasel_tx),
        "rnasel_tx_fraction": round(len(distinct_rnasel_tx) / max(1, len(distinct_all_tx)), 4),
        "shifted_3to8_rnasel_tx_mean": round(sh_tx, 2),
        "excess_rnasel_tx": round(len(distinct_rnasel_tx) - sh_tx, 2),
        "excess_rnasel_tx_per_1M_mapped": round(1e6 * (len(distinct_rnasel_tx) - sh_tx) / max(1, colinear_mapped), 2),
        "distinct_all_cds_dels": len(distinct_all_cds),
        "distinct_rnasel_cds_dels": len(distinct_rnasel_cds),
        "distinct_non_rnasel_cds_dels": len(distinct_non_rnasel_cds),
        "rnasel_cds_fraction": round(len(distinct_rnasel_cds) / max(1, len(distinct_all_cds)), 4),
        "shifted_3to8_rnasel_cds_mean": round(sh_cds, 2),
        "excess_rnasel_cds": round(len(distinct_rnasel_cds) - sh_cds, 2),
        "excess_rnasel_cds_per_1M_mapped": round(1e6 * (len(distinct_rnasel_cds) - sh_cds) / max(1, colinear_mapped), 2),
        "rnasel_tx_reads": rnasel_tx_reads,
        "non_rnasel_tx_reads": non_rnasel_tx_reads,
        "rnasel_cds_reads": rnasel_cds_reads,
        "left_aligned_4_rl_pairs": rl_4_exact,
        "left_aligned_top10_dinuc_pairs": dinuc_pairs_tx.most_common(10),
        "distinct_genes_rnasel_cds": len(gene_counts),
        "top_genes_rnasel_cds": gene_counts.most_common(10),
        "median_del_len_rnasel": sorted(del_lengths)[len(del_lengths)//2] if del_lengths else None,
        "examples": examples[:10],
    }

def main():
    seqs, cds = load_ref()
    samples = [
        ("WT_pIC_rep1", f"{DATA}/SRR8356477_WT_pIC_1.8M.fq.gz"),
        ("WT_pIC_rep2", f"{DATA}/SRR8356478_WT_pIC_2.8M.fq.gz"),
        ("KO_pIC_rep1", f"{DATA}/SRR8356471_KO_pIC_1.8M.fq.gz"),
        ("KO_pIC_rep2", f"{DATA}/SRR8356472_KO_pIC_2.8M.fq.gz"),
    ]
    print("Selecting top 500 expressed canonical transcripts...", flush=True)
    top_txs = build_top_panel(seqs, cds, [p for _, p in samples])
    K = 15
    kmer_idx = collections.defaultdict(list)
    tx_list = []
    for tid, rname in enumerate(top_txs):
        tseq = seqs[rname]
        gene, tx_len, cs, ce = cds[rname]
        tx_list.append((rname, gene, tseq, cs, ce))
        for p in range(0, tx_len - K + 1):
            kmer_idx[tseq[p:p+K]].append((tid, p))
    print(f"Indexed {len(tx_list)} top expressed mRNAs ({len(kmer_idx):,} 15-mers).", flush=True)

    out = {}
    for label, path in samples:
        out[label] = analyze_sample(path, label, seqs, cds, top_txs, kmer_idx, tx_list)
        print(json.dumps({k: v for k, v in out[label].items() if k != "examples"}, indent=2), flush=True)

    with open(OUT_JSON, "w") as fh:
        json.dump(out, fh, indent=2)
    print(f"Saved {OUT_JSON}")

if __name__ == "__main__":
    main()
