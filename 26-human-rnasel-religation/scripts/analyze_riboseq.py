#!/usr/bin/env python3
"""
Independent audit of Ribosome Profiling (PRJNA1021597, Karasik et al. 2024)
for RNase L-dependent junction-spanning footprints and A-site stop-codon pausing.
Tests BOTH UU/UA junctions AND non-UU/UA control junctions across WT (+2-5A, +polyIC, Ctrl) and RNase L KO (+polyIC).
"""
import collections
import gzip
import json
import math
import os
import re
import subprocess

DATA = "./data"
ALL_GENCODE = f"{DATA}/gencode.v44.pc_transcripts.fa.gz"
REF_FA = f"{DATA}/canonical_pc.fa"
REF_TSV = f"{DATA}/canonical_pc_cds.tsv"
OUT_JSON = "./results/riboseq_strict_audit.json"

STOPS = {"TAA", "TAG", "TGA"}
RNASEL_MOTIFS = {"TT", "TA"}

def fisher_exact_one_sided(a, b, c, d):
    """One-sided Fisher's exact test p-value for enrichment of a/(a+b) > c/(c+d)."""
    n = a + b + c + d
    r1 = a + b
    c1 = a + c
    if n == 0 or r1 == 0 or c1 == 0:
        return 1.0
    def hypergeom(k):
        return (
            math.comb(c1, k) * math.comb(n - c1, r1 - k)
        ) / math.comb(n, r1)
    lo = max(0, r1 + c1 - n)
    hi = min(r1, c1)
    p = sum(hypergeom(k) for k in range(a, hi + 1))
    return min(1.0, p)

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

def analyze_sample(fq_path, label, seqs, cds):
    print(f"[{label}] Step 1: Reading & UMI-trimming (5p:2nt, 3p:5nt)...", flush=True)
    # Trim 2nt 5' UMI and 5nt 3' UMI -> keep 27..32 nt footprints with no N
    uniq_counts = collections.Counter()
    total_reads = 0
    kept_reads = 0
    with gzip.open(fq_path, "rt") as fh:
        while True:
            h = fh.readline()
            if not h:
                break
            s = fh.readline().strip()
            fh.readline()
            fh.readline()
            total_reads += 1
            if len(s) >= 34 and len(s) <= 39:
                trimmed = s[2:-5]
                if "N" not in trimmed and 27 <= len(trimmed) <= 32:
                    uniq_counts[trimmed] += 1
                    kept_reads += 1

    print(f"[{label}] Total={total_reads:,}, kept(27-32nt)={kept_reads:,}, unique={len(uniq_counts):,}", flush=True)

    # Step 2: Colinear alignment via minimap2 to filter out colinear footprints and rank top 1,000 expressed CDSs
    tmp_fa = f"{DATA}/tmp_{label}_uniq.fa"
    with open(tmp_fa, "w") as out:
        for i, seq in enumerate(uniq_counts.keys()):
            out.write(f">{i}\n{seq}\n")
    idx_to_seq = list(uniq_counts.keys())

    # Step 2a: Exclude any footprint aligning colinearly to ANY annotated GENCODE v44 isoform
    cmd_all = [
        "minimap2", "-ax", "sr", "-k", "11", "-w", "3",
        "--secondary=no", "-t", "8", ALL_GENCODE, tmp_fa
    ]
    proc_all = subprocess.Popen(cmd_all, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    colinear_idx = set()
    for line in proc_all.stdout:
        if line.startswith("@"):
            continue
        cols = line.split("\t")
        flag = int(cols[1])
        if flag & (4 | 256 | 2048):
            continue
        cigar = cols[5]
        if "D" not in cigar and "N" not in cigar:
            colinear_idx.add(int(cols[0]))
    proc_all.wait()

    # Step 2b: Rank top 1,000 expressed canonical CDSs
    cmd = [
        "minimap2", "-ax", "sr", "-k", "11", "-w", "3",
        "--secondary=no", "-t", "8", REF_FA, tmp_fa
    ]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)

    tx_cds_reads = collections.Counter()
    colinear_cds_reads = 0
    for line in proc.stdout:
        if line.startswith("@"):
            continue
        cols = line.split("\t")
        flag = int(cols[1])
        if flag & (4 | 256 | 2048):
            continue
        qidx = int(cols[0])
        cigar = cols[5]
        if "D" not in cigar and "N" not in cigar:
            colinear_idx.add(qidx)
            if not (flag & 16):
                rname = cols[2]
                if rname in cds:
                    pos = int(cols[3]) - 1
                    _, _, cs, ce = cds[rname]
                    if cs <= pos < ce:
                        cnt = uniq_counts[idx_to_seq[qidx]]
                        tx_cds_reads[rname] += cnt
                        colinear_cds_reads += cnt
    proc.wait()
    os.remove(tmp_fa)

    # Build 11-mer index of top 1,000 translated CDSs (with 30nt flank around CDS)
    top_txs = [tx for tx, _ in tx_cds_reads.most_common(1000)]
    print(f"[{label}] Colinear unique={len(colinear_idx):,}, colinear CDS reads={colinear_cds_reads:,}, indexing top {len(top_txs)} CDSs...", flush=True)

    K = 11
    kmer_idx = collections.defaultdict(list)
    tx_list = []
    for tid, rname in enumerate(top_txs):
        seq = seqs[rname]
        gene, tx_len, cs, ce = cds[rname]
        tx_list.append((rname, gene, seq, cs, ce))
        lo = max(0, cs - 20)
        hi = min(tx_len, ce + 20)
        for p in range(lo, hi - K + 1):
            kmer_idx[seq[p:p+K]].append((tid, p))

    # Step 3: Exact split-read search on unmapped unique footprints
    unmapped_indices = [i for i in range(len(idx_to_seq)) if i not in colinear_idx]
    print(f"[{label}] Scanning {len(unmapped_indices):,} non-colinear unique footprints for exact 4-400nt deletions...", flush=True)

    distinct_juncs_rl = set()
    distinct_juncs_nonrl = set()
    # Track footprints for A-site stop vs sense test
    # Categories: (is_rl, codon_type) -> (in_A_15_17, out_A, pos_counter)
    stats = {
        "rl_stop_inA": 0, "rl_stop_outA": 0,
        "rl_sense_inA": 0, "rl_sense_outA": 0,
        "nonrl_stop_inA": 0, "nonrl_stop_outA": 0,
        "nonrl_sense_inA": 0, "nonrl_sense_outA": 0,
    }
    # Also track strictly-chimeric-only (codon straddles d1|d2) AND first-downstream-codon
    pos_hist = {
        "rl_stop": collections.Counter(),
        "rl_sense": collections.Counter(),
        "nonrl_stop": collections.Counter(),
        "nonrl_sense": collections.Counter(),
    }
    rl_fp_count = 0
    nonrl_fp_count = 0
    rl_read_sum = 0
    nonrl_read_sum = 0
    examples_rl = []
    examples_nonrl = []

    for qidx in unmapped_indices:
        fp = idx_to_seq[qidx]
        L = len(fp)
        pref = fp[:K]
        suff = fp[-K:]
        hits_l = kmer_idx.get(pref)
        if not hits_l:
            continue
        hits_r = kmer_idx.get(suff)
        if not hits_r:
            continue

        # Find matching transcript pairs with deletion in [4, 400]
        # Build quick map by tid for hits_r
        r_by_tid = {}
        for tid, pr in hits_r:
            r_by_tid.setdefault(tid, []).append(pr)

        matches = []
        for tid, pl in hits_l:
            prs = r_by_tid.get(tid)
            if not prs:
                continue
            rname, gene, seq, cs, ce = tx_list[tid]
            for pr in prs:
                # If no deletion, pr would be pl + L - K.
                # Deletion size = pr - (pl + L - K) = pr - pl - L + K
                del_len = pr - pl - L + K
                if del_len < 4 or del_len > 400:
                    continue
                # Extend left from pl+K and right from pr
                # Left match length
                ml = K
                while ml < L and pl + ml < len(seq) and seq[pl + ml] == fp[ml]:
                    ml += 1
                # Right match length
                mr = K
                while mr < L and pr - (mr - K) - 1 >= 0 and seq[pr - (mr - K) - 1] == fp[L - mr - 1]:
                    mr += 1
                if ml + mr >= L:
                    # Exact full-length split match!
                    # Canonical split point: d1 = pl + j, d2 = d1 + del_len where j in [L - mr, ml]
                    # Pick j = L - mr (left-most valid split in read)
                    j = max(10, L - mr)
                    if j > ml or L - j < 10:
                        continue
                    d1 = pl + j
                    d2 = d1 + del_len
                    if d1 >= cs and d2 <= ce:
                        matches.append((tid, pl, d1, d2, del_len))

        if len(matches) != 1:
            # Skip ambiguous multi-hit footprints (same rigor as unique-mapping)
            continue

        tid, pl, d1, d2, del_len = matches[0]
        rname, gene, seq, cs, ce = tx_list[tid]
        pls = equivalent_placements(seq, d1, d2)
        is_rl, (a, b), (m1, m2) = has_motif_pair(seq, pls, RNASEL_MOTIFS)
        canon_junc = (rname, pls[0][0], pls[0][1])

        # Compute junction position in read using the chosen placement (a, b)
        j_in_read = a - pl
        if j_in_read < 1 or j_in_read >= L:
            j_in_read = d1 - pl

        # Reading frame from upstream CDS start
        frame_off = (pl - cs) % 3
        first_codon_idx = (3 - frame_off) % 3

        # Find junction-created codon: the in-frame codon [c, c+3) that straddles j_in_read (c < j_in_read < c+3)
        # If j_in_read is on a codon boundary (c == j_in_read), check if del_len % 3 != 0 (frameshift -> novel codon at c)
        j_codon_pos = None
        j_codon = None
        for c in range(first_codon_idx, L - 2, 3):
            if c < j_in_read < c + 3:
                j_codon_pos = c
                j_codon = fp[c:c+3]
                break
            elif c == j_in_read and (del_len % 3 != 0):
                j_codon_pos = c
                j_codon = fp[c:c+3]
                break

        cnt = uniq_counts[fp]
        if is_rl:
            distinct_juncs_rl.add(canon_junc)
            rl_fp_count += 1
            rl_read_sum += cnt
        else:
            distinct_juncs_nonrl.add(canon_junc)
            nonrl_fp_count += 1
            nonrl_read_sum += cnt

        if j_codon_pos is not None:
            is_stop = j_codon in STOPS
            in_a = (15 <= j_codon_pos <= 17)
            prefix = "rl" if is_rl else "nonrl"
            ctype = "stop" if is_stop else "sense"
            pos_hist[f"{prefix}_{ctype}"][j_codon_pos] += 1
            if in_a:
                stats[f"{prefix}_{ctype}_inA"] += 1
            else:
                stats[f"{prefix}_{ctype}_outA"] += 1

            rec = {
                "gene": gene, "fp": fp, "cnt": cnt, "d1": a, "d2": b,
                "del_len": del_len, "m5": m1, "m3": m2,
                "j_in_read": j_in_read, "j_codon": j_codon, "j_codon_pos": j_codon_pos,
                "is_stop": is_stop, "in_A": in_a
            }
            if is_rl and len(examples_rl) < 15:
                examples_rl.append(rec)
            elif not is_rl and len(examples_nonrl) < 15:
                examples_nonrl.append(rec)

    def summarize_2x2(si, so, ni, no):
        or_val = ((si + 0.5) * (no + 0.5)) / ((so + 0.5) * (ni + 0.5))
        p_val = fisher_exact_one_sided(si, so, ni, no)
        return {
            "stop_inA": si, "stop_outA": so,
            "stop_frac_inA": round(si / max(1, si + so), 4),
            "sense_inA": ni, "sense_outA": no,
            "sense_frac_inA": round(ni / max(1, ni + no), 4),
            "odds_ratio_haldane": round(or_val, 2),
            "fisher_p_one_sided": p_val,
        }

    res = {
        "label": label,
        "fastq": os.path.basename(fq_path),
        "total_reads": total_reads,
        "kept_27_32nt_reads": kept_reads,
        "colinear_cds_reads": colinear_cds_reads,
        "rl_distinct_juncs": len(distinct_juncs_rl),
        "rl_distinct_fps": rl_fp_count,
        "rl_total_reads": rl_read_sum,
        "rl_fps_per_1M_cds": round(1e6 * rl_fp_count / max(1, colinear_cds_reads), 3),
        "nonrl_distinct_juncs": len(distinct_juncs_nonrl),
        "nonrl_distinct_fps": nonrl_fp_count,
        "nonrl_total_reads": nonrl_read_sum,
        "nonrl_fps_per_1M_cds": round(1e6 * nonrl_fp_count / max(1, colinear_cds_reads), 3),
        "rl_Asite_test": summarize_2x2(
            stats["rl_stop_inA"], stats["rl_stop_outA"],
            stats["rl_sense_inA"], stats["rl_sense_outA"]
        ),
        "nonrl_Asite_test": summarize_2x2(
            stats["nonrl_stop_inA"], stats["nonrl_stop_outA"],
            stats["nonrl_sense_inA"], stats["nonrl_sense_outA"]
        ),
        "pos_hist": {k: dict(sorted(v.items())) for k, v in pos_hist.items()},
        "examples_rl": examples_rl[:10],
        "examples_nonrl": examples_nonrl[:10],
    }
    return res

def main():
    seqs, cds = load_ref()
    samples = [
        ("WT_25A_Ribo", f"{DATA}/SRR28560293_Ribo_WT_25A.15M.fq.gz"),
        ("WT_pIC_Ribo", f"{DATA}/SRR28560291_Ribo_WT_pIC.15M.fq.gz"),
        ("KO_pIC_Ribo", f"{DATA}/SRR28560285_Ribo_KO_pIC.15M.fq.gz"),
        ("WT_Ctrl_Ribo", f"{DATA}/SRR28560292_Ribo_WT_Ctrl.15M.fq.gz"),
    ]
    out = {}
    for label, path in samples:
        out[label] = analyze_sample(path, label, seqs, cds)
        print(json.dumps({k: v for k, v in out[label].items() if not k.startswith("examples")}, indent=2), flush=True)

    with open(OUT_JSON, "w") as fh:
        json.dump(out, fh, indent=2)
    print(f"Saved {OUT_JSON}")

if __name__ == "__main__":
    main()
