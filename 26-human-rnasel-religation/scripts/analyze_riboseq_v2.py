#!/usr/bin/env python3
"""
Enhanced Ribo-seq audit (v2):
- Handles BOTH 2-nt and 3-nt 5' ends (2-nt UMI + optional 1-nt untemplated RT base, empirically observed in 60% of reads!)
- Excludes colinear matches to ANY GENCODE v44 transcript isoform
- Separates A549 background/shared deletions (present in KO or Ctrl) from condition-exclusive junctions
- Tests RNase L dependence (WT_25A + WT_pIC vs KO_pIC + WT_Ctrl) and A-site stop-codon enrichment
  for BOTH UU/UA junctions AND non-UU/UA control junctions.
"""
import collections
import gzip
import json
import math
import os
import subprocess

DATA = "./data"
ALL_GENCODE = f"{DATA}/gencode.v44.pc_transcripts.fa.gz"
REF_FA = f"{DATA}/canonical_pc.fa"
REF_TSV = f"{DATA}/canonical_pc_cds.tsv"
OUT_JSON = "./results/riboseq_v2_audit.json"

STOPS = {"TAA", "TAG", "TGA"}
RNASEL_MOTIFS = {"TT", "TA"}

def fisher_exact_one_sided(a, b, c, d):
    n = a + b + c + d
    r1 = a + b
    c1 = a + c
    if n == 0 or r1 == 0 or c1 == 0:
        return 1.0
    def hg(k):
        return (math.comb(c1, k) * math.comb(n - c1, r1 - k)) / math.comb(n, r1)
    hi = min(r1, c1)
    return min(1.0, sum(hg(k) for k in range(a, hi + 1)))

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

def scan_sample(fq_path, label, seqs, cds):
    # Collect unique raw trimmed reads (strip 2nt 5' UMI and 5nt 3' UMI -> length 27..33 so s[1:] can be 27..32!)
    uniq_counts = collections.Counter()
    total_reads = 0
    with gzip.open(fq_path, "rt") as fh:
        while True:
            h = fh.readline()
            if not h:
                break
            s = fh.readline().strip()
            fh.readline()
            fh.readline()
            total_reads += 1
            if 34 <= len(s) <= 40:
                t = s[2:-5]
                if "N" not in t and 27 <= len(t) <= 33:
                    uniq_counts[t] += 1

    idx_to_seq = list(uniq_counts.keys())
    tmp_fa = f"{DATA}/tmp_v2_{label}.fa"
    with open(tmp_fa, "w") as out:
        for i, seq in enumerate(idx_to_seq):
            out.write(f">{i}\n{seq}\n")

    # Filter colinear against ALL GENCODE v44 transcripts (minimap2 -ax sr automatically soft-clips 1nt untemplated 5' base!)
    colinear_idx = set()
    p1 = subprocess.Popen(
        ["minimap2", "-ax", "sr", "-k", "11", "-w", "3", "--secondary=no", "-t", "8", ALL_GENCODE, tmp_fa],
        stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True
    )
    for line in p1.stdout:
        if line.startswith("@"):
            continue
        cols = line.split("\t")
        if int(cols[1]) & (4 | 256 | 2048):
            continue
        if "D" not in cols[5] and "N" not in cols[5]:
            colinear_idx.add(int(cols[0]))
    p1.wait()

    # Rank top 1,000 expressed canonical CDSs
    tx_cds_reads = collections.Counter()
    colinear_cds_reads = 0
    p2 = subprocess.Popen(
        ["minimap2", "-ax", "sr", "-k", "11", "-w", "3", "--secondary=no", "-t", "8", REF_FA, tmp_fa],
        stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True
    )
    for line in p2.stdout:
        if line.startswith("@"):
            continue
        cols = line.split("\t")
        flag = int(cols[1])
        if flag & (4 | 256 | 2048):
            continue
        qidx = int(cols[0])
        if "D" not in cols[5] and "N" not in cols[5]:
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
    p2.wait()
    os.remove(tmp_fa)

    top_txs = [tx for tx, _ in tx_cds_reads.most_common(1000)]
    K = 10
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

    unmapped = [i for i in range(len(idx_to_seq)) if i not in colinear_idx]
    print(f"[{label}] total={total_reads:,}, colinear_cds={colinear_cds_reads:,}, scanning {len(unmapped):,} non-colinear unique footprints (2nt & 3nt 5' trim)...", flush=True)

    hits = []
    for qidx in unmapped:
        raw_fp = idx_to_seq[qidx]
        cnt = uniq_counts[raw_fp]
        # Try 0-nt extra 5' strip (exact 2nt UMI) first, then 1-nt extra 5' strip (2nt UMI + 1nt untemplated RT base)
        chosen_match = None
        for strip5 in (0, 1):
            fp = raw_fp[strip5:]
            L = len(fp)
            if L < 27 or L > 32:
                continue
            hits_l = kmer_idx.get(fp[:K])
            if not hits_l:
                continue
            hits_r = kmer_idx.get(fp[-K:])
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
                rname, gene, seq, cs, ce = tx_list[tid]
                for pr in prs:
                    del_len = pr - pl - L + K
                    if del_len < 4 or del_len > 400:
                        continue
                    ml = K
                    while ml < L and pl + ml < len(seq) and seq[pl + ml] == fp[ml]:
                        ml += 1
                    mr = K
                    while mr < L and pr - (mr - K) - 1 >= 0 and seq[pr - (mr - K) - 1] == fp[L - mr - 1]:
                        mr += 1
                    if ml + mr >= L:
                        j = max(10, L - mr)
                        if j <= ml and L - j >= 10:
                            d1 = pl + j
                            d2 = d1 + del_len
                            if d1 >= cs and d2 <= ce:
                                matches.append((tid, pl, d1, d2, del_len, fp, strip5))
            if len(matches) == 1:
                chosen_match = matches[0]
                break
        if not chosen_match:
            continue

        tid, pl, d1, d2, del_len, fp, strip5 = chosen_match
        rname, gene, seq, cs, ce = tx_list[tid]
        L = len(fp)
        pls = equivalent_placements(seq, d1, d2)
        is_rl, (a, b), (m1, m2) = has_motif_pair(seq, pls, RNASEL_MOTIFS)
        canon_junc = f"{rname}:{pls[0][0]}-{pls[0][1]}"

        j_in_read = a - pl
        if j_in_read < 1 or j_in_read >= L:
            j_in_read = d1 - pl
        frame_off = (pl - cs) % 3
        first_codon_idx = (3 - frame_off) % 3

        # Check junction-created codon: straddling j_in_read OR first frameshifted codon at j_in_read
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

        hits.append({
            "canon_junc": canon_junc,
            "gene": gene,
            "fp": fp,
            "cnt": cnt,
            "del_len": del_len,
            "is_rl": is_rl,
            "m5": m1,
            "m3": m2,
            "j_in_read": j_in_read,
            "j_codon": j_codon,
            "j_codon_pos": j_codon_pos,
            "is_stop": (j_codon in STOPS) if j_codon else None,
            "in_A": (15 <= j_codon_pos <= 17) if j_codon_pos is not None else None,
            "strip5": strip5,
        })

    return {
        "label": label,
        "total_reads": total_reads,
        "colinear_cds_reads": colinear_cds_reads,
        "hits": hits,
    }

def summarize_hits(hits, colinear_cds_reads, exclude_juncs=None):
    if exclude_juncs is None:
        exclude_juncs = set()
    filt = [h for h in hits if h["canon_junc"] not in exclude_juncs]
    # Deduplicate by (canon_junc, fp)
    seen = set()
    uniq = []
    for h in filt:
        k = (h["canon_junc"], h["fp"])
        if k not in seen:
            seen.add(k)
            uniq.append(h)

    rl_juncs = {h["canon_junc"] for h in uniq if h["is_rl"]}
    nonrl_juncs = {h["canon_junc"] for h in uniq if not h["is_rl"]}
    rl_fps = [h for h in uniq if h["is_rl"]]
    nonrl_fps = [h for h in uniq if not h["is_rl"]]

    def a_test(sub):
        si = sum(1 for h in sub if h["is_stop"] is True and h["in_A"] is True)
        so = sum(1 for h in sub if h["is_stop"] is True and h["in_A"] is False)
        ni = sum(1 for h in sub if h["is_stop"] is False and h["in_A"] is True)
        no = sum(1 for h in sub if h["is_stop"] is False and h["in_A"] is False)
        or_h = ((si + 0.5) * (no + 0.5)) / ((so + 0.5) * (ni + 0.5))
        p = fisher_exact_one_sided(si, so, ni, no)
        return {
            "stop_inA": si, "stop_outA": so,
            "stop_frac": round(si / max(1, si + so), 4),
            "sense_inA": ni, "sense_outA": no,
            "sense_frac": round(ni / max(1, ni + no), 4),
            "OR_haldane": round(or_h, 2),
            "fisher_p": p,
        }

    return {
        "rl_distinct_juncs": len(rl_juncs),
        "rl_distinct_fps": len(rl_fps),
        "rl_fps_per_1M_cds": round(1e6 * len(rl_fps) / max(1, colinear_cds_reads), 3),
        "nonrl_distinct_juncs": len(nonrl_juncs),
        "nonrl_distinct_fps": len(nonrl_fps),
        "nonrl_fps_per_1M_cds": round(1e6 * len(nonrl_fps) / max(1, colinear_cds_reads), 3),
        "rl_Asite": a_test(rl_fps),
        "nonrl_Asite": a_test(nonrl_fps),
        "rl_stop_examples": [h for h in rl_fps if h["is_stop"] is True][:15],
        "nonrl_stop_examples": [h for h in nonrl_fps if h["is_stop"] is True][:15],
    }

def main():
    seqs, cds = load_ref()
    samples = [
        ("WT_25A_Ribo", f"{DATA}/SRR28560293_Ribo_WT_25A.15M.fq.gz"),
        ("WT_pIC_Ribo", f"{DATA}/SRR28560291_Ribo_WT_pIC.15M.fq.gz"),
        ("KO_pIC_Ribo", f"{DATA}/SRR28560285_Ribo_KO_pIC.15M.fq.gz"),
        ("WT_Ctrl_Ribo", f"{DATA}/SRR28560292_Ribo_WT_Ctrl.15M.fq.gz"),
    ]
    raw = {}
    for label, path in samples:
        raw[label] = scan_sample(path, label, seqs, cds)

    # Background junctions seen in RNase L-inactive controls (KO_pIC + WT_Ctrl)
    inactive_juncs = {h["canon_junc"] for h in raw["KO_pIC_Ribo"]["hits"] + raw["WT_Ctrl_Ribo"]["hits"]}
    active_juncs = {h["canon_junc"] for h in raw["WT_25A_Ribo"]["hits"] + raw["WT_pIC_Ribo"]["hits"]}

    report = {"per_sample_all": {}, "per_sample_exclusive": {}, "pooled": {}}
    for label in raw:
        report["per_sample_all"][label] = summarize_hits(raw[label]["hits"], raw[label]["colinear_cds_reads"])

    # Active-exclusive (absent in KO_pIC & WT_Ctrl) vs Inactive-exclusive (absent in WT_25A & WT_pIC)
    report["pooled"]["WT_active_ALL"] = summarize_hits(
        raw["WT_25A_Ribo"]["hits"] + raw["WT_pIC_Ribo"]["hits"],
        raw["WT_25A_Ribo"]["colinear_cds_reads"] + raw["WT_pIC_Ribo"]["colinear_cds_reads"]
    )
    report["pooled"]["Inactive_KO_Ctrl_ALL"] = summarize_hits(
        raw["KO_pIC_Ribo"]["hits"] + raw["WT_Ctrl_Ribo"]["hits"],
        raw["KO_pIC_Ribo"]["colinear_cds_reads"] + raw["WT_Ctrl_Ribo"]["colinear_cds_reads"]
    )
    report["pooled"]["WT_active_EXCLUSIVE"] = summarize_hits(
        raw["WT_25A_Ribo"]["hits"] + raw["WT_pIC_Ribo"]["hits"],
        raw["WT_25A_Ribo"]["colinear_cds_reads"] + raw["WT_pIC_Ribo"]["colinear_cds_reads"],
        exclude_juncs=inactive_juncs
    )
    report["pooled"]["Inactive_KO_Ctrl_EXCLUSIVE"] = summarize_hits(
        raw["KO_pIC_Ribo"]["hits"] + raw["WT_Ctrl_Ribo"]["hits"],
        raw["KO_pIC_Ribo"]["colinear_cds_reads"] + raw["WT_Ctrl_Ribo"]["colinear_cds_reads"],
        exclude_juncs=active_juncs
    )

    with open(OUT_JSON, "w") as fh:
        json.dump(report, fh, indent=2)

    print("=== POOLED SUMMARY ===")
    for k, v in report["pooled"].items():
        v_short = {kk: vv for kk, vv in v.items() if not kk.endswith("_examples")}
        print(f"--- {k} ---")
        print(json.dumps(v_short, indent=2))
    print("=== PER SAMPLE ALL ===")
    for k, v in report["per_sample_all"].items():
        v_short = {kk: vv for kk, vv in v.items() if not kk.endswith("_examples")}
        print(f"--- {k} ---")
        print(json.dumps(v_short, indent=2))

if __name__ == "__main__":
    main()
