#!/usr/bin/env python3
"""
Independent Ribo-seq P-site calibration & 3-nt triplet periodicity audit
for Conjecture #25 (LINC03112 42-codon ORF vs overlapping +2 ORF).
"""
import sys, os, json, gzip, re, subprocess, math
from collections import Counter, defaultdict

def trim_fastqs(in_gz_list, out_fq, mode):
    """Trim 3' adapter (and UMI/TSO) across 1+ gzipped FASTQs and write clean FASTQ."""
    n_in = n_kept = 0
    polya_re = re.compile(r'A{5,}.*$')
    truseq = "AGATCGGA"
    with open(out_fq, "w") as fout:
        for in_gz in in_gz_list:
            if not os.path.exists(in_gz) or os.path.getsize(in_gz) < 1000:
                continue
            with subprocess.Popen(["gzcat", in_gz], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True) as proc:
                fin = proc.stdout
                while True:
                    h = fin.readline()
                    if not h: break
                    s = fin.readline().rstrip('\n')
                    p = fin.readline()
                    q = fin.readline().rstrip('\n')
                    if not q: break
                    n_in += 1
                    if 'N' in s[:35]:
                        continue
                    if mode == "polya":
                        idx = s.find(truseq)
                        if idx != -1:
                            s, q = s[:idx], q[:idx]
                        m = polya_re.search(s[21:])
                        if m:
                            cut = 21 + m.start()
                            s, q = s[:cut], q[:cut]
                        if len(s) > 25:
                            s, q = s[3:], q[3:]
                    elif mode == "truseq_umi":
                        # Biever et al. SRP264878: 2-nt 5' UMI + footprint + 5-nt 3' UMI + 'ATCGT' + 'AGATCGGAAG'
                        idx = s.find("ATCGTAGATC")
                        if idx != -1:
                            s, q = s[:idx], q[:idx]
                            if len(s) > 27:
                                s, q = s[2:-5], q[2:-5]
                        else:
                            idx = s.find(truseq)
                            if idx != -1:
                                s, q = s[:idx], q[:idx]
                                if s.endswith("ATCGT"):
                                    s, q = s[:-5], q[:-5]
                                if len(s) > 27:
                                    s, q = s[2:-5], q[2:-5]
                            else:
                                continue
                    elif mode == "truseq_plain":
                        idx = s.find(truseq)
                        if idx != -1:
                            s, q = s[:idx], q[:idx]
                        else:
                            for k in range(7, 3, -1):
                                if s.endswith(truseq[:k]):
                                    s, q = s[:-k], q[:-k]
                                    break
                    if 22 <= len(s) <= 44:
                        fout.write(f"{h}{s}\n{p}{q}\n")
                        n_kept += 1
    return n_in, n_kept

def parse_cigar_aligned_len(cigar):
    """Return (ref_len, lead_softclip, trail_softclip, has_indel)."""
    ops = re.findall(r'(\d+)([MIDNSHP=X])', cigar)
    lead_s = int(ops[0][0]) if ops and ops[0][1] == 'S' else 0
    trail_s = int(ops[-1][0]) if ops and ops[-1][1] == 'S' else 0
    has_indel = any(op in ('I', 'D', 'N') for _, op in ops)
    ref_len = sum(int(n) for n, op in ops if op in ('M', '=', 'X'))
    return ref_len, lead_s, trail_s, has_indel

def binom_p_greater(k, n, p=1/3):
    """Exact upper-tail binomial P(X >= k) for X ~ Bin(n, p)."""
    if n == 0: return 1.0
    if k <= 0: return 1.0
    if k > n: return 0.0
    total = 0.0
    log_p = math.log(p)
    log_q = math.log(1 - p)
    for i in range(k, n + 1):
        lp = math.lgamma(n + 1) - math.lgamma(i + 1) - math.lgamma(n - i + 1) + i * log_p + (n - i) * log_q
        total += math.exp(lp)
    return min(1.0, total)

def analyze_species(species, fastq_gz_list, mode, ref_fa, ref_meta_json, out_json, upstream_orf_bounds=None):
    base_dir = os.path.dirname(out_json)
    trimmed_fq = os.path.join(base_dir, f"{species}_trimmed.fq")
    sam_file = os.path.join(base_dir, f"{species}_aligned.sam")

    print(f"[{species}] Trimming {len(fastq_gz_list)} file(s) (mode={mode})...", flush=True)
    n_in, n_kept = trim_fastqs(fastq_gz_list, trimmed_fq, mode)
    print(f"[{species}] Trimmed: {n_in:,} raw reads -> {n_kept:,} kept (22-44 nt)", flush=True)

    print(f"[{species}] Aligning with minimap2...", flush=True)
    cmd = ["minimap2", "-ax", "sr", "-k", "11", "-w", "3", "-m", "18", "-s", "22", "-t", "8", "--secondary=no", ref_fa, trimmed_fq]
    with open(sam_file, "w") as fout:
        subprocess.run(cmd, stdout=fout, stderr=subprocess.DEVNULL, check=True)

    meta = json.load(open(ref_meta_json))

    # Parse SAM: collect canonical coding hits (for P-site calibration) and TARGET_ORF hits
    start_rel_by_len = defaultdict(Counter) # L -> Counter(pos0 - cds_start)
    cds_frame_raw_by_len = defaultdict(lambda: [0, 0, 0]) # L -> [f0, f1, f2] at 5' end
    lead_clip_hist = Counter()
    trail_clip_hist = Counter()
    target_hits = [] # list of (pos0, ref_len, lead_s, trail_s, nm, seq)
    n_ctrl_mapped = 0

    with open(sam_file) as f:
        for line in f:
            if line.startswith('@'): continue
            parts = line.split('\t')
            flag = int(parts[1])
            # Keep only primary forward-strand alignments (flag == 0)
            if flag != 0: continue
            rname = parts[2]
            if rname not in meta: continue
            pos0 = int(parts[3]) - 1 # 0-based
            cigar = parts[5]
            seq = parts[9]
            ref_len, lead_s, trail_s, has_indel = parse_cigar_aligned_len(cigar)
            if has_indel or ref_len < 22 or ref_len > 40: continue
            # Check edit distance NM <= 2
            nm = 0
            for tag in parts[11:]:
                if tag.startswith("NM:i:"):
                    nm = int(tag[5:])
                    break
            if nm > 2: continue

            info = meta[rname]
            if info["type"] == "control":
                n_ctrl_mapped += 1
                lead_clip_hist[lead_s] += 1
                trail_clip_hist[trail_s] += 1
                cs, ce = info["cds_start"], info["cds_end"]
                rel = pos0 - cs
                if -22 <= rel <= 10:
                    start_rel_by_len[ref_len][rel] += 1
                if cs + 15 <= pos0 <= ce - 30:
                    cds_frame_raw_by_len[ref_len][(pos0 - cs) % 3] += 1
            elif rname == "TARGET_ORF":
                target_hits.append((pos0, ref_len, lead_s, trail_s, nm, seq))

    print(f"[{species}] Mapped: {n_ctrl_mapped:,} canonical control footprints, {len(target_hits):,} TARGET_ORF footprints", flush=True)
    print(f"[{species}] Control lead_softclip top3: {lead_clip_hist.most_common(3)}, trail_softclip top3: {trail_clip_hist.most_common(3)}", flush=True)

    # Calibrate P-site offset for each footprint length L (24..36)
    psite_cal = {}
    for L in range(24, 37):
        raw_f = cds_frame_raw_by_len[L]
        tot_cds = sum(raw_f)
        if tot_cds < 200: continue
        # Find start-codon metagene peak in [-16, -9]
        st_counts = start_rel_by_len[L]
        win = {k: st_counts.get(k, 0) for k in range(-16, -8)}
        best_rel = max(win, key=lambda k: win[k]) if sum(win.values()) >= 10 else None
        # Also find dominant 5'-end frame in CDS body:
        # If offset is o, then P-site = pos0 + o, so (pos0 + o - cs) % 3 == 0 => (pos0 - cs) % 3 == (-o) % 3
        dom_raw_f = max(range(3), key=lambda x: raw_f[x])
        dom_frac = raw_f[dom_raw_f] / tot_cds
        # Determine offset consistent with start-codon peak (or standard 12 +/- 1 matching dominant frame)
        if best_rel is not None and win[best_rel] >= 5:
            offset = -best_rel
            # Check if offset matches dominant CDS frame
            if (offset % 3) != ((-dom_raw_f) % 3):
                # Prefer dominant CDS frame closest to 12 (or -best_rel)
                cands = [o for o in range(10, 16) if (o % 3) == ((-dom_raw_f) % 3)]
                offset = min(cands, key=lambda o: abs(o - (-best_rel)))
        else:
            cands = [o for o in range(10, 16) if (o % 3) == ((-dom_raw_f) % 3)]
            offset = min(cands, key=lambda o: abs(o - 12))
        # Compute calibrated control frame fractions
        cal_f = [raw_f[(-offset + f) % 3] for f in range(3)]
        psite_cal[L] = {
            "offset": offset,
            "start_peak_rel": best_rel,
            "start_peak_count": win[best_rel] if best_rel is not None else 0,
            "ctrl_cds_total": tot_cds,
            "ctrl_frame_counts": cal_f,
            "ctrl_f0_frac": round(cal_f[0] / tot_cds, 4)
        }

    # Summarize overall canonical control periodicity
    high_per_lens = [L for L, d in psite_cal.items() if d["ctrl_f0_frac"] >= 0.50]
    ctrl_all_f = [sum(psite_cal[L]["ctrl_frame_counts"][f] for L in psite_cal) for f in range(3)]
    ctrl_hi_f = [sum(psite_cal[L]["ctrl_frame_counts"][f] for L in high_per_lens) for f in range(3)]

    print(f"[{species}] Calibrated lengths: {sorted(psite_cal.keys())}")
    for L in sorted(psite_cal):
        d = psite_cal[L]
        print(f"  L={L}: offset={d['offset']} (start_peak={d['start_peak_rel']}, n={d['start_peak_count']}) | ctrl_n={d['ctrl_cds_total']:,} | ctrl_F0={d['ctrl_f0_frac']*100:.1f}%")

    # Now evaluate TARGET_ORF!
    t_cs = meta["TARGET_ORF"]["cds_start"]
    t_ce = meta["TARGET_ORF"]["cds_end"] # includes stop codon (129 nt)

    def score_target(allowed_lens):
        f_counts = [0, 0, 0]
        uniq_pos = [set(), set(), set()]
        up_orf_counts = [0, 0, 0] # if upstream_orf_bounds given
        up_orf_only = [0, 0, 0]   # region of overlapping +2 ORF strictly upstream of 42-aa ATG
        psite_profile = Counter()
        for pos0, ref_len, lead_s, trail_s, nm, seq in target_hits:
            if ref_len not in allowed_lens: continue
            off = psite_cal[ref_len]["offset"]
            psite = pos0 + off
            psite_profile[psite - t_cs] += 1
            if t_cs <= psite < t_ce - 3:
                fr = (psite - t_cs) % 3
                f_counts[fr] += 1
                uniq_pos[fr].add(psite)
            if upstream_orf_bounds:
                u_s, u_e = upstream_orf_bounds
                if u_s <= psite < u_e - 3:
                    up_orf_counts[(psite - u_s) % 3] += 1
                if u_s <= psite < t_cs:
                    up_orf_only[(psite - u_s) % 3] += 1
        tot = sum(f_counts)
        p_f0_vs_rand = binom_p_greater(f_counts[0], tot, 1/3) if tot > 0 else 1.0
        p_f0_vs_f2 = binom_p_greater(f_counts[0], f_counts[0] + f_counts[2], 0.5) if (f_counts[0] + f_counts[2]) > 0 else 1.0
        return {
            "n_footprints": tot,
            "frame_counts": f_counts,
            "frame_fracs": [round(x / tot, 4) for x in f_counts] if tot > 0 else [0,0,0],
            "unique_psites_by_frame": [len(s) for s in uniq_pos],
            "p_f0_vs_third": p_f0_vs_rand,
            "p_f0_vs_f2": p_f0_vs_f2,
            "overlapping_orf_full_counts": up_orf_counts if upstream_orf_bounds else None,
            "overlapping_orf_upstream_only_counts": up_orf_only if upstream_orf_bounds else None,
            "top_psite_offsets": psite_profile.most_common(15)
        }

    res_all = score_target(set(psite_cal.keys()))
    res_hi = score_target(set(high_per_lens)) if high_per_lens else res_all

    out = {
        "species": species,
        "fastqs": [os.path.basename(x) for x in fastq_gz_list],
        "raw_reads": n_in,
        "trimmed_reads": n_kept,
        "ctrl_mapped_reads": n_ctrl_mapped,
        "target_mapped_reads": len(target_hits),
        "ctrl_all_frame_counts": ctrl_all_f,
        "ctrl_all_f0_frac": round(ctrl_all_f[0]/sum(ctrl_all_f), 4) if sum(ctrl_all_f) else 0,
        "ctrl_high_per_lens": high_per_lens,
        "ctrl_high_per_frame_counts": ctrl_hi_f,
        "ctrl_high_per_f0_frac": round(ctrl_hi_f[0]/sum(ctrl_hi_f), 4) if sum(ctrl_hi_f) else 0,
        "psite_calibration": psite_cal,
        "target_all_calibrated_lens": res_all,
        "target_high_periodicity_lens": res_hi,
    }
    with open(out_json, "w") as f:
        json.dump(out, f, indent=2)

    print(f"\n=== [{species}] SUMMARY ===")
    print(f"  Canonical controls (all cal lens): {ctrl_all_f} -> F0 = {out['ctrl_all_f0_frac']*100:.1f}%")
    print(f"  Canonical controls (hi-per lens {high_per_lens}): {ctrl_hi_f} -> F0 = {out['ctrl_high_per_f0_frac']*100:.1f}%")
    print(f"  TARGET 42-aa ORF (all cal lens): n={res_all['n_footprints']}, frames(0,+1,+2)={res_all['frame_counts']} ({[round(x*100,1) for x in res_all['frame_fracs']]}%), uniq={res_all['unique_psites_by_frame']}, p(F0>1/3)={res_all['p_f0_vs_third']:.3e}, p(F0>F2)={res_all['p_f0_vs_f2']:.3e}")
    print(f"  TARGET 42-aa ORF (hi-per lens):  n={res_hi['n_footprints']}, frames(0,+1,+2)={res_hi['frame_counts']} ({[round(x*100,1) for x in res_hi['frame_fracs']]}%), uniq={res_hi['unique_psites_by_frame']}, p(F0>1/3)={res_hi['p_f0_vs_third']:.3e}, p(F0>F2)={res_hi['p_f0_vs_f2']:.3e}")
    if upstream_orf_bounds:
        print(f"  HUMAN overlapping +2 ORF (ctx {upstream_orf_bounds[0]}..{upstream_orf_bounds[1]}): full={res_hi['overlapping_orf_full_counts']}, upstream_only={res_hi['overlapping_orf_upstream_only_counts']}")

    # Clean up large temporary files to stay lean on disk
    for tmp in (trimmed_fq, sam_file):
        if os.path.exists(tmp): os.remove(tmp)

if __name__ == "__main__":
    sp = sys.argv[1]
    base = "."
    if sp == "human_neuron":
        analyze_species(
            "human_neuron",
            [f"{base}/data/SRR15175567_human_ribo.fastq.gz"],
            "polya",
            f"{base}/data/human_ref.fa",
            f"{base}/data/human_ref_meta.json",
            f"{base}/results/riboseq_human_neuron_SRR15175567.json",
            upstream_orf_bounds=(194, 416)
        )
    elif sp == "human_cell":
        analyze_species(
            "human_cell",
            [f"{base}/data/SRR3208905_human_cell.fastq.gz"],
            "truseq_plain",
            f"{base}/data/human_ref.fa",
            f"{base}/data/human_ref_meta.json",
            f"{base}/results/riboseq_human_cell_SRR3208905.json",
            upstream_orf_bounds=(194, 416)
        )
    elif sp == "rat":
        analyze_species(
            "rat",
            [
                f"{base}/data/SRR11853167_rat_ribo.fastq.gz",
                f"{base}/data/SRR11853159_rat_hippo.fastq.gz",
                f"{base}/data/SRR11853163_rat_hippo2.fastq.gz",
                f"{base}/data/SRR11853170_rat_somata2.fastq.gz",
            ],
            "truseq_umi",
            f"{base}/data/rat_ref.fa",
            f"{base}/data/rat_ref_meta.json",
            f"{base}/results/riboseq_rat_SRP264878_pooled.json",
            upstream_orf_bounds=None
        )
