#!/usr/bin/env python3
"""Rebuild recurrent chromosome split probes using 1-based exonic boundaries."""
import collections as co
import csv
import itertools
import json
import re
import subprocess
from pathlib import Path

from analyze_trans_splicing import parse_cigar_qspan, revcomp

DATA = Path("data")
RESULTS = Path("results")
GENOME = DATA / "limulus_genome.fna"
BAM = DATA / "limulus_native_rna.bam"
CHR10 = ("CM106010.1", "-")
REQUESTED = {
    ("CM106021.1", "+"): 19375774,
    ("CM106004.1", "-"): 104243353,
}
CODONS = dict(zip(
    (a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"),
    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
))
C2H2 = re.compile(r"C.{2,4}C.{12}H.{3,5}H")


def split_reads():
    records = co.defaultdict(list)
    cmd = ["samtools", "view", "-@", "4", "-F", "260", "-e",
           "exists([SA]) || flag.supplementary", str(BAM)]
    with subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True) as sam:
        for line in sam.stdout:
            name, flag, chrom, pos, mapq, cigar, _, _, _, seq, _ = line.split("\t", 10)
            flag = int(flag)
            if int(mapq) < 20:
                continue
            strand = "-" if flag & 16 else "+"
            qs, qe, span = parse_cigar_qspan(cigar, strand == "-")
            # BAM SEQ is reference-oriented for reverse alignments.
            forward = revcomp(seq) if strand == "-" else seq
            records[name].append((qs, qe, chrom, strand, int(pos), int(pos) + span - 1,
                                  cigar, flag, forward))
        if sam.wait():
            raise RuntimeError("samtools view failed")

    groups = co.defaultdict(list)
    for name, alns in records.items():
        primary = next((a[-1] for a in alns if not a[-2] & 2048), "*")
        for a, b in itertools.pairwise(sorted(alns)):
            if not (a[2].startswith("CM") and b[2].startswith("CM")) or a[2] == b[2]:
                continue
            if abs(b[0] - a[1]) > 25:
                continue
            donor = a[4] if a[3] == "-" else a[5]
            acceptor = b[5] if b[3] == "-" else b[4]
            key = (a[2], a[3], donor // 15 * 15, b[2], b[3], acceptor // 15 * 15)
            groups[key].append(dict(read=name, donor=donor, acceptor=acceptor,
                                    a=a[:-1], b=b[:-1],
                                    local=primary[max(0, min(a[1], b[0])-40):max(a[1], b[0])+40]))
    return groups


def reference(regions):
    indexed = [f"{chrom}:{lo}-{hi}" for chrom, lo, hi in regions]
    out = subprocess.check_output(["samtools", "faidx", str(GENOME), *indexed], text=True)
    seqs = ["".join(entry.splitlines()[1:]).upper() for entry in out.split(">")[1:]]
    if len(seqs) != len(regions):
        raise ValueError("Missing faidx regions")
    return seqs


def windows(chrom, strand, low, high, donor):
    start = max(1, low - 50)
    seq, = reference([(chrom, start, high + 50)])
    data = {}
    for pos in range(low, high + 1):
        i = pos - start
        if (strand == "+") == donor:
            exon = seq[i-29:i+1]
            intron = seq[i+1:i+3]
        else:
            exon = seq[i:i+30]
            intron = seq[i-2:i]
        if strand == "-":
            exon, intron = revcomp(exon), revcomp(intron)
        data[pos] = exon, intron
    return data


def infix_edit(pattern, query):
    """Unit-cost edit distance to the best substring (Myers bit vectors)."""
    masks = co.defaultdict(int)
    for i, base in enumerate(pattern):
        masks[base] |= 1 << i
    last = 1 << (len(pattern) - 1)
    positive, negative = ~0, 0
    score = best = len(pattern)
    for base in query:
        equal = masks[base]
        vertical = equal | negative
        horizontal = (((equal & positive) + positive) ^ positive) | equal
        plus = negative | ~(horizontal | positive)
        minus = positive & horizontal
        score += bool(plus & last) - bool(minus & last)
        best = min(best, score)
        plus <<= 1
        minus <<= 1
        positive = minus | ~(vertical | plus)
        negative = plus & vertical
    return best


def refine(key, reads):
    dc, ds, _, ac, ass, _ = key
    dpts = sorted(r["donor"] for r in reads)
    apts = sorted(r["acceptor"] for r in reads)
    dw = windows(dc, ds, dpts[0]-10, dpts[-1]+10, True)
    aw = windows(ac, ass, apts[0]-10, apts[-1]+10, False)
    observed = [(r["donor"], r["acceptor"]) for r in reads]
    chosen = [r["local"] for r in reads if len(r["local"]) >= 41]
    requested = REQUESTED.get((ac, ass)) if (dc, ds) == CHR10 and 31707669 in dw else None

    def evaluate(dp, ap):
        left, gt = dw[dp]
        right, ag = aw[ap]
        seq = left[-15:] + right[:15]
        distances = [infix_edit(left[-20:] + right[:20], read) for read in chosen]
        return dict(donor=dp, acceptor=ap, motif=f"{gt}-{ag}", probe=seq,
                    probe_rc=revcomp(seq), ont_exact30=sum(seq in q for q in chosen),
                    ont_edit40=distances,
                    offset=sum(abs(dp-d)+abs(ap-a) for d, a in observed))

    canonical = [evaluate(dp, ap) for dp, (left, di) in dw.items() if di == "GT"
                 for ap, (right, ai) in aw.items() if ai == "AG" and
                 min(abs(dp-d)+abs(ap-a) for d, a in observed) <= 16]
    canonical.sort(key=lambda row: (sum(row["ont_edit40"]), -row["ont_exact30"],
                                     row["offset"], row["donor"], row["acceptor"]))
    raw = evaluate(dpts[len(dpts)//2], apts[len(apts)//2])
    explicit = evaluate(31707669, requested) if requested in aw else None
    return raw, canonical, explicit


def exon_blocks(aln):
    _, _, _, strand, pos, _, cigar, _ = aln
    blocks = []
    start = pos
    for size, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar):
        if op == "N":
            blocks.append((start, pos - 1))
            pos += int(size)
            start = pos
        elif op in "MD=X":
            pos += int(size)
    blocks.append((start, pos - 1))
    return blocks if strand == "+" else blocks[::-1]


def translate(seq):
    return "".join(CODONS.get(seq[i:i+3], "X") for i in range(0, len(seq)-2, 3))


def exon_sequence(chrom, strand, blocks):
    seqs = reference([(chrom, start, end) for start, end in blocks])
    return "".join(revcomp(seq) if strand == "-" else seq for seq in seqs)


def candidate_translation(candidates):
    # Use the modal four-block donor structure; refine the final exonic base to the fixed GT.
    donor_paths = co.Counter()
    for c in candidates:
        if c["bin"][:2] != CHR10:
            continue
        for read in c["reads"]:
            blocks = exon_blocks(read["a"])
            if len(blocks) == 4:
                blocks[-1] = (31707669, blocks[-1][1])
                donor_paths[tuple(blocks)] += 1
    blocks, support = donor_paths.most_common(1)[0]
    donor = exon_sequence(*CHR10, blocks)
    # Longest stop-free suffix ending at this donor, trimmed to its first AUG.
    suffixes = [translate(donor[phase:]).split("*")[-1] for phase in range(3)]
    phase, donor_peptide = max(enumerate(suffixes), key=lambda item: len(item[1]))
    start = donor_peptide.index("M")
    donor_peptide = donor_peptide[start:]
    phase_to_acceptor = (phase - len(donor)) % 3
    model = dict(blocks=blocks, modal_path_reads=support, frame_in_reconstructed_donor=phase,
                 acceptor_bases_before_first_full_codon=phase_to_acceptor,
                 donor_peptide=donor_peptide, candidates=[])
    for c in candidates:
        if c["bin"][:2] != CHR10:
            continue
        canonical = [row for row in c["canonical"] if row["donor"] == 31707669]
        if not canonical:
            continue
        probe = canonical[0]
        boundary = probe["acceptor"]
        chrom, strand = c["bin"][3:5]
        paths = co.Counter()
        for read in c["reads"]:
            path = exon_blocks(read["b"])
            start, end = path[0]
            path[0] = (boundary, end) if strand == "+" else (start, boundary)
            if path[0][0] <= path[0][1]:
                paths[tuple(path)] += 1
        # Favor common CIGAR exon structure, resolving ties by longest coverage.
        path = max(paths, key=lambda item: (paths[item], sum(b-a+1 for a,b in item)))
        contiguous = [(boundary, boundary+500) if strand == "+" else (boundary-500, boundary)]
        models = {}
        for label, exons in [("ont_exons", path), ("contiguous_501nt", contiguous)]:
            acceptor = exon_sequence(chrom, strand, exons)
            carry = (len(donor) - phase) % 3
            coding = donor[len(donor)-carry:] + acceptor
            peptide, stop, _ = translate(coding).partition("*")
            motifs = [(m.start()+1, m.group()) for m in C2H2.finditer(peptide)]
            models[label] = dict(exons=exons, translated=peptide, stop_observed=bool(stop), c2h2=motifs)
        model["candidates"].append(dict(id=c["id"], chrom=chrom, strand=strand,
                                         acceptor=boundary, models=models))
    (RESULTS / "stage1b_translation.json").write_text(json.dumps(model, indent=2) + "\n")


def main():
    groups = split_reads()
    selected = [(key, reads) for key, reads in groups.items() if len(reads) >= 2 or
                (key[:2] == CHR10 and abs(key[2]-31707669) <= 30)]
    selected.sort(key=lambda item: (-len(item[1]), item[0]))
    candidates, probes = [], []
    for key, reads in selected:
        cid = f"J{len(candidates)+1:02d}"
        raw, canonical, explicit = refine(key, reads)
        candidates.append(dict(id=cid, bin=key, reads=reads, raw=raw,
                               canonical=canonical, explicit=explicit))
        for label, row in [("raw", raw), ("specified", explicit), *[
                (f"gtag{i:02d}", hit) for i, hit in enumerate(canonical, 1)]]:
            if row is None:
                continue
            probes.append([f"{cid}.{label}", "candidate", *key[:2], row["donor"],
                           *key[3:5], row["acceptor"], row["motif"], row["probe"], row["probe_rc"]])
    # Pair the representative donor anchors with different, observed acceptor anchors.
    # Do not reuse any observed pair, identical sequence or reverse-complement equivalent.
    used = {row[9] for row in probes} | {row[10] for row in probes}
    representatives = [(c, c["explicit"] or (c["canonical"] or [c["raw"]])[0])
                       for c in candidates if len(c["reads"]) >= 2]
    observed_loci = {(key[0], key[1], key[3], key[4], r["donor"], r["acceptor"])
                     for key, reads in groups.items() for r in reads}
    for n, (c, source) in enumerate(representatives):
        for offset in range(1, len(representatives)):
            target, partner = representatives[(n+offset) % len(representatives)]
            if any((dc, ds, ac, strand) == (*c["bin"][:2], *target["bin"][3:5]) and
                   abs(dp-source["donor"]) <= 15 and abs(ap-partner["acceptor"]) <= 15
                   for dc, ds, ac, strand, dp, ap in observed_loci):
                continue
            seq = source["probe"][:15] + partner["probe"][15:]
            if seq in used:
                continue
            used.update([seq, revcomp(seq)])
            probes.append([f'C{n+1:02d}.{c["id"]}-{target["id"]}', "scrambled",
                           *c["bin"][:2], source["donor"], *target["bin"][3:5],
                           partner["acceptor"], "shuffled", seq, revcomp(seq)])
            break
    (RESULTS / "stage1b_ont.json").write_text(json.dumps(candidates, indent=2) + "\n")
    candidate_translation(candidates)
    with (RESULTS / "stage1b_probes.tsv").open("w") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["id", "class", "donor_chrom", "donor_strand", "donor_exonic",
                         "acceptor_chrom", "acceptor_strand", "acceptor_exonic",
                         "motif", "probe_5to3", "probe_rc"])
        writer.writerows(probes)
    print(f"{sum(len(c['reads']) >= 2 for c in candidates)} recurrent bins; "
          f"{len(candidates)} expanded bins; {len(probes)} probe rows")


if __name__ == "__main__":
    main()
