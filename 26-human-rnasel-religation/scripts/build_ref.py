#!/usr/bin/env python3
"""Build a canonical 1-transcript-per-gene human protein-coding mRNA reference from GENCODE v44."""
import gzip
import re
import sys

IN_FA = "./data/gencode.v44.pc_transcripts.fa.gz"
OUT_FA = "./data/canonical_pc.fa"
OUT_TSV = "./data/canonical_pc_cds.tsv"

def main():
    best = {}  # gene -> (cds_len, tx_len, tx_id, gene, cds_start, cds_end, seq)
    cur_hdr = None
    cur_seq = []

    def flush(hdr, seq_parts):
        if not hdr:
            return
        fields = hdr[1:].strip().split("|")
        if len(fields) < 7:
            return
        tx_id = fields[0]
        gene = fields[5]
        # Find CDS:start-end
        cds_m = None
        for f in fields:
            if f.startswith("CDS:"):
                cds_m = f[4:]
                break
        if not cds_m:
            return
        s, e = map(int, cds_m.split("-"))
        cds_start = s - 1  # 0-based inclusive
        cds_end = e        # 0-based exclusive
        seq = "".join(seq_parts).upper()
        cds_len = cds_end - cds_start
        tx_len = len(seq)
        # Verify start codon ATG and valid length
        if cds_len < 90 or cds_end > tx_len:
            return
        has_atg = 1 if seq[cds_start:cds_start+3] == "ATG" else 0
        key = (has_atg, cds_len, tx_len)
        prev = best.get(gene)
        if prev is None or key > prev[0]:
            best[gene] = (key, tx_id, gene, cds_start, cds_end, seq)

    with gzip.open(IN_FA, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                flush(cur_hdr, cur_seq)
                cur_hdr = line
                cur_seq = []
            else:
                cur_seq.append(line.strip())
        flush(cur_hdr, cur_seq)

    with open(OUT_FA, "w") as fa, open(OUT_TSV, "w") as tsv:
        tsv.write("tx_id\tgene\ttx_len\tcds_start\tcds_end\n")
        for gene in sorted(best.keys()):
            _, tx_id, g, cs, ce, seq = best[gene]
            name = f"{gene}|{tx_id}"
            fa.write(f">{name}\n{seq}\n")
            tsv.write(f"{name}\t{g}\t{len(seq)}\t{cs}\t{ce}\n")

    print(f"Wrote {len(best)} canonical protein-coding transcripts to {OUT_FA}")

if __name__ == "__main__":
    main()
