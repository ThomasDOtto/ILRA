#!/usr/bin/env python3
"""Repeat-safe Step 2a containment and terminal-overlap engine using minimap2 -x asm5.

Avoids O(N^2) self-MegaBLAST repeat explosions on large / retrotransposon-rich genomes
(e.g. 300+ Mbp genomes with >60% LTR/Gypsy elements) while producing the exact 14-column
comp.self1.blast.length, 02.ListContained.txt, List.Contained.fofn, 02.assembly.fa, and
Blast.merge.blast.length artifacts expected by Step 2b ILRA.findoverlaps_ver3.pl.
"""

import argparse
import os
import re
import subprocess
import sys

CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")


def parse_paf_stats(parts):
    """Extract (pident, aln_len, mismatch, gapopen) from PAF line with -c tags."""
    matches = int(parts[9])
    blen = int(parts[10])
    nm = None
    cg = None
    for tag in parts[12:]:
        if tag.startswith("NM:i:"):
            try:
                nm = int(tag[5:])
            except ValueError:
                pass
        elif tag.startswith("cg:Z:"):
            cg = tag[5:]
    gapopen = 0
    indel_bp = 0
    if cg:
        for length_s, op in CIGAR_RE.findall(cg):
            if op in ("I", "D"):
                gapopen += 1
                indel_bp += int(length_s)
    if nm is not None and blen > 0:
        mismatch = max(0, nm - indel_bp)
        pident = 100.0 * max(0, blen - nm) / float(blen)
    else:
        mismatch = max(0, blen - matches)
        pident = (100.0 * matches / float(blen)) if blen > 0 else 0.0
    return pident, blen, mismatch, gapopen


def merge_intervals_len(ivs):
    if not ivs:
        return 0
    ivs.sort()
    cs, ce = ivs[0]
    tot = 0
    for s, e in ivs[1:]:
        if s <= ce + 1:
            if e > ce:
                ce = e
        else:
            tot += ce - cs + 1
            cs, ce = s, e
    tot += ce - cs + 1
    return tot


def write_filtered_fasta(in_fa, exclude_ids, out_fa):
    skip = False
    with open(in_fa, "r", encoding="utf-8", errors="replace") as fin, open(out_fa, "w", encoding="utf-8") as fout:
        for ln in fin:
            if ln.startswith(">"):
                cid = ln[1:].strip().split()[0]
                skip = cid in exclude_ids
            if not skip:
                fout.write(ln)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input-fasta", required=True)
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--overlap-identity", type=float, default=99.0)
    ap.add_argument("--overlap-length", type=int, default=2000)
    ap.add_argument("--overlap-fraction", type=float, default=90.0)
    ap.add_argument("--end-window", type=int, default=5000)
    a = ap.parse_args()

    os.makedirs(a.workdir, exist_ok=True)
    log_path = os.path.join(a.workdir, "minimap2_step2a_log_out.txt")
    blast_len_path = os.path.join(a.workdir, "comp.self1.blast.length")

    # Read contig lengths
    contig_lens = {}
    cur_id = None
    cur_len = 0
    with open(a.input_fasta, "r", encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if ln.startswith(">"):
                if cur_id is not None:
                    contig_lens[cur_id] = cur_len
                cur_id = ln[1:].strip().split()[0]
                cur_len = 0
            else:
                cur_len += len(ln.strip())
        if cur_id is not None:
            contig_lens[cur_id] = cur_len

    # Stream minimap2 -x asm5 -X -c and retain:
    #   (a) containment coverage intervals for shorter contigs in RAM (O(N_contigs) memory)
    #   (b) terminal/near-terminal or full-contig hits in comp.self1.blast.length (both (q,t) and mirror (t,q))
    contained_ivs = {}
    end_w = max(a.end_window, 2000)

    cmd = ["minimap2", "-x", "asm5", "-X", "-c", "-t", str(a.threads), a.input_fasta, a.input_fasta]
    with open(log_path, "w", encoding="utf-8") as log_fh, open(blast_len_path, "w", encoding="utf-8") as bl_fh:
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=log_fh, text=True)
        assert proc.stdout is not None
        for line in proc.stdout:
            line = line.rstrip("\n")
            if not line:
                continue
            parts = line.split("\t")
            if len(parts) < 12:
                continue
            qname, tname = parts[0], parts[5]
            if qname == tname:
                continue
            qlen, qs0, qe0, strand = int(parts[1]), int(parts[2]), int(parts[3]), parts[4]
            tlen, ts0, te0 = int(parts[6]), int(parts[7]), int(parts[8])
            pident, blen, mismatch, gapopen = parse_paf_stats(parts)
            # Match ILRA's strict > cutoffs (awk '$3 > overlap_identity && $4 > overlap_length')
            if not (pident > a.overlap_identity and blen > a.overlap_length):
                continue

            q_s1, q_e1 = qs0 + 1, qe0
            t_s1_pos, t_e1_pos = ts0 + 1, te0
            if strand == "+":
                s_start_fwd, s_end_fwd = t_s1_pos, t_e1_pos
                s_start_rev, s_end_rev = q_s1, q_e1
            else:
                # Reverse-complement hit: BLAST -outfmt 6 encodes reverse strand with s_start > s_end
                s_start_fwd, s_end_fwd = t_e1_pos, t_s1_pos
                s_start_rev, s_end_rev = q_e1, q_s1

            # Record containment intervals whenever one contig is strictly shorter than the other
            if qlen < tlen:
                contained_ivs.setdefault(qname, []).append((q_s1, q_e1))
            elif tlen < qlen:
                contained_ivs.setdefault(tname, []).append((t_s1_pos, t_e1_pos))

            # Only emit rows to disk if at least one end lies within end_w of a contig boundary
            # (internal mid-chromosome TE repeats cannot form terminal overlaps or full-contig containments)
            q_near_end = (q_s1 <= end_w) or (q_e1 >= qlen - end_w)
            t_near_end = (t_s1_pos <= end_w) or (t_e1_pos >= tlen - end_w)
            if q_near_end or t_near_end:
                bitscore = int(round(blen * 1.8))
                bl_fh.write(
                    f"{qname}\t{tname}\t{pident:.2f}\t{blen}\t{mismatch}\t{gapopen}\t"
                    f"{q_s1}\t{q_e1}\t{s_start_fwd}\t{s_end_fwd}\t0.0\t{bitscore}\t{qlen}\t{tlen}\n"
                )
                bl_fh.write(
                    f"{tname}\t{qname}\t{pident:.2f}\t{blen}\t{mismatch}\t{gapopen}\t"
                    f"{t_s1_pos}\t{t_e1_pos}\t{s_start_rev}\t{s_end_rev}\t0.0\t{bitscore}\t{tlen}\t{qlen}\n"
                )
        rc = proc.wait()
        if rc != 0:
            raise RuntimeError(f"minimap2 -x asm5 exited with code {rc} (see {log_path})")

    # Write 02.ListContained.txt and List.Contained.fofn
    list_contained_txt = os.path.join(a.workdir, "02.ListContained.txt")
    list_contained_fofn = os.path.join(a.workdir, "List.Contained.fofn")
    contained_set = set()
    with open(list_contained_txt, "w", encoding="utf-8") as ltxt, open(list_contained_fofn, "w", encoding="utf-8") as lfofn:
        for cid in sorted(contained_ivs):
            clen = contig_lens.get(cid, 1)
            cov_bp = merge_intervals_len(contained_ivs[cid])
            pct = int(cov_bp * 100 // max(1, clen))
            ltxt.write(f"{cid}\t{clen}\t{cov_bp}\t{pct}\n")
            if pct > a.overlap_fraction:
                contained_set.add(cid)
                lfofn.write(f"{cid}\n")

    # Write 02.assembly.fa and Blast.merge.blast.length
    out_asm02 = os.path.join(a.workdir, "02.assembly.fa")
    write_filtered_fasta(a.input_fasta, contained_set, out_asm02)

    merge_blast_path = os.path.join(a.workdir, "Blast.merge.blast.length")
    with open(blast_len_path, "r", encoding="utf-8") as fin, open(merge_blast_path, "w", encoding="utf-8") as fout:
        for ln in fin:
            cols = ln.split("\t", 3)
            if len(cols) >= 2 and cols[0] not in contained_set and cols[1] not in contained_set:
                fout.write(ln)

    return 0


if __name__ == "__main__":
    sys.exit(main())
