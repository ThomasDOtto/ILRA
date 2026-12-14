#!/usr/bin/env python3
"""Reference-free meryl k=21 Merqury consensus QV, completeness %, and k-mer genome-size estimator.

Uses meryl (already bundled for Winnowmap) to compute:
  1) Exact Merqury consensus Phred QV = -10 * log10(1 - (1 - K_asmonly / K_total)^(1/k))
  2) Read k-mer completeness % on solid read k-mers (multiplicity > error-tail valley)
  3) Homozygous k-mer coverage peak & estimated genome size (bp) vs. assembled size ratio
     (exposing repeat collapse when Assembly_bp << Kmer_Genome_bp or uncollapsed haplotigs
     when Assembly_bp >> Kmer_Genome_bp).
"""

import argparse
import csv
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile


def parse_meryl_stats(meryl_db):
    """Return (distinct_kmers, total_kmer_instances) from 'meryl statistics'."""
    proc = subprocess.run(["meryl", "statistics", meryl_db], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    distinct = 0
    present = 0
    for ln in proc.stdout.splitlines():
        m_d = re.match(r"^\s*distinct:?\s+([0-9]+)\b", ln)
        if m_d and distinct == 0:
            distinct = int(m_d.group(1))
            continue
        m_p = re.match(r"^\s*present:?\s+([0-9]+)\b", ln)
        if m_p and present == 0:
            present = int(m_p.group(1))
            continue
    return distinct, present


def find_valley_and_peak(histo_text):
    pts = []
    for ln in histo_text.splitlines():
        cols = ln.strip().split()
        if len(cols) >= 2 and cols[0].isdigit() and cols[1].isdigit():
            c, n = int(cols[0]), int(cols[1])
            if c >= 1:
                pts.append((c, n))
    if len(pts) < 3:
        return 1, 0, 0
    post_single_vol = sum(c * n for c, n in pts if 2 <= c <= 1000)
    if post_single_vol <= 0:
        return 1, 0, 0
    # Error valley must occur at multiplicity <= 15 and precede a real homozygous coverage peak
    # (not a shot-noise wiggle in the >=25x organelle tail of a low-coverage <10x dataset)
    cand_valley = None
    for i in range(1, len(pts) - 1):
        c_i, n_i = pts[i]
        if c_i > 15:
            break
        if n_i <= pts[i - 1][1] and pts[i + 1][1] > n_i:
            cand_valley = (c_i, n_i)
            break
    if cand_valley is None:
        return 1, 0, 0
    valley_c, valley_n = cand_valley
    solid = [(c, n) for c, n in pts if c > valley_c]
    if not solid:
        return 1, 0, 0
    window = [(c, n) for c, n in solid if c <= 500] or solid
    peak_c, peak_n = max(window, key=lambda x: x[1])
    if peak_c <= valley_c or peak_n < int(valley_n * 1.15) or (peak_c * peak_n) < (0.008 * post_single_vol):
        return 1, 0, 0
    solid_vol = sum(c * n for c, n in solid if c <= max(peak_c * 200, 10000))
    est_bp = int(round(solid_vol / float(peak_c))) if peak_c >= 4 else 0
    return valley_c, peak_c, est_bp


def fasta_bp(path):
    tot = 0
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if not ln.startswith(">"):
                tot += len(ln.strip())
    return tot


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--assembly", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--illumina-prefix", default="")
    ap.add_argument("--long-reads", default="")
    ap.add_argument("--kmer", type=int, default=21)
    ap.add_argument("--threads", type=int, default=8)
    a = ap.parse_args()

    if not shutil.which("meryl") or not os.path.isfile(a.assembly):
        return 0

    read_inputs = []
    read_source = ""
    r1 = f"{a.illumina_prefix}_1.fastq.gz" if a.illumina_prefix else ""
    r2 = f"{a.illumina_prefix}_2.fastq.gz" if a.illumina_prefix else ""
    if r1 and os.path.isfile(r1) and os.path.isfile(r2):
        read_inputs = [r1, r2]
        read_source = "Illumina_PE"
    elif a.long_reads and os.path.isfile(a.long_reads):
        read_inputs = [a.long_reads]
        read_source = "Long_Reads"
    if not read_inputs:
        return 0

    stats_dir = os.path.join(a.outdir, "7.Stats")
    os.makedirs(stats_dir, exist_ok=True)
    tmpdir = tempfile.mkdtemp(prefix="ilra_meryl_", dir=stats_dir)
    k = a.kmer
    asm_bp = fasta_bp(a.assembly)
    rows = []
    try:
        asm_db = os.path.join(tmpdir, "asm.meryl")
        reads_db = os.path.join(tmpdir, "reads.meryl")
        asmonly_db = os.path.join(tmpdir, "asmonly.meryl")

        r1_rc = subprocess.run(
            ["meryl", "count", f"k={k}", f"threads={a.threads}", "memory=4", "output", asm_db, a.assembly],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        ).returncode
        r2_rc = subprocess.run(
            ["meryl", "count", f"k={k}", f"threads={a.threads}", "memory=4", "output", reads_db] + read_inputs,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        ).returncode
        if r1_rc != 0 or r2_rc != 0:
            return 0

        subprocess.run(
            ["meryl", "difference", f"threads={a.threads}", "output", asmonly_db, asm_db, reads_db],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
            check=True,
        )
        asm_dist, k_total = parse_meryl_stats(asm_db)
        _, k_only = parse_meryl_stats(asmonly_db)
        if k_total == 0 and asm_dist > 0:
            k_total = asm_dist

        if k_total > 0:
            if k_only == 0:
                qv_str = ">70.0 (0 asm-only k-mers)"
                err_str = "0.000000"
                qv_status = "OK"
            else:
                surv = max(1e-12, 1.0 - (k_only / float(k_total)))
                err = max(1e-12, 1.0 - (surv ** (1.0 / k)))
                qv = -10.0 * math.log10(err)
                qv_str = f"{qv:.2f}"
                err_str = f"{err:.6e}"
                qv_status = "WARNING" if qv < 30.0 else "OK"
            rows.append(("Meryl_k21_Consensus_QV", qv_str, qv_status, f"Merqury Phred consensus accuracy ({read_source} k={k}; QV 40 = 1 err/10 kb, QV 60 = 1 err/1 Mb)"))
            rows.append(("Meryl_k21_Estimated_Base_Error_Rate", err_str, qv_status, f"Assembly-only k-mers: {k_only:,} / {k_total:,}"))

        h_proc = subprocess.run(["meryl", "histogram", reads_db], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
        valley_c, peak_c, est_bp = find_valley_and_peak(h_proc.stdout or "")

        solid_db = os.path.join(tmpdir, "solid.meryl")
        shared_db = os.path.join(tmpdir, "shared.meryl")
        subprocess.run(
            ["meryl", "greater-than", str(max(1, valley_c)), f"threads={a.threads}", "output", solid_db, reads_db],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        subprocess.run(
            ["meryl", "intersect", f"threads={a.threads}", "output", shared_db, solid_db, asm_db],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        solid_dist, _ = parse_meryl_stats(solid_db)
        shared_dist, _ = parse_meryl_stats(shared_db)
        if solid_dist > 0:
            comp_pct = 100.0 * shared_dist / float(solid_dist)
            comp_st = "WARNING" if comp_pct < 80.0 else "OK"
            rows.append(("Meryl_k21_Completeness_pct", f"{comp_pct:.2f}", comp_st, f"Solid {read_source} k-mers (>{valley_c}x) present in assembly ({shared_dist:,}/{solid_dist:,})"))

        if est_bp > 0 and peak_c >= 4 and asm_bp > 0:
            ratio = asm_bp / float(est_bp)
            r_status = "NOTE" if (ratio < 0.70 or ratio > 1.35) else "OK"
            r_note = f"k-mer peak={peak_c}x; ratio <0.70 suggests repeat collapse or host reads, >1.35 suggests uncollapsed haplotigs"
            rows.append(("Meryl_k21_Spectrum_Genome_Size_bp", f"{est_bp:,}", "OK", f"Estimated from solid {read_source} k-mer volume / homozygous peak ({peak_c}x)"))
            rows.append(("Assembly_to_Kmer_Genome_Ratio", f"{ratio:.2f}", r_status, r_note))
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)

    if rows:
        out_tsv = os.path.join(stats_dir, "kmer_qv_metrics.tsv")
        with open(out_tsv, "w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=["Metric", "Value", "Status", "Notes"], delimiter="\t", lineterminator="\n")
            w.writeheader()
            for m, v, st, nt in rows:
                w.writerow({"Metric": m, "Value": v, "Status": st, "Notes": nt})
    return 0


if __name__ == "__main__":
    sys.exit(main())
