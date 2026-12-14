#!/usr/bin/env python3
"""Pre-Step-4 short-read vs. assembly divergence & sample-swap guard.

Samples up to --max-pairs paired-end Illumina reads, aligns them to the pre-polishing
assembly with minimap2 -ax sr --secondary=no, and checks for:
  1) Low mapping rate (< 70% mapped -> heavy host/contaminant DNA or wrong organism)
  2) High substitution divergence (> 1.0% substitution mismatch on MAPQ>=10 primary reads ->
     wrong-isolate / barcode mix-up, e.g. 1.34% divergence where short-read polishing
     destructively deletes lineage-specific sequence)
  3) Large uncovered assembly fraction (> 15% uncovered contigs from Step 2b if available)

Exits 0 cleanly (or 2 when --mode abort and an anomaly threshold is breached).
"""

import argparse
import csv
import gzip
import os
import re
import subprocess
import sys

CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")


def sample_interleaved_fastq(r1_path, r2_path, max_pairs, out_fq):
    opener1 = gzip.open if r1_path.endswith(".gz") else open
    opener2 = gzip.open if r2_path.endswith(".gz") else open
    pairs = 0
    with opener1(r1_path, "rt", encoding="utf-8", errors="replace") as f1, opener2(
        r2_path, "rt", encoding="utf-8", errors="replace"
    ) as f2, open(out_fq, "w", encoding="utf-8") as out:
        while pairs < max_pairs:
            h1 = f1.readline()
            if not h1:
                break
            s1, p1, q1 = f1.readline(), f1.readline(), f1.readline()
            h2 = f2.readline()
            if not h2:
                break
            s2, p2, q2 = f2.readline(), f2.readline(), f2.readline()
            if not q1 or not q2:
                break
            id1 = h1[1:].strip().split()[0]
            id2 = h2[1:].strip().split()[0]
            if not id1.endswith("/1"):
                id1 = id1.rstrip("/") + "/1"
            if not id2.endswith("/2"):
                id2 = id2.rstrip("/") + "/2"
            out.write(f"@{id1}\n{s1}+\n{q1}@{id2}\n{s2}+\n{q2}")
            pairs += 1
    return pairs


def fasta_total_bp(path):
    if not path or not os.path.isfile(path):
        return 0
    tot = 0
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if not ln.startswith(">"):
                tot += len(ln.strip())
    return tot


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--assembly", required=True)
    ap.add_argument("--illumina-prefix", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--mode", default="warn", choices=["warn", "abort", "off"])
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--max-pairs", type=int, default=50000)
    ap.add_argument("--min-mapped-pct", type=float, default=70.0)
    ap.add_argument("--max-divergence-pct", type=float, default=1.0)
    ap.add_argument("--max-uncovered-pct", type=float, default=15.0)
    a = ap.parse_args()

    if a.mode == "off":
        return 0

    r1 = f"{a.illumina_prefix}_1.fastq.gz"
    r2 = f"{a.illumina_prefix}_2.fastq.gz"
    if not (os.path.isfile(a.assembly) and os.path.isfile(r1) and os.path.isfile(r2)):
        return 0

    tables_dir = os.path.join(a.outdir, "QC_and_others", "tables")
    os.makedirs(tables_dir, exist_ok=True)
    tmp_fq = os.path.join(tables_dir, f".guard_sample_{os.getpid()}.fq")
    try:
        n_pairs = sample_interleaved_fastq(r1, r2, a.max_pairs, tmp_fq)
        if n_pairs == 0:
            return 0
        cmd = ["minimap2", "-ax", "sr", "--eqx", "-p", "0.8", "--secondary=no", "-t", str(a.threads), a.assembly, tmp_fq]
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
        total_reads = 0
        mapped_reads = 0
        q30_aligned_bp = 0
        q30_subst_mm = 0
        all_aligned_bp = 0
        all_subst_mm = 0
        assert proc.stdout is not None
        for ln in proc.stdout:
            if ln.startswith("@"):
                continue
            cols = ln.rstrip("\n").split("\t")
            if len(cols) < 11:
                continue
            flag = int(cols[1])
            if flag & 0x900:  # secondary or supplementary
                continue
            total_reads += 1
            if flag & 0x4:
                continue
            mapped_reads += 1
            mapq = int(cols[4])
            cigar = cols[5]
            qual = cols[10]
            if mapq >= 10 and cigar != "*":
                has_qual = qual != "*"
                qlen = len(qual)
                qpos = 0
                for l_s, op in CIGAR_RE.findall(cigar):
                    ln_i = int(l_s)
                    if op in ("=", "X"):
                        all_aligned_bp += ln_i
                        if op == "X":
                            all_subst_mm += ln_i
                        if has_qual and qpos + ln_i <= qlen:
                            is_mm = (op == "X")
                            for i in range(qpos, qpos + ln_i):
                                if ord(qual[i]) >= 63:  # Phred+33 >= Q30
                                    q30_aligned_bp += 1
                                    if is_mm:
                                        q30_subst_mm += 1
                        qpos += ln_i
                    elif op in ("I", "S", "M"):
                        qpos += ln_i
        proc.wait()
    finally:
        if os.path.exists(tmp_fq):
            os.remove(tmp_fq)

    hq_aligned_bp = q30_aligned_bp if q30_aligned_bp >= 10000 else all_aligned_bp
    hq_subst_mm = q30_subst_mm if q30_aligned_bp >= 10000 else all_subst_mm
    mapped_pct = (100.0 * mapped_reads / total_reads) if total_reads > 0 else 0.0
    div_pct = (100.0 * hq_subst_mm / hq_aligned_bp) if hq_aligned_bp > 0 else 0.0

    asm_bp = fasta_total_bp(a.assembly)
    notcov_fa = os.path.join(a.outdir, "2.MegaBLAST", "notcovered_OUT.fasta")
    notcov_bp = fasta_total_bp(notcov_fa) if os.path.isfile(notcov_fa) else 0
    uncov_pct = (100.0 * notcov_bp / (asm_bp + notcov_bp)) if (asm_bp + notcov_bp) > 0 else 0.0

    reasons = []
    if total_reads >= 200 and mapped_pct < a.min_mapped_pct:
        reasons.append(
            f"low Illumina mapping rate ({mapped_pct:.1f}% < {a.min_mapped_pct:.1f}%; possible heavy host/foreign DNA in reads)"
        )
    if hq_aligned_bp >= 10000 and div_pct > a.max_divergence_pct:
        reasons.append(
            f"high short-read substitution divergence ({div_pct:.2f}% > {a.max_divergence_pct:.2f}%; possible wrong-isolate / sample swap)"
        )
    if uncov_pct > a.max_uncovered_pct:
        reasons.append(
            f"{uncov_pct:.1f}% of draft assembly bp lacked short-read coverage in Step 2b (> {a.max_uncovered_pct:.1f}%)"
        )

    status = "WARNING" if reasons else "OK"
    detail = "; ".join(reasons) if reasons else "Short-read library matches assembly cleanly"

    out_tsv = os.path.join(tables_dir, "05b_polishing_guard.tsv")
    with open(out_tsv, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(
            fh,
            fieldnames=[
                "Sampled_Reads",
                "Mapped_pct",
                "Substitution_Divergence_pct",
                "Uncovered_Assembly_pct",
                "Status",
                "Assessment",
            ],
            delimiter="\t",
        lineterminator="\n",
        )
        w.writeheader()
        w.writerow({
            "Sampled_Reads": total_reads,
            "Mapped_pct": f"{mapped_pct:.2f}",
            "Substitution_Divergence_pct": f"{div_pct:.3f}",
            "Uncovered_Assembly_pct": f"{uncov_pct:.2f}",
            "Status": status,
            "Assessment": detail,
        })

    if reasons:
        msg = (
            f"\n*** WARNING [Step 4 Polishing Divergence Guard]: {detail}.\n"
            f"    Polishing a draft assembly with reads from a divergent isolate can delete or corrupt strain-specific loci.\n"
        )
        sys.stderr.write(msg)
        if a.mode == "abort":
            sys.stderr.write("    Aborting before Step 4 because -S4g / polishing_guard='abort' is set.\n")
            return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
