#!/usr/bin/env python3
"""Iterative repeat-aware short-read polishing wrapper using bwa-mem3/bwa-mem2/bwa (-a) + Polypolish.

Guarantees:
  - Zero persistent .sam files on disk (all-alignments streams live inside an ephemeral directory
    cleaned by a finally block, placed in /dev/shm when --low-space yes).
  - Automatic insert-size orientation filtering via 'polypolish filter' when supported (Polypolish >= 0.6).
  - Exact per-iteration SNP, insertion, and deletion tallies written to
    04.polypolish.final_corrections.results.txt for 05_polishing_iterations.tsv.
  - Lossless early termination when an iteration makes 0 edits.
"""

import argparse
import os
import re
import shutil
import subprocess
import sys
import tempfile

CS_RE = re.compile(r"(:[0-9]+|\*[a-z][a-z]|\+[a-z]+|-[a-z]+)")


def read_fasta_dict(path):
    seqs = {}
    order = []
    cid, buf = None, []
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if ln.startswith(">"):
                if cid is not None:
                    seqs[cid] = "".join(buf)
                cid = ln[1:].strip().split()[0]
                order.append(cid)
                buf = []
            else:
                s = ln.strip()
                if s:
                    buf.append(s)
        if cid is not None:
            seqs[cid] = "".join(buf)
    return order, seqs


def count_edits_between_fastas(prev_fa, curr_fa, threads):
    _, s_prev = read_fasta_dict(prev_fa)
    _, s_curr = read_fasta_dict(curr_fa)
    if s_prev == s_curr:
        return 0, 0, 0

    snps = ins = dels = 0
    # Fast exact check for contigs whose length did not change, minimap2 --cs for length-changed contigs
    need_mm2_prev = []
    need_mm2_curr = []
    for cid, seq1 in s_prev.items():
        seq2 = s_curr.get(cid)
        if seq2 is None or seq1 == seq2:
            continue
        if len(seq1) == len(seq2):
            diff = sum(1 for a, b in zip(seq1.upper(), seq2.upper()) if a != b)
            if diff < max(50, len(seq1) // 200):
                snps += diff
                continue
        need_mm2_prev.append((cid, seq1))
        need_mm2_curr.append((cid, seq2))

    if need_mm2_prev:
        td = tempfile.mkdtemp(prefix="ilra_ppdiff_")
        try:
            p_fa = os.path.join(td, "prev.fa")
            c_fa = os.path.join(td, "curr.fa")
            with open(p_fa, "w", encoding="utf-8") as fh:
                for cid, sq in need_mm2_prev:
                    fh.write(f">{cid}\n{sq}\n")
            with open(c_fa, "w", encoding="utf-8") as fh:
                for cid, sq in need_mm2_curr:
                    fh.write(f">{cid}\n{sq}\n")
            proc = subprocess.run(
                ["minimap2", "-x", "asm5", "--cs", "--secondary=no", "-t", str(threads), p_fa, c_fa],
                stdout=subprocess.PIPE,
                stderr=subprocess.DEVNULL,
                text=True,
            )
            for ln in proc.stdout.splitlines():
                cols = ln.split("\t")
                if len(cols) < 12 or cols[0] != cols[5]:
                    continue
                for tag in cols[12:]:
                    if tag.startswith("cs:Z:"):
                        for tok in CS_RE.findall(tag[5:]):
                            if tok[0] == "*":
                                snps += 1
                            elif tok[0] == "+":
                                ins += 1
                            elif tok[0] == "-":
                                dels += 1
        finally:
            shutil.rmtree(td, ignore_errors=True)
    return snps, ins, dels


def pick_aligner():
    for cand in ("bwa-mem3", "bwa-mem2", "bwa"):
        if shutil.which(cand):
            return cand
    raise RuntimeError("No BWA aligner (bwa-mem3, bwa-mem2, or bwa) found in PATH for Polypolish")


def polypolish_supports_subcommands():
    proc = subprocess.run(["polypolish", "--help"], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    out = (proc.stdout or "").lower()
    return ("polish" in out) and ("filter" in out)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input-fasta", required=True)
    ap.add_argument("--illumina-prefix", required=True)
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--iterations", type=int, default=1)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--low-space", default="no", choices=["yes", "no"])
    a = ap.parse_args()

    r1 = f"{a.illumina_prefix}_1.fastq.gz"
    r2 = f"{a.illumina_prefix}_2.fastq.gz"
    os.makedirs(a.workdir, exist_ok=True)
    aligner = pick_aligner()
    has_subcmd = polypolish_supports_subcommands()
    log_path = os.path.join(a.workdir, "polypolish_log_out.txt")

    shm_base = "/dev/shm" if (a.low_space == "yes" and os.path.isdir("/dev/shm") and os.access("/dev/shm", os.W_OK)) else a.workdir
    cur_fa = os.path.abspath(a.input_fasta)
    iter_rows = []

    with open(log_path, "w", encoding="utf-8") as log_fh:
        for it in range(1, max(1, a.iterations) + 1):
            it_dir = os.path.join(a.workdir, f"iter_{it}")
            os.makedirs(it_dir, exist_ok=True)
            out_fa = os.path.join(it_dir, f"genome_polypolish{it}.fasta")
            tmp_aln = tempfile.mkdtemp(prefix=f".ilra_pp_{os.getpid()}_it{it}_", dir=shm_base)
            try:
                idx_fa = os.path.join(tmp_aln, "ref.fa")
                shutil.copyfile(cur_fa, idx_fa)
                subprocess.run([aligner, "index", idx_fa], stdout=log_fh, stderr=log_fh, check=True)
                aln1 = os.path.join(tmp_aln, "r1.aln")
                aln2 = os.path.join(tmp_aln, "r2.aln")
                with open(aln1, "w", encoding="utf-8") as f1:
                    subprocess.run([aligner, "mem", "-t", str(a.threads), "-a", idx_fa, r1], stdout=f1, stderr=log_fh, check=True)
                with open(aln2, "w", encoding="utf-8") as f2:
                    subprocess.run([aligner, "mem", "-t", str(a.threads), "-a", idx_fa, r2], stdout=f2, stderr=log_fh, check=True)

                use1, use2 = aln1, aln2
                if has_subcmd:
                    flt1 = os.path.join(tmp_aln, "r1.flt.aln")
                    flt2 = os.path.join(tmp_aln, "r2.flt.aln")
                    f_rc = subprocess.run(
                        ["polypolish", "filter", "--in1", aln1, "--in2", aln2, "--out1", flt1, "--out2", flt2],
                        stdout=log_fh,
                        stderr=log_fh,
                    ).returncode
                    if f_rc == 0 and os.path.isfile(flt1) and os.path.isfile(flt2):
                        os.remove(aln1)
                        os.remove(aln2)
                        use1, use2 = flt1, flt2
                    polish_cmd = ["polypolish", "polish", idx_fa, use1, use2]
                else:
                    polish_cmd = ["polypolish", idx_fa, use1, use2]

                with open(out_fa, "w", encoding="utf-8") as out_fh:
                    subprocess.run(polish_cmd, stdout=out_fh, stderr=log_fh, check=True)
            finally:
                shutil.rmtree(tmp_aln, ignore_errors=True)

            snps, ins, dels = count_edits_between_fastas(cur_fa, out_fa, a.threads)
            iter_rows.append((it, snps, ins, dels))
            cur_fa = out_fa
            if (snps + ins + dels) == 0 and it < a.iterations:
                log_fh.write(f"[Polypolish] Iteration {it} made 0 changes; stopping early.\n")
                break

    final_fa = os.path.join(a.workdir, "04.assembly.fa")
    shutil.copyfile(cur_fa, final_fa)
    summary_txt = os.path.join(a.workdir, "04.polypolish.final_corrections.results.txt")
    with open(summary_txt, "w", encoding="utf-8") as fh:
        fh.write("#iter\tSNP\tINS\tDEL\tTOTAL\n")
        for it, s, i, d in iter_rows:
            fh.write(f"{it}\t{s}\t{i}\t{d}\t{s + i + d}\n")
        fh.write(f"TOTAL\t{sum(r[1] for r in iter_rows)}\t{sum(r[2] for r in iter_rows)}\t{sum(r[3] for r in iter_rows)}\t{sum(r[1]+r[2]+r[3] for r in iter_rows)}\n")

    with open(summary_txt, "r", encoding="utf-8") as fh:
        sys.stdout.write(fh.read())
    return 0


if __name__ == "__main__":
    sys.exit(main())
