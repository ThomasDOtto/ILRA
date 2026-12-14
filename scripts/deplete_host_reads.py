#!/usr/bin/env python3
"""Deplete host DNA from paired Illumina (-I) and/or long reads (-c) before subsampling & assembly finishing.

Implements the two-stage host removal + target-reference rescue pattern validated on
94%-host apicomplexan HiFi libraries:
  1. Align reads to --host-ref with minimap2 (--secondary=no) and sum merged query intervals:
     aligned_frac = sum_merged(qend - qstart) / qlen  (avoids PAF col10/11 minimizer distortion without -c).
  2. When --target-ref (-r) is also provided and distinct from --host-ref, align candidate host reads to
     --target-ref and rescue any read/pair aligning >= max(0.50, min_frac) to the target organism.
  3. Stream retained reads through seqtk subseq + pigz, keeping paired-end R1/R2 synchronized.
  4. Write <outdir>/0.Read_QC/host_depletion_summary.tsv and print JSON/key=value paths for ILRA.sh.
"""

import argparse
import csv
import gzip
import os
import subprocess
import sys


def strip_mate(rid):
    rid = rid.split()[0]
    while len(rid) > 2 and rid[-2] == "/" and rid[-1] in ("1", "2"):
        rid = rid[:-2]
    return rid


def merged_query_fractions(ref_fa, reads_files, preset, threads):
    """Stream minimap2 PAF output and return {base_read_id: max_merged_aligned_query_fraction}."""
    cmd = ["minimap2", "-x", preset, "-t", str(threads), "--secondary=no", ref_fa] + list(reads_files)
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    intervals = {}
    qlens = {}
    assert proc.stdout is not None
    for line in proc.stdout:
        parts = line.split("\t", 12)
        if len(parts) < 12:
            continue
        qid = parts[0]
        try:
            qlen = int(parts[1])
            qs = int(parts[2])
            qe = int(parts[3])
        except ValueError:
            continue
        if qlen <= 0 or qe <= qs:
            continue
        qlens[qid] = qlen
        intervals.setdefault(qid, []).append((qs, qe))
    rc = proc.wait()
    if rc != 0:
        raise RuntimeError(f"minimap2 ({preset}) exited with code {rc}")

    base_frac = {}
    for qid, ivs in intervals.items():
        ivs.sort()
        ms, me = ivs[0]
        tot = 0
        for s, e in ivs[1:]:
            if s <= me:
                if e > me:
                    me = e
            else:
                tot += me - ms
                ms, me = s, e
        tot += me - ms
        frac = tot / float(qlens[qid])
        bid = strip_mate(qid)
        if frac > base_frac.get(bid, 0.0):
            base_frac[bid] = frac
    return base_frac


def count_and_write_keep_ids(reads_path, drop_base_ids, keep_ids_out, host_fastq_out=None):
    """Scan FASTA/FASTQ(.gz) once, writing exact raw IDs of kept records (and optional candidate host FASTQ)."""
    opener = gzip.open if reads_path.endswith(".gz") else open
    total = 0
    kept = 0
    dropped = 0
    h_out = open(host_fastq_out, "w", encoding="utf-8") if host_fastq_out else None
    try:
        with opener(reads_path, "rt", encoding="utf-8", errors="replace") as fh, open(
            keep_ids_out, "w", encoding="utf-8"
        ) as kfh:
            first = fh.readline()
            if not first:
                return 0, 0, 0
            is_fastq = first.startswith("@")
            fh_iter = iter(fh)
            if is_fastq:
                hdr = first
                while hdr:
                    seq = next(fh_iter, "")
                    plus = next(fh_iter, "")
                    qual = next(fh_iter, "")
                    raw_id = hdr[1:].strip().split()[0]
                    bid = strip_mate(raw_id)
                    total += 1
                    if bid in drop_base_ids:
                        dropped += 1
                        if h_out:
                            h_out.write(f"@{bid}\n{seq}{plus}{qual}")
                    else:
                        kept += 1
                        kfh.write(raw_id + "\n")
                    hdr = next(fh_iter, "")
            else:
                cur_raw = first[1:].strip().split()[0]
                cur_seq = []
                for ln in fh_iter:
                    if ln.startswith(">"):
                        total += 1
                        bid = strip_mate(cur_raw)
                        if bid in drop_base_ids:
                            dropped += 1
                            if h_out:
                                h_out.write(f">{bid}\n" + "".join(cur_seq))
                        else:
                            kept += 1
                            kfh.write(cur_raw + "\n")
                        cur_raw = ln[1:].strip().split()[0]
                        cur_seq = []
                    else:
                        cur_seq.append(ln)
                total += 1
                bid = strip_mate(cur_raw)
                if bid in drop_base_ids:
                    dropped += 1
                    if h_out:
                        h_out.write(f">{bid}\n" + "".join(cur_seq))
                else:
                    kept += 1
                    kfh.write(cur_raw + "\n")
    finally:
        if h_out:
            h_out.close()
    return total, kept, dropped


def extract_subset_gz(in_path, keep_ids_path, out_gz_path, threads, comp_level):
    p1 = subprocess.Popen(["seqtk", "subseq", in_path, keep_ids_path], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    with open(out_gz_path, "wb") as out_fh:
        p2 = subprocess.Popen(
            ["pigz", "-c", f"-{comp_level}", "-p", str(max(1, threads))],
            stdin=p1.stdout,
            stdout=out_fh,
        )
        if p1.stdout:
            p1.stdout.close()
        rc2 = p2.wait()
    rc1 = p1.wait()
    if rc1 != 0 or rc2 != 0:
        raise RuntimeError(f"seqtk/pigz extraction failed ({rc1}, {rc2}) for {in_path}")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--host-ref", required=True)
    ap.add_argument("--target-ref", default="")
    ap.add_argument("--illumina-prefix", default="")
    ap.add_argument("--long-reads", default="")
    ap.add_argument("--long-tech", default="pb", choices=["pb", "ont"])
    ap.add_argument("--min-frac", type=float, default=0.25)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--compression-level", type=int, default=6)
    a = ap.parse_args()

    qc_dir = os.path.join(a.outdir, "0.Read_QC")
    os.makedirs(qc_dir, exist_ok=True)
    do_rescue = bool(
        a.target_ref
        and os.path.isfile(a.target_ref)
        and os.path.realpath(a.target_ref) != os.path.realpath(a.host_ref)
    )
    rescue_cutoff = max(0.50, a.min_frac)

    summary_rows = []
    out_ill_prefix = a.illumina_prefix
    out_lr_path = a.long_reads

    # 1. Paired-end Illumina host depletion
    r1 = f"{a.illumina_prefix}_1.fastq.gz" if a.illumina_prefix else ""
    r2 = f"{a.illumina_prefix}_2.fastq.gz" if a.illumina_prefix else ""
    if r1 and os.path.isfile(r1) and os.path.isfile(r2):
        host_fracs = merged_query_fractions(a.host_ref, [r1, r2], "sr", a.threads)
        cand_drop = {bid for bid, fr in host_fracs.items() if fr >= a.min_frac}
        rescued = set()
        if cand_drop and do_rescue:
            cand_fq1 = os.path.join(qc_dir, ".host_cand_ill_1.fq")
            cand_fq2 = os.path.join(qc_dir, ".host_cand_ill_2.fq")
            tmp_keep = os.path.join(qc_dir, ".tmp_noop.ids")
            count_and_write_keep_ids(r1, cand_drop, tmp_keep, host_fastq_out=cand_fq1)
            count_and_write_keep_ids(r2, cand_drop, tmp_keep, host_fastq_out=cand_fq2)
            if os.path.isfile(cand_fq1) and os.path.getsize(cand_fq1) > 0:
                cand_inputs = [cand_fq1, cand_fq2] if (os.path.isfile(cand_fq2) and os.path.getsize(cand_fq2) > 0) else [cand_fq1]
                tgt_fracs = merged_query_fractions(a.target_ref, cand_inputs, "sr", a.threads)
                rescued = {bid for bid, fr in tgt_fracs.items() if fr >= rescue_cutoff}
                cand_drop -= rescued
            for tf in (cand_fq1, cand_fq2, tmp_keep):
                if os.path.exists(tf):
                    os.remove(tf)

        if cand_drop:
            keep1 = os.path.join(qc_dir, ".keep_ill_1.ids")
            keep2 = os.path.join(qc_dir, ".keep_ill_2.ids")
            tot_pairs, kept_pairs, drop_pairs = count_and_write_keep_ids(r1, cand_drop, keep1)
            count_and_write_keep_ids(r2, cand_drop, keep2)
            new_pref = os.path.join(qc_dir, "host_depleted_illumina")
            half_t = max(1, a.threads // 2)
            extract_subset_gz(r1, keep1, f"{new_pref}_1.fastq.gz", half_t, a.compression_level)
            extract_subset_gz(r2, keep2, f"{new_pref}_2.fastq.gz", half_t, a.compression_level)
            os.remove(keep1)
            os.remove(keep2)
            out_ill_prefix = new_pref
        else:
            # Count pairs quickly without rewriting FASTQs when 0 host reads detected
            keep_tmp = os.path.join(qc_dir, ".keep_ill_cnt.ids")
            tot_pairs, kept_pairs, drop_pairs = count_and_write_keep_ids(r1, set(), keep_tmp)
            if os.path.exists(keep_tmp):
                os.remove(keep_tmp)

        pct = (100.0 * drop_pairs / tot_pairs) if tot_pairs > 0 else 0.0
        summary_rows.append({
            "Library": "Illumina_PE_Pairs",
            "Total_Reads": tot_pairs,
            "Host_Removed_Reads": drop_pairs,
            "Rescued_Target_Reads": len(rescued),
            "Retained_Reads": kept_pairs,
            "Host_Removed_pct": f"{pct:.2f}",
            "Min_Aligned_Frac": f"{a.min_frac:.2f}",
        })

    # 2. Long-read host depletion
    if a.long_reads and os.path.isfile(a.long_reads):
        lr_preset = "map-ont" if a.long_tech == "ont" else "map-pb"
        host_fracs_lr = merged_query_fractions(a.host_ref, [a.long_reads], lr_preset, a.threads)
        cand_drop_lr = {bid for bid, fr in host_fracs_lr.items() if fr >= a.min_frac}
        rescued_lr = set()
        if cand_drop_lr and do_rescue:
            cand_lr_fx = os.path.join(qc_dir, ".host_cand_lr.fx")
            tmp_keep_lr = os.path.join(qc_dir, ".tmp_noop_lr.ids")
            count_and_write_keep_ids(a.long_reads, cand_drop_lr, tmp_keep_lr, host_fastq_out=cand_lr_fx)
            if os.path.isfile(cand_lr_fx) and os.path.getsize(cand_lr_fx) > 0:
                tgt_fracs_lr = merged_query_fractions(a.target_ref, [cand_lr_fx], lr_preset, a.threads)
                rescued_lr = {
                    bid for bid, fr in tgt_fracs_lr.items() if fr >= rescue_cutoff
                }
                cand_drop_lr -= rescued_lr
            for tf in (cand_lr_fx, tmp_keep_lr):
                if os.path.exists(tf):
                    os.remove(tf)

        if cand_drop_lr:
            keep_lr = os.path.join(qc_dir, ".keep_lr.ids")
            tot_lr, kept_lr, drop_lr = count_and_write_keep_ids(a.long_reads, cand_drop_lr, keep_lr)
            is_fa = any(a.long_reads.endswith(ext) for ext in (".fa", ".fasta", ".fa.gz", ".fasta.gz"))
            ext = "fasta.gz" if is_fa else "fastq.gz"
            new_lr = os.path.join(qc_dir, f"host_depleted_long_reads.{ext}")
            extract_subset_gz(a.long_reads, keep_lr, new_lr, a.threads, a.compression_level)
            os.remove(keep_lr)
            out_lr_path = new_lr
        else:
            keep_tmp_lr = os.path.join(qc_dir, ".keep_lr_cnt.ids")
            tot_lr, kept_lr, drop_lr = count_and_write_keep_ids(a.long_reads, set(), keep_tmp_lr)
            if os.path.exists(keep_tmp_lr):
                os.remove(keep_tmp_lr)

        pct_lr = (100.0 * drop_lr / tot_lr) if tot_lr > 0 else 0.0
        summary_rows.append({
            "Library": "Long_Reads",
            "Total_Reads": tot_lr,
            "Host_Removed_Reads": drop_lr,
            "Rescued_Target_Reads": len(rescued_lr),
            "Retained_Reads": kept_lr,
            "Host_Removed_pct": f"{pct_lr:.2f}",
            "Min_Aligned_Frac": f"{a.min_frac:.2f}",
        })

    if summary_rows:
        tsv_out = os.path.join(qc_dir, "host_depletion_summary.tsv")
        fields = [
            "Library",
            "Total_Reads",
            "Host_Removed_Reads",
            "Rescued_Target_Reads",
            "Retained_Reads",
            "Host_Removed_pct",
            "Min_Aligned_Frac",
        ]
        with open(tsv_out, "w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
            w.writeheader()
            for r in summary_rows:
                w.writerow(r)
        os.makedirs(os.path.join(a.outdir, "QC_and_others", "tables"), exist_ok=True)
        with open(os.path.join(a.outdir, "QC_and_others", "tables", "02b_host_depletion.tsv"), "w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
            w.writeheader()
            for r in summary_rows:
                w.writerow(r)

    print(f"ILLUMINA_OUT={out_ill_prefix}")
    print(f"LONG_OUT={out_lr_path}")
    for r in summary_rows:
        print(
            f"[Host Depletion] {r['Library']}: removed {r['Host_Removed_Reads']}/{r['Total_Reads']} "
            f"({r['Host_Removed_pct']}%) host reads (rescued={r['Rescued_Target_Reads']}, retained={r['Retained_Reads']})",
            file=sys.stderr,
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
