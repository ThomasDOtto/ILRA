#!/usr/bin/env python3
"""Direct terminal self-overlap trimmer, tandem-concatemer monomer extractor, and origin rotator.

Addresses three circular-replicon finishing failure modes:
  1) Untrimmed terminal self-overlaps (500 bp - 200 kb, with up to 1 kb terminal junk slack) left by
     long-read assemblers (Raven, Canu, MaSuRCA). Trimming MUST precede origin rotation so duplicates
     are never rotated into the interior of the chromosome.
  2) Multi-copy tandem concatemers produced when ultra-deep organelles (e.g. 4,500x apicoplasts)
     saturate k-mer assemblers into linear 2x-5x repeat polymers.
  3) Arbitrary circle opening points splitting genes across coordinate 1: supports rotating to match
     a homologous --reference sequence's start & strand (minimap2) or to dnaA/Prodigal start
     (circlator fixstart).

Also supports --detect-only to populate Terminal_Self_Overlap_bp in 06_telomeres_and_organelles.tsv.
"""

import argparse
import csv
import os
import re
import shutil
import subprocess
import sys
import tempfile


def read_fasta(path):
    records = []
    cur_id, cur_desc, cur_seq = None, "", []
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if ln.startswith(">"):
                if cur_id is not None:
                    records.append((cur_id, cur_desc, "".join(cur_seq)))
                hdr = ln[1:].strip()
                parts = hdr.split(None, 1)
                cur_id = parts[0]
                cur_desc = parts[1] if len(parts) > 1 else ""
                cur_seq = []
            else:
                s = ln.strip()
                if s:
                    cur_seq.append(s)
        if cur_id is not None:
            records.append((cur_id, cur_desc, "".join(cur_seq)))
    return records


def revcomp(seq):
    return seq.translate(str.maketrans("ACGTacgtNn", "TGCAtgcaNn"))[::-1]


def run_minimap2_paf(target_fa, query_fa, preset="asm5", extra_args=None, threads=4):
    cmd = ["minimap2", "-x", preset, "-c", "-t", str(threads)]
    if extra_args:
        cmd.extend(extra_args)
    cmd.extend([target_fa, query_fa])
    proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    if proc.returncode != 0:
        return []
    hits = []
    for ln in proc.stdout.splitlines():
        cols = ln.split("\t")
        if len(cols) < 12:
            continue
        matches = int(cols[9])
        blen = int(cols[10])
        nm = None
        for tag in cols[12:]:
            if tag.startswith("NM:i:"):
                try:
                    nm = int(tag[5:])
                except ValueError:
                    pass
                break
        pident = (100.0 * max(0, blen - nm) / blen) if (nm is not None and blen > 0) else ((100.0 * matches / blen) if blen > 0 else 0.0)
        hits.append({
            "qname": cols[0],
            "qlen": int(cols[1]),
            "qs": int(cols[2]),
            "qe": int(cols[3]),
            "strand": cols[4],
            "tname": cols[5],
            "tlen": int(cols[6]),
            "ts": int(cols[7]),
            "te": int(cols[8]),
            "matches": matches,
            "blen": blen,
            "pident": pident,
        })
    return hits


def detect_terminal_self_overlap(seq, min_ovl=500, max_window=200000, end_slack=1000, min_id=95.0, tmpdir=None):
    """Return (overlap_bp, trimmed_seq) if the 5' start and 3' end share a direct terminal overlap."""
    L = len(seq)
    if L < 2 * min_ovl:
        return 0, seq

    # 1. Fast exact/near-exact seed check for clean overlaps without spawning minimap2
    su = seq.upper()
    max_exact = min(max_window, L // 2)
    anchor = su[:40]
    pos = su.rfind(anchor, L - max_exact)
    while pos != -1:
        cand_len = L - pos
        if cand_len >= min_ovl and su[:cand_len] == su[pos:]:
            return cand_len, seq[:pos]
        pos = su.rfind(anchor, L - max_exact, pos)

    # 2. Gapped / slack-tolerant minimap2 check across [0 : W] vs [L - W : L]
    W = min(max_window, (L // 2) + end_slack)
    if W < min_ovl:
        return 0, seq
    work = tmpdir or tempfile.mkdtemp(prefix="ilra_ovl_")
    clean_work = tmpdir is None
    try:
        pref_fa = os.path.join(work, "pref.fa")
        suff_fa = os.path.join(work, "suff.fa")
        suff_offset = L - W
        with open(pref_fa, "w", encoding="utf-8") as fh:
            fh.write(f">pref\n{seq[:W]}\n")
        with open(suff_fa, "w", encoding="utf-8") as fh:
            fh.write(f">suff\n{seq[suff_offset:]}\n")
        hits = run_minimap2_paf(pref_fa, suff_fa, preset="asm20", extra_args=["-N", "20", "-p", "0.5"], threads=2)
        best = None
        for h in hits:
            if h["strand"] != "+" or h["pident"] < min_id or h["blen"] < min_ovl:
                continue
            # Prefix hit must start near position 0 (<= end_slack), suffix hit must reach near L (>= W - end_slack)
            slack_left = h["ts"]
            slack_right = W - h["qe"]
            if slack_left <= end_slack and slack_right <= end_slack:
                # Cut point on full sequence so that seq[cut_pos - ts] aligns seamlessly with seq[0]
                cut_pos = suff_offset + h["qs"] - h["ts"]
                if min_ovl <= L - cut_pos <= max_window and cut_pos >= min_ovl:
                    ovl_bp = L - cut_pos
                    if best is None or h["blen"] > best[0]:
                        best = (h["blen"], ovl_bp, cut_pos)
        if best is not None:
            _, ovl_bp, cut_pos = best
            return ovl_bp, seq[:cut_pos]
    finally:
        if clean_work:
            shutil.rmtree(work, ignore_errors=True)
    return 0, seq


def collapse_tandem_concatemer(seq, min_unit=2000, min_id=97.0, tmpdir=None):
    """Detect if seq is a >=1.8x head-to-tail tandem polymer of a circular monomer and return (period_bp, monomer_seq)."""
    L = len(seq)
    if L < int(min_unit * 1.8):
        return 0, seq
    work = tmpdir or tempfile.mkdtemp(prefix="ilra_cat_")
    clean_work = tmpdir is None
    try:
        probe_len = min(10000, L // 3)
        if probe_len < 1000:
            return 0, seq
        full_fa = os.path.join(work, "full.fa")
        probe_fa = os.path.join(work, "probe.fa")
        with open(full_fa, "w", encoding="utf-8") as fh:
            fh.write(f">full\n{seq}\n")
        with open(probe_fa, "w", encoding="utf-8") as fh:
            fh.write(f">probe\n{seq[:probe_len]}\n")
        hits = run_minimap2_paf(full_fa, probe_fa, preset="asm5", extra_args=["-N", "50", "-p", "0.5"], threads=2)
        starts = sorted(
            h["ts"] - h["qs"]
            for h in hits
            if h["strand"] == "+" and h["pident"] >= min_id and h["blen"] >= int(probe_len * 0.8) and (h["ts"] - h["qs"]) >= min_unit
        )
        if not starts:
            return 0, seq
        period = starts[0]
        if period < min_unit or L < int(period * 1.8):
            return 0, seq
        # Verify that seq[period:] aligns cleanly against tandem copies of seq[:period]
        monomer = seq[:period]
        copies = (L // period) + 2
        tiled = (monomer * copies)[:L]
        m_fa = os.path.join(work, "tiled.fa")
        with open(m_fa, "w", encoding="utf-8") as fh:
            fh.write(f">tiled\n{tiled}\n")
        chk = run_minimap2_paf(m_fa, full_fa, preset="asm5", threads=2)
        cov = sum(h["qe"] - h["qs"] for h in chk if h["strand"] == "+" and h["pident"] >= min_id)
        if cov >= int(L * 0.90):
            return period, monomer
    finally:
        if clean_work:
            shutil.rmtree(work, ignore_errors=True)
    return 0, seq


def rotate_to_reference(seq, ref_fa, tmpdir, threads=4):
    """Rotate circular seq (orienting strand if needed) so coordinate 1 aligns to the matching reference start."""
    L = len(seq)
    if L < 500 or not ref_fa or not os.path.isfile(ref_fa):
        return False, seq, "none"
    doubled_fa = os.path.join(tmpdir, "doubled.fa")
    with open(doubled_fa, "w", encoding="utf-8") as fh:
        fh.write(f">doubled\n{seq + seq}\n")
    hits = run_minimap2_paf(ref_fa, doubled_fa, preset="asm20", threads=threads)
    if not hits:
        return False, seq, "none"
    best = max(hits, key=lambda h: h["matches"])
    if best["blen"] < min(1000, L // 2):
        return False, seq, "none"
    work_seq = seq
    if best["strand"] == "-":
        work_seq = revcomp(seq)
        with open(doubled_fa, "w", encoding="utf-8") as fh:
            fh.write(f">doubled\n{work_seq + work_seq}\n")
        hits_f = [h for h in run_minimap2_paf(ref_fa, doubled_fa, preset="asm20", threads=threads) if h["strand"] == "+" and h["tname"] == best["tname"]]
        if not hits_f:
            return False, seq, "none"
        best = max(hits_f, key=lambda h: h["matches"])
    # Estimate offset on work_seq corresponding to reference position 0
    rot = (best["qs"] - best["ts"]) % L
    rotated = work_seq[rot:] + work_seq[:rot]
    return True, rotated, f"reference:{best['tname']}"


def rotate_to_dnaa(cid, seq, tmpdir):
    """Rotate circular seq to dnaA / Prodigal start codon via circlator fixstart."""
    if not shutil.which("circlator"):
        return False, seq, "none"
    in_fa = os.path.join(tmpdir, "fixstart_in.fa")
    out_pref = os.path.join(tmpdir, "fixstart_out")
    with open(in_fa, "w", encoding="utf-8") as fh:
        fh.write(f">{cid}\n{seq}\n")
    proc = subprocess.run(
        ["circlator", "fixstart", in_fa, out_pref],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    out_fa = out_pref + ".fasta"
    if proc.returncode == 0 and os.path.isfile(out_fa):
        recs = read_fasta(out_fa)
        if recs and len(recs[0][2]) == len(seq):
            return True, recs[0][2], "dnaA_fixstart"
    return False, seq, "none"


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input-fasta", required=True)
    ap.add_argument("--output-fasta", default="")
    ap.add_argument("--audit-tsv", default="")
    ap.add_argument("--circular-fofn", default="")
    ap.add_argument("--target-regex", default="MT|M76611|API")
    ap.add_argument("--trim-mode", default="yes", choices=["yes", "all", "no"])
    ap.add_argument("--rotate-mode", default="no", choices=["no", "reference", "dnaa", "auto"])
    ap.add_argument("--reference", default="")
    ap.add_argument("--already-circularized-fofn", default="")
    ap.add_argument("--min-overlap", type=int, default=500)
    ap.add_argument("--max-window", type=int, default=200000)
    ap.add_argument("--detect-only", action="store_true")
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()

    records = read_fasta(a.input_fasta)
    pat = re.compile(a.target_regex) if a.target_regex else None
    already_circ = set()
    if a.already_circularized_fofn and os.path.isfile(a.already_circularized_fofn):
        with open(a.already_circularized_fofn, "r", encoding="utf-8") as fh:
            for ln in fh:
                if ln.strip():
                    already_circ.add(ln.strip().split()[0])

    tmpdir = tempfile.mkdtemp(prefix="ilra_circ_")
    audit_rows = []
    out_records = []
    newly_circ = set(already_circ)
    try:
        for cid, desc, seq in records:
            orig_len = len(seq)
            is_target = bool(pat and pat.search(cid))
            if a.detect_only:
                ovl_bp, _ = detect_terminal_self_overlap(
                    seq, min_ovl=a.min_overlap, max_window=a.max_window, tmpdir=tmpdir
                )
                period_det = 0
                if ovl_bp == 0 and orig_len <= 500000:
                    period_det, _ = collapse_tandem_concatemer(seq, tmpdir=tmpdir)
                    if period_det > 0:
                        ovl_bp = orig_len - period_det
                audit_rows.append({
                    "Sequence_ID": cid,
                    "Orig_bp": orig_len,
                    "Final_bp": orig_len,
                    "Trimmed_Overlap_bp": ovl_bp,
                    "Concatemer_Period_bp": period_det,
                    "Origin_Rotated": "no",
                    "Method": "detect_only",
                })
                continue

            do_trim = (a.trim_mode == "all") or (a.trim_mode == "yes" and is_target and cid not in already_circ)
            ovl_bp = 0
            period_bp = 0
            work_seq = seq
            method = "unchanged"

            if do_trim:
                check_concat = is_target or (a.trim_mode == "all" and len(work_seq) <= 500000)
                if check_concat:
                    period_bp, work_seq = collapse_tandem_concatemer(work_seq, tmpdir=tmpdir)
                    if period_bp > 0:
                        method = "concatemer_collapse"
                        newly_circ.add(cid)
                if period_bp == 0:
                    ovl_bp, work_seq = detect_terminal_self_overlap(
                        work_seq, min_ovl=a.min_overlap, max_window=a.max_window, tmpdir=tmpdir
                    )
                    if ovl_bp > 0:
                        method = "terminal_overlap_trim"
                        newly_circ.add(cid)
                        if check_concat:
                            period_bp, work_seq = collapse_tandem_concatemer(work_seq, tmpdir=tmpdir)
                            if period_bp > 0:
                                method = "concatemer_collapse"

            # Rotate ONLY circularized contigs and ALWAYS after overlap trimming
            rot_label = "no"
            is_circ_now = (cid in newly_circ) or (a.trim_mode == "all" and ovl_bp > 0)
            if a.rotate_mode != "no" and (is_circ_now or is_target):
                # Safety guard: trim any residual terminal overlap before rotating!
                if not do_trim:
                    extra_ovl, work_seq = detect_terminal_self_overlap(
                        work_seq, min_ovl=a.min_overlap, max_window=a.max_window, tmpdir=tmpdir
                    )
                    if extra_ovl > 0:
                        ovl_bp += extra_ovl
                        method = "terminal_overlap_trim"
                        newly_circ.add(cid)
                did_rot = False
                if a.rotate_mode in ("reference", "auto") and a.reference and os.path.isfile(a.reference):
                    did_rot, work_seq, rot_label = rotate_to_reference(work_seq, a.reference, tmpdir, threads=a.threads)
                if not did_rot and a.rotate_mode in ("dnaa", "auto"):
                    did_rot, work_seq, rot_label = rotate_to_dnaa(cid, work_seq, tmpdir)
                if did_rot and method == "unchanged":
                    method = "origin_rotation"

            out_records.append((cid, desc, work_seq))
            audit_rows.append({
                "Sequence_ID": cid,
                "Orig_bp": orig_len,
                "Final_bp": len(work_seq),
                "Trimmed_Overlap_bp": ovl_bp,
                "Concatemer_Period_bp": period_bp,
                "Origin_Rotated": rot_label,
                "Method": method,
            })
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)

    if a.audit_tsv:
        os.makedirs(os.path.dirname(os.path.abspath(a.audit_tsv)), exist_ok=True)
        with open(a.audit_tsv, "w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(
                fh,
                fieldnames=[
                    "Sequence_ID",
                    "Orig_bp",
                    "Final_bp",
                    "Trimmed_Overlap_bp",
                    "Concatemer_Period_bp",
                    "Origin_Rotated",
                    "Method",
                ],
                delimiter="\t",
            lineterminator="\n",
            )
            w.writeheader()
            for r in audit_rows:
                w.writerow(r)

    if not a.detect_only and a.output_fasta:
        with open(a.output_fasta, "w", encoding="utf-8") as fh:
            for cid, desc, s in out_records:
                hdr = f">{cid} {desc}".rstrip() if desc else f">{cid}"
                fh.write(f"{hdr}\n{s}\n")
        if a.circular_fofn and newly_circ:
            with open(a.circular_fofn, "w", encoding="utf-8") as fh:
                for cid in sorted(newly_circ):
                    fh.write(f"{cid}\n")

    return 0


if __name__ == "__main__":
    sys.exit(main())
