#!/usr/bin/env python3
"""Multi-evidence nuclear contig guard for Step 6 Kraken2 taxonomic decontamination.

Prevents repeat-rich eukaryotic chromosomes (whose transposable elements can misfire on
off-target Kraken2 k-mers) from being silently discarded when they carry clear nuclear
evidence:
  1) Terminal telomere motifs (within --telo-window bp of either end), OR
  2) >= --min-ref-bp (default 2,000 bp) of >= 90% identity syntenic alignment to --reference.

Modes:
  - 'warn' (default): keeps 06.assembly.fa unchanged for strict v2.0 backward compatibility,
    writes 6.Decontamination/kraken2_evidence_guard.tsv, and emits a prominent warning for
    final_report.html and AI diagnostics.
  - 'yes': rescues protected contigs back into 06.assembly.fa and logs them in the TSV.
  - 'no': no-op.
"""

import argparse
import csv
import os
import shutil
import subprocess
import sys
import tempfile


def read_fasta_map(path):
    order = []
    seqs = {}
    headers = {}
    cid, hdr, buf = None, "", []
    if not os.path.isfile(path):
        return order, headers, seqs
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if ln.startswith(">"):
                if cid is not None:
                    seqs[cid] = "".join(buf)
                    headers[cid] = hdr
                hdr = ln.strip()
                cid = hdr[1:].split()[0]
                order.append(cid)
                buf = []
            else:
                s = ln.strip()
                if s:
                    buf.append(s)
        if cid is not None:
            seqs[cid] = "".join(buf)
            headers[cid] = hdr
    return order, headers, seqs


def parse_kraken_taxa(kraken_out):
    taxa = {}
    if not os.path.isfile(kraken_out):
        return taxa
    with open(kraken_out, "r", encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            cols = ln.rstrip("\n").split("\t")
            if len(cols) >= 3:
                taxa[cols[1].split()[0]] = cols[2].strip()
    return taxa


def aligned_bp_against_ref(contigs_dict, ref_fa, threads):
    if not contigs_dict or not ref_fa or not os.path.isfile(ref_fa) or not shutil.which("minimap2"):
        return {}
    td = tempfile.mkdtemp(prefix="ilra_k2guard_")
    try:
        q_fa = os.path.join(td, "excluded.fa")
        with open(q_fa, "w", encoding="utf-8") as fh:
            for cid, seq in contigs_dict.items():
                fh.write(f">{cid}\n{seq}\n")
        proc = subprocess.run(
            ["minimap2", "-x", "asm20", "-c", "--secondary=no", "-t", str(threads), ref_fa, q_fa],
            stdout=subprocess.PIPE,
            stderr=subprocess.DEVNULL,
            text=True,
        )
        ivs = {}
        for ln in proc.stdout.splitlines():
            cols = ln.split("\t")
            if len(cols) < 12:
                continue
            matches, blen = int(cols[9]), int(cols[10])
            pident = (100.0 * matches / blen) if blen > 0 else 0.0
            if pident >= 90.0:
                ivs.setdefault(cols[0], []).append((int(cols[2]), int(cols[3])))
        cov = {}
        for cid, lst in ivs.items():
            lst.sort()
            cs, ce = lst[0]
            tot = 0
            for s, e in lst[1:]:
                if s <= ce:
                    if e > ce:
                        ce = e
                else:
                    tot += ce - cs
                    cs, ce = s, e
            tot += ce - cs
            cov[cid] = tot
        return cov
    finally:
        shutil.rmtree(td, ignore_errors=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pre-fasta", required=True)
    ap.add_argument("--post-fasta", required=True)
    ap.add_argument("--kraken-out", default="")
    ap.add_argument("--mode", default="warn", choices=["warn", "yes", "no"])
    ap.add_argument("--reference", default="")
    ap.add_argument("--telo1", default="CCCTAAACCCTAAACCCTAAA")
    ap.add_argument("--telo2", default="TTTAGGGTTTAGGGTTTAGGG")
    ap.add_argument("--telo-window", type=int, default=1000)
    ap.add_argument("--min-ref-bp", type=int, default=2000)
    ap.add_argument("--audit-tsv", required=True)
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()

    if a.mode == "no":
        return 0

    pre_order, pre_hdrs, pre_seqs = read_fasta_map(a.pre_fasta)
    _, _, post_seqs = read_fasta_map(a.post_fasta)
    excluded_ids = [cid for cid in pre_order if cid not in post_seqs]
    if not excluded_ids:
        return 0

    excl_dict = {cid: pre_seqs[cid] for cid in excluded_ids}
    ref_cov = aligned_bp_against_ref(excl_dict, a.reference, a.threads)
    k_taxa = parse_kraken_taxa(a.kraken_out)

    t1 = (a.telo1 or "").upper()
    t2 = (a.telo2 or "").upper()
    w = max(100, a.telo_window)

    flagged = []
    rescued_ids = []
    for cid in excluded_ids:
        seq = pre_seqs[cid]
        su = seq.upper()
        has_l = bool(t1 and t1 in su[:w])
        has_r = bool(t2 and t2 in su[max(0, len(su) - w) :])
        r_bp = ref_cov.get(cid, 0)
        ev = []
        if has_l or has_r:
            ev.append("telomere")
        if r_bp >= a.min_ref_bp:
            ev.append(f"ref_synteny({r_bp}bp)")
        if ev:
            action = "rescued" if a.mode == "yes" else "excluded_warning"
            if a.mode == "yes":
                rescued_ids.append(cid)
            flagged.append({
                "Contig": cid,
                "Length_bp": len(seq),
                "Kraken2_Taxon": k_taxa.get(cid, "unclassified"),
                "Evidence": "+".join(ev),
                "Action": action,
            })

    if rescued_ids:
        with open(a.post_fasta, "a", encoding="utf-8") as fh:
            for cid in rescued_ids:
                fh.write(f"{pre_hdrs[cid]}\n{pre_seqs[cid]}\n")
        print(
            f"[Step 6 Evidence Guard] Rescued {len(rescued_ids)} Kraken2-excluded contig(s) carrying nuclear telomere/reference evidence (-Kpr yes)."
        )
    elif flagged:
        print(
            f"*** WARNING [Step 6 Evidence Guard]: {len(flagged)} contig(s) excluded by Kraken2 carried telomere or >= {a.min_ref_bp} bp reference synteny "
            f"(pass '-Kpr yes' / kraken2_protect_evidence: 'yes' to rescue automatically; see {a.audit_tsv})."
        )

    if flagged:
        os.makedirs(os.path.dirname(os.path.abspath(a.audit_tsv)), exist_ok=True)
        with open(a.audit_tsv, "w", encoding="utf-8", newline="") as fh:
            w_csv = csv.DictWriter(
                fh,
                fieldnames=["Contig", "Length_bp", "Kraken2_Taxon", "Evidence", "Action"],
                delimiter="\t",
            lineterminator="\n",
            )
            w_csv.writeheader()
            for r in flagged:
                w_csv.writerow(r)
    return 0


if __name__ == "__main__":
    sys.exit(main())
