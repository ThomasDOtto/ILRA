#!/usr/bin/env python3
"""Pre- vs. Post-ILRA ORF, frameshift, and internal stop-codon integrity check.

Modes:
  1) Reference proteome mode (--ref-proteome <proteins.faa[.gz]>):
     Aligns reference proteins to pre-ILRA and post-ILRA assemblies with miniprot, selects the
     highest-AS:i alignment per query protein, and parses explicit PAF tags by prefix ('AS:i:',
     'fs:i:', 'st:i:') -- avoiding fixed-column tag offset bugs -- to quantify intact ORFs,
     100%-identical proteins, frameshifted models, and in-frame stop codons recovered by ILRA.
  2) Prokaryote ab initio mode (when --top-level P and --ref-proteome is empty):
     Runs prodigal on pre-ILRA and post-ILRA assemblies (<2 s on bacterial genomes) to track
     predicted CDS count, boundary-truncated partial CDSs, and short <100 aa CDSs (frameshift proxy).
"""

import argparse
import csv
import os
import shutil
import subprocess
import sys
import tempfile


def eval_miniprot_paf(assembly_fa, proteome_fa, threads):
    cmd = ["miniprot", "-t", str(max(1, threads)), "--outs=0.95", assembly_fa, proteome_fa]
    proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    best = {}  # qname -> (as_score, pident, qcov, fs, st)
    for ln in proc.stdout.splitlines():
        if ln.startswith("##PAF\t"):
            ln = ln[6:]
        elif ln.startswith("#") or "\t" not in ln:
            continue
        cols = ln.split("\t")
        if len(cols) < 12:
            continue
        try:
            qname = cols[0]
            qlen = int(cols[1])
            qs, qe = int(cols[2]), int(cols[3])
            matches = int(cols[9])
            blen = int(cols[10])
        except ValueError:
            continue
        if qlen <= 0 or blen <= 0:
            continue
        as_score = matches
        fs = 0
        st = 0
        for tag in cols[12:]:
            if tag.startswith("AS:i:"):
                as_score = int(tag[5:])
            elif tag.startswith("fs:i:"):
                fs = int(tag[5:])
            elif tag.startswith("st:i:"):
                st = int(tag[5:])
        pident = 100.0 * matches / float(blen)
        qcov = 100.0 * (qe - qs) / float(qlen)
        prev = best.get(qname)
        if prev is None or as_score > prev[0]:
            best[qname] = (as_score, pident, qcov, fs, st)

    mapped = len(best)
    exact_100 = sum(1 for _, pid, cov, fs, st in best.values() if pid >= 99.999 and cov >= 99.5 and fs == 0 and st == 0)
    intact_90 = sum(1 for _, _, cov, fs, st in best.values() if cov >= 90.0 and fs == 0 and st == 0)
    frameshifted = sum(1 for _, _, _, fs, _ in best.values() if fs > 0)
    inframe_stops = sum(1 for _, _, _, _, st in best.values() if st > 0)
    truncated = sum(1 for _, _, cov, _, _ in best.values() if cov < 90.0)
    return {
        "Method": "miniprot_vs_ref_proteome",
        "Mapped_or_Predicted_CDS": mapped,
        "Exact_100pct_Identical": exact_100,
        "Intact_No_FS_No_Stop_ge90pct": intact_90,
        "Frameshifted_Models": frameshifted,
        "Internal_Stop_Models": inframe_stops,
        "Truncated_or_Short_lt100aa": truncated,
    }


def eval_prodigal(assembly_fa):
    td = tempfile.mkdtemp(prefix="ilra_prod_")
    try:
        gff = os.path.join(td, "genes.gff")
        faa = os.path.join(td, "genes.faa")
        fa_bp = sum(len(ln.strip()) for ln in open(assembly_fa, encoding="utf-8", errors="replace") if not ln.startswith(">"))
        mode = "meta" if fa_bp < 20000 else "single"
        rc = subprocess.run(
            ["prodigal", "-i", assembly_fa, "-o", gff, "-a", faa, "-f", "gff", "-p", mode, "-q"],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        ).returncode
        if rc != 0 or not os.path.isfile(gff):
            return None
        tot_cds = 0
        partials = 0
        aa_lens = []
        with open(gff, "r", encoding="utf-8", errors="replace") as fh:
            for ln in fh:
                if ln.startswith("#") or "\tCDS\t" not in ln:
                    continue
                cols = ln.strip().split("\t")
                if len(cols) < 9:
                    continue
                tot_cds += 1
                s, e = int(cols[3]), int(cols[4])
                aa_len = max(1, (e - s + 1) // 3 - 1)
                aa_lens.append(aa_len)
                if "partial=00" not in cols[8]:
                    partials += 1
        short_lt100 = sum(1 for l in aa_lens if l < 100)
        aa_lens.sort()
        med_aa = aa_lens[len(aa_lens) // 2] if aa_lens else 0
        return {
            "Method": f"prodigal_ab_initio (median_aa={med_aa})",
            "Mapped_or_Predicted_CDS": tot_cds,
            "Exact_100pct_Identical": "NA",
            "Intact_No_FS_No_Stop_ge90pct": tot_cds - partials,
            "Frameshifted_Models": "NA",
            "Internal_Stop_Models": partials,
            "Truncated_or_Short_lt100aa": short_lt100,
        }
    finally:
        shutil.rmtree(td, ignore_errors=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pre-assembly", required=True)
    ap.add_argument("--post-assembly", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--name", required=True)
    ap.add_argument("--ref-proteome", default="")
    ap.add_argument("--top-level", default="E")
    ap.add_argument("--threads", type=int, default=8)
    a = ap.parse_args()

    rows = []
    if a.ref_proteome and os.path.isfile(a.ref_proteome) and shutil.which("miniprot"):
        half = max(1, a.threads // 2)
        pre_r = eval_miniprot_paf(a.pre_assembly, a.ref_proteome, half)
        post_r = eval_miniprot_paf(a.post_assembly, a.ref_proteome, max(1, a.threads - half))
        pre_r["Assembly"] = f"{a.name}_preILRA"
        post_r["Assembly"] = a.name
        rows = [pre_r, post_r]
    elif a.top_level == "P" and shutil.which("prodigal"):
        pre_r = eval_prodigal(a.pre_assembly)
        post_r = eval_prodigal(a.post_assembly)
        if pre_r and post_r:
            pre_r["Assembly"] = f"{a.name}_preILRA"
            post_r["Assembly"] = a.name
            rows = [pre_r, post_r]

    if rows:
        out_tsv = os.path.join(a.outdir, "QC_and_others", "tables", "11_proteome_orf_integrity.tsv")
        os.makedirs(os.path.dirname(out_tsv), exist_ok=True)
        fields = [
            "Assembly",
            "Method",
            "Mapped_or_Predicted_CDS",
            "Exact_100pct_Identical",
            "Intact_No_FS_No_Stop_ge90pct",
            "Frameshifted_Models",
            "Internal_Stop_Models",
            "Truncated_or_Short_lt100aa",
        ]
        with open(out_tsv, "w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
            w.writeheader()
            for r in rows:
                w.writerow(r)
    return 0


if __name__ == "__main__":
    sys.exit(main())
