#!/usr/bin/env python3
"""Collect structured TSV summaries across all ILRA v2.0 steps into QC_and_others/tables/."""

import argparse
import csv
import gzip
import os
import re
import shutil


def compute_fasta_metrics(path):
    """Compute exact contig/scaffold metrics directly from a FASTA(.gz) file."""
    if not path or not os.path.isfile(path):
        return None
    opener = gzip.open if path.endswith(".gz") else open
    lengths = []
    gc_bases = 0
    n_bases = 0
    gaps = 0
    cur_len = 0
    in_seq = False
    try:
        with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith(">"):
                    if in_seq:
                        lengths.append(cur_len)
                    cur_len = 0
                    in_seq = True
                else:
                    s = line.strip()
                    if not s:
                        continue
                    cur_len += len(s)
                    su = s.upper()
                    gc_bases += su.count("G") + su.count("C")
                    n_cnt = su.count("N")
                    n_bases += n_cnt
                    if n_cnt:
                        gaps += len(re.findall(r"N+", su))
            if in_seq:
                lengths.append(cur_len)
    except OSError:
        return None
    if not lengths:
        return None
    lengths.sort(reverse=True)
    total = sum(lengths)
    acgt_total = max(1, total - n_bases)
    acc = 0
    n50 = lengths[-1]
    l50 = len(lengths)
    for idx, ln in enumerate(lengths, 1):
        acc += ln
        if acc >= total * 0.5:
            n50 = ln
            l50 = idx
            break
    acc90 = 0
    n90 = lengths[-1]
    for ln in lengths:
        acc90 += ln
        if acc90 >= total * 0.9:
            n90 = ln
            break
    return {
        "Sequences": len(lengths),
        "Total_bp": total,
        "Mean_bp": int(round(total / len(lengths))),
        "Largest_bp": lengths[0],
        "Smallest_bp": lengths[-1],
        "N50_bp": n50,
        "L50": l50,
        "N90_bp": n90,
        "GC_pct": f"{(100.0 * gc_bases / acgt_total):.2f}",
        "N_bases": n_bases,
        "Gaps_count": gaps,
    }


def write_tsv(path, fieldnames, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def build_progression_table(outdir, name, orig_assembly):
    candidates = [
        ("00_Input_Assembly", orig_assembly),
        ("01_Size_Filtered", os.path.join(outdir, "1.Filtering", "01.assembly.fa")),
        ("02a_Contained_Removed", os.path.join(outdir, "2.MegaBLAST", "02.assembly.fa")),
        ("02b_Overlaps_Merged", os.path.join(outdir, "2.MegaBLAST", "03.assembly.fa")),
        ("03_ABACAS2_Ordered", os.path.join(outdir, "3.ABACAS2", "03b.assembly.fa")),
        ("04_Polished", os.path.join(outdir, "4.iCORN2", "04.assembly.fa")),
        ("04_Polished_Pilon", os.path.join(outdir, "4.pilon", "04.assembly.fa")),
        ("05_Circularized", os.path.join(outdir, "5.Circlator", "05.assembly.fa")),
        ("06_Final_ILRA", os.path.join(outdir, f"{name}.ILRA.fasta")),
    ]
    rows = []
    seen_real = set()
    for stage, fpath in candidates:
        if not fpath or not os.path.exists(fpath):
            continue
        real = os.path.realpath(fpath)
        if stage.startswith("04_Polished") and any(r["Stage"].startswith("04_Polished") for r in rows):
            continue
        m = compute_fasta_metrics(real)
        if not m:
            continue
        note = "symlink_unchanged" if (real in seen_real and stage != "00_Input_Assembly") else "active"
        seen_real.add(real)
        row = {"Stage": stage, "File": os.path.basename(fpath), "Status": note}
        row.update(m)
        rows.append(row)
    fields = [
        "Stage", "File", "Status", "Sequences", "Total_bp", "Mean_bp",
        "Largest_bp", "Smallest_bp", "N50_bp", "L50", "N90_bp", "GC_pct", "N_bases", "Gaps_count",
    ]
    if rows:
        write_tsv(os.path.join(outdir, "QC_and_others", "tables", "03_assembly_step_progression.tsv"), fields, rows)


def build_polishing_table(outdir):
    icorn_file = os.path.join(outdir, "4.iCORN2", "04.iCORN2.final_corrections.results.txt")
    if not os.path.isfile(icorn_file):
        icorn_file = os.path.join(outdir, "7.Stats", "07.iCORN2.final_corrections.results.txt")
    rows = []
    if os.path.isfile(icorn_file):
        tot = {"SNP": 0, "INS": 0, "DEL": 0, "HETERO": 0}
        with open(icorn_file, "r", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                parts = line.split("\t")
                if len(parts) >= 9 and (parts[0].isdigit() or parts[0].startswith("ICORN2")):
                    it = parts[0].replace("ICORN2_", "")
                    snp, ins, dl, het = int(parts[5]), int(parts[6]), int(parts[7]), int(parts[8])
                    tot["SNP"] += snp
                    tot["INS"] += ins
                    tot["DEL"] += dl
                    tot["HETERO"] += het
                    rows.append({
                        "Engine": "iCORN2",
                        "Iteration": it,
                        "SNPs": snp,
                        "Insertions": ins,
                        "Deletions": dl,
                        "Heterozygous_Positions": het,
                        "Total_Corrections": snp + ins + dl,
                    })
        if rows:
            rows.append({
                "Engine": "iCORN2",
                "Iteration": "TOTAL",
                "SNPs": tot["SNP"],
                "Insertions": tot["INS"],
                "Deletions": tot["DEL"],
                "Heterozygous_Positions": tot["HETERO"],
                "Total_Corrections": tot["SNP"] + tot["INS"] + tot["DEL"],
            })
    else:
        pilon_dir = os.path.join(outdir, "4.pilon")
        if os.path.isdir(pilon_dir):
            tot_snp = tot_ins = tot_del = 0
            for entry in sorted(os.listdir(pilon_dir)):
                if not entry.startswith("iter_"):
                    continue
                it = entry.replace("iter_", "")
                it_dir = os.path.join(pilon_dir, entry)
                cfiles = [os.path.join(it_dir, f) for f in os.listdir(it_dir) if f.endswith(".changes")]
                if not cfiles:
                    continue
                snp = ins = dl = 0
                with open(cfiles[0], "r", encoding="utf-8", errors="replace") as fh:
                    for line in fh:
                        cols = line.strip().split(" ")
                        if len(cols) >= 4:
                            orig, new = cols[2], cols[3]
                            if orig == ".":
                                ins += 1
                            elif new == ".":
                                dl += 1
                            else:
                                snp += 1
                tot_snp += snp
                tot_ins += ins
                tot_del += dl
                rows.append({
                    "Engine": "Pilon",
                    "Iteration": it,
                    "SNPs": snp,
                    "Insertions": ins,
                    "Deletions": dl,
                    "Heterozygous_Positions": 0,
                    "Total_Corrections": snp + ins + dl,
                })
            if rows:
                rows.append({
                    "Engine": "Pilon",
                    "Iteration": "TOTAL",
                    "SNPs": tot_snp,
                    "Insertions": tot_ins,
                    "Deletions": tot_del,
                    "Heterozygous_Positions": 0,
                    "Total_Corrections": tot_snp + tot_ins + tot_del,
                })
    if rows:
        write_tsv(
            os.path.join(outdir, "QC_and_others", "tables", "05_polishing_iterations.tsv"),
            ["Engine", "Iteration", "SNPs", "Insertions", "Deletions", "Heterozygous_Positions", "Total_Corrections"],
            rows,
        )


def build_telomeres_table(outdir, name):
    final_fa = os.path.join(outdir, f"{name}.ILRA.fasta")
    if not os.path.isfile(final_fa):
        return
    telo_file = os.path.join(outdir, "7.Stats", "07.TelomeresContigs.txt")
    left_set, right_set = set(), set()
    if os.path.isfile(telo_file):
        section = None
        with open(telo_file, "r", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                line = line.strip()
                if not line:
                    continue
                if line.startswith("###") and "left" in line.lower():
                    section = "L"
                elif line.startswith("###") and "right" in line.lower():
                    section = "R"
                elif line.startswith(">"):
                    cid = line[1:].split()[0]
                    if section == "L":
                        left_set.add(cid)
                    elif section == "R":
                        right_set.add(cid)
    circ_set = set()
    circ_fofn = os.path.join(outdir, "5.Circlator", "List.circular_sequences.fofn")
    if os.path.isfile(circ_fofn):
        with open(circ_fofn, "r", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.strip():
                    circ_set.add(line.strip())

    rows = []
    cur_id = None
    cur_seq = []
    with open(final_fa, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                if cur_id is not None:
                    s = "".join(cur_seq)
                    su = s.upper()
                    n_cnt = su.count("N")
                    acgt = max(1, len(su) - n_cnt)
                    gc = 100.0 * (su.count("G") + su.count("C")) / acgt
                    hl = "yes" if cur_id in left_set else "no"
                    hr = "yes" if cur_id in right_set else "no"
                    is_circ = "yes" if any(c in cur_id for c in circ_set) else "no"
                    rows.append({
                        "Sequence_ID": cur_id,
                        "Length_bp": len(s),
                        "GC_pct": f"{gc:.2f}",
                        "N_bases": n_cnt,
                        "Left_Telomere": hl,
                        "Right_Telomere": hr,
                        "Both_Ends_T2T": "yes" if (hl == "yes" and hr == "yes") else "no",
                        "Circularized_Target": is_circ,
                    })
                cur_id = line[1:].strip().split()[0]
                cur_seq = []
            else:
                cur_seq.append(line.strip())
        if cur_id is not None:
            s = "".join(cur_seq)
            su = s.upper()
            n_cnt = su.count("N")
            acgt = max(1, len(su) - n_cnt)
            gc = 100.0 * (su.count("G") + su.count("C")) / acgt
            hl = "yes" if cur_id in left_set else "no"
            hr = "yes" if cur_id in right_set else "no"
            is_circ = "yes" if any(c in cur_id for c in circ_set) else "no"
            rows.append({
                "Sequence_ID": cur_id,
                "Length_bp": len(s),
                "GC_pct": f"{gc:.2f}",
                "N_bases": n_cnt,
                "Left_Telomere": hl,
                "Right_Telomere": hr,
                "Both_Ends_T2T": "yes" if (hl == "yes" and hr == "yes") else "no",
                "Circularized_Target": is_circ,
            })
    if rows:
        write_tsv(
            os.path.join(outdir, "QC_and_others", "tables", "06_telomeres_and_organelles.tsv"),
            ["Sequence_ID", "Length_bp", "GC_pct", "N_bases", "Left_Telomere", "Right_Telomere", "Both_Ends_T2T", "Circularized_Target"],
            rows,
        )


def build_exclusion_and_decontam_table(outdir):
    rows = []
    fofn = os.path.join(outdir, "Excluded.contigs.fofn")
    if os.path.isfile(fofn):
        cur_cat = None
        cat_counts = {}
        with open(fofn, "r", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                s = line.strip()
                if not s:
                    continue
                if s.startswith("###"):
                    cur_cat = s.lstrip("# ").rstrip(":")
                    cat_counts.setdefault(cur_cat, 0)
                elif cur_cat and not s.startswith("#") and not s.startswith("(No bin"):
                    if "Contigs mapped to the reference" in cur_cat:
                        cat_counts[cur_cat] += 1
                    elif "New contigs merging" in cur_cat:
                        if s.startswith("newseq"):
                            cat_counts[cur_cat] += 1
                    else:
                        cat_counts[cur_cat] += 1
        for cat, cnt in cat_counts.items():
            rows.append({"Category": cat, "Count": cnt})

    mask_bed = os.path.join(outdir, "6.Decontamination", "blast_filtering_for_Genbank_upload", "sequences_from_blast_to_mask.bed")
    if os.path.isfile(mask_bed):
        masked_iv = 0
        masked_bp = 0
        with open(mask_bed, "r", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                p = line.strip().split("\t")
                if len(p) >= 3:
                    masked_iv += 1
                    masked_bp += max(0, int(p[2]) - int(p[1]))
        rows.append({"Category": "NCBI FCS BLAST/VecScreen masked intervals", "Count": masked_iv})
        rows.append({"Category": "NCBI FCS BLAST/VecScreen masked bases (bp)", "Count": masked_bp})

    if rows:
        write_tsv(
            os.path.join(outdir, "QC_and_others", "tables", "07_exclusion_and_decontamination.tsv"),
            ["Category", "Count"],
            rows,
        )


def copy_quast_and_busco_tables(outdir):
    quast_tsv = os.path.join(outdir, "7.Stats", "quast_results", "latest", "report.tsv")
    if os.path.isfile(quast_tsv):
        shutil.copyfile(quast_tsv, os.path.join(outdir, "QC_and_others", "tables", "08_quast_comparison.tsv"))

    busco_dir = os.path.join(outdir, "7.Stats", "busco_results")
    if not os.path.isdir(busco_dir):
        return
    b_rows = []
    pat = re.compile(
        r"C:\s*([\d.]+)%\s*\[\s*S:\s*([\d.]+)%\s*,\s*D:\s*([\d.]+)%\s*\]\s*,\s*F:\s*([\d.]+)%\s*,\s*M:\s*([\d.]+)%\s*,\s*n:\s*(\d+)"
    )
    lin_pat = re.compile(r"lineage dataset is:\s*(\S+)")
    seen = set()
    for root, _, files in os.walk(busco_dir):
        for fn in sorted(files):
            if fn.startswith("short_summary") and fn.endswith(".txt"):
                full = os.path.join(root, fn)
                if os.path.islink(full):
                    continue
                rel_parts = os.path.relpath(full, busco_dir).split(os.sep)
                sample = rel_parts[0]
                text = open(full, "r", encoding="utf-8", errors="replace").read()
                m = pat.search(text)
                if not m:
                    continue
                lm = lin_pat.search(text)
                lineage = lm.group(1) if lm else os.path.basename(root).replace("run_", "")
                key = (sample, lineage)
                if key in seen:
                    continue
                seen.add(key)
                b_rows.append({
                    "Assembly": sample,
                    "Lineage": lineage,
                    "Complete_pct": m.group(1),
                    "Single_Copy_pct": m.group(2),
                    "Duplicated_pct": m.group(3),
                    "Fragmented_pct": m.group(4),
                    "Missing_pct": m.group(5),
                    "Total_BUSCOs": m.group(6),
                })
    if b_rows:
        b_rows.sort(key=lambda r: (0 if "preILRA" in r["Assembly"] else 1, r["Assembly"]))
        write_tsv(
            os.path.join(outdir, "QC_and_others", "tables", "09_busco_comparison.tsv"),
            ["Assembly", "Lineage", "Complete_pct", "Single_Copy_pct", "Duplicated_pct", "Fragmented_pct", "Missing_pct", "Total_BUSCOs"],
            b_rows,
        )


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--name", required=True)
    ap.add_argument("--orig-assembly", required=True)
    args = ap.parse_args()

    build_progression_table(args.outdir, args.name, args.orig_assembly)
    build_polishing_table(args.outdir)
    build_telomeres_table(args.outdir, args.name)
    build_exclusion_and_decontam_table(args.outdir)
    copy_quast_and_busco_tables(args.outdir)


if __name__ == "__main__":
    main()
