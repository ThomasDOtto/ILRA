#!/usr/bin/env python3
"""Collect structured TSV summaries across all ILRA v2.0 steps into QC_and_others/tables/."""

import argparse
import csv
import gzip
import os
import re
import shutil
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
try:
    import circularize_direct
except Exception:
    circularize_direct = None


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
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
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
        ("04_Polished_Polypolish", os.path.join(outdir, "4.polypolish", "04.assembly.fa")),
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
        pp_file = os.path.join(outdir, "4.polypolish", "04.polypolish.final_corrections.results.txt")
        if not os.path.isfile(pp_file):
            pp_file = os.path.join(outdir, "7.Stats", "07.polypolish.final_corrections.results.txt")
        if os.path.isfile(pp_file):
            with open(pp_file, "r", encoding="utf-8", errors="replace") as fh:
                for line in fh:
                    line = line.strip()
                    if not line or line.startswith("#"):
                        continue
                    parts = line.split("\t")
                    if len(parts) >= 5:
                        it, snp, ins, dl, tot_c = parts[0], int(parts[1]), int(parts[2]), int(parts[3]), int(parts[4])
                        rows.append({
                            "Engine": "Polypolish",
                            "Iteration": it,
                            "SNPs": snp,
                            "Insertions": ins,
                            "Deletions": dl,
                            "Heterozygous_Positions": 0,
                            "Total_Corrections": tot_c,
                        })
        pilon_dir = os.path.join(outdir, "4.pilon")
        if not rows and os.path.isdir(pilon_dir):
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


def strip_ilra_affixes(seq_id, name):
    """Map formatted final header (<name>[_with_ref]_<orig>_<len>) back to pre-Step-6 <orig>."""
    s = seq_id
    for pref in (f"{name}_with_ref_", f"{name}_"):
        if s.startswith(pref):
            s = s[len(pref) :]
            break
    s = re.sub(r"_[0-9]+$", "", s)
    return s


def load_contig_depths(outdir):
    dpath = os.path.join(outdir, "7.Stats", "contig_read_depths.tsv")
    out = {}
    if os.path.isfile(dpath):
        with open(dpath, "r", encoding="utf-8", errors="replace") as fh:
            for r in csv.DictReader(fh, delimiter="\t", lineterminator="\n"):
                out[r["Sequence_ID"]] = r
    return out


def load_kraken_contig_taxa(outdir):
    kpath = os.path.join(outdir, "6.Decontamination", "kraken2_output.txt")
    taxa = {}
    if os.path.isfile(kpath):
        with open(kpath, "r", encoding="utf-8", errors="replace") as fh:
            for ln in fh:
                cols = ln.rstrip("\n").split("\t")
                if len(cols) >= 3:
                    taxa[cols[1].split()[0]] = cols[2].strip()
    return taxa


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

    depth_map = load_contig_depths(outdir)
    kraken_map = load_kraken_contig_taxa(outdir)

    def make_row(cid, seq_str):
        su = seq_str.upper()
        n_cnt = su.count("N")
        acgt = max(1, len(su) - n_cnt)
        gc = 100.0 * (su.count("G") + su.count("C")) / acgt
        hl = "yes" if cid in left_set else "no"
        hr = "yes" if cid in right_set else "no"
        raw_cid = strip_ilra_affixes(cid, name)
        is_circ = "yes" if (raw_cid in circ_set or any(c in cid for c in circ_set)) else "no"
        d_info = depth_map.get(cid, {})
        ovl_bp = 0
        if circularize_direct is not None and len(seq_str) >= 1000:
            try:
                ovl_bp, _ = circularize_direct.detect_terminal_self_overlap(seq_str, min_ovl=500, max_window=200000)
            except Exception:
                ovl_bp = 0
        ktax = kraken_map.get(cid) or kraken_map.get(raw_cid) or "-"
        return {
            "Sequence_ID": cid,
            "Length_bp": len(seq_str),
            "GC_pct": f"{gc:.2f}",
            "N_bases": n_cnt,
            "Left_Telomere": hl,
            "Right_Telomere": hr,
            "Both_Ends_T2T": "yes" if (hl == "yes" and hr == "yes") else "no",
            "Circularized_Target": is_circ,
            "Mean_ShortRead_Depth_x": d_info.get("Mean_ShortRead_Depth_x", "NA"),
            "Mean_LongRead_Depth_x": d_info.get("Mean_LongRead_Depth_x", "NA"),
            "Depth_vs_Median": d_info.get("Depth_vs_Median", "NA"),
            "Terminal_Self_Overlap_bp": ovl_bp,
            "Kraken2_Taxon": ktax,
        }

    rows = []
    cur_id = None
    cur_seq = []
    with open(final_fa, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                if cur_id is not None:
                    rows.append(make_row(cur_id, "".join(cur_seq)))
                cur_id = line[1:].strip().split()[0]
                cur_seq = []
            else:
                cur_seq.append(line.strip())
        if cur_id is not None:
            rows.append(make_row(cur_id, "".join(cur_seq)))
    if rows:
        write_tsv(
            os.path.join(outdir, "QC_and_others", "tables", "06_telomeres_and_organelles.tsv"),
            [
                "Sequence_ID",
                "Length_bp",
                "GC_pct",
                "N_bases",
                "Left_Telomere",
                "Right_Telomere",
                "Both_Ends_T2T",
                "Circularized_Target",
                "Mean_ShortRead_Depth_x",
                "Mean_LongRead_Depth_x",
                "Depth_vs_Median",
                "Terminal_Self_Overlap_bp",
                "Kraken2_Taxon",
            ],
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

    k2_guard = os.path.join(outdir, "6.Decontamination", "kraken2_evidence_guard.tsv")
    if os.path.isfile(k2_guard):
        rescued_n = 0
        warn_n = 0
        with open(k2_guard, "r", encoding="utf-8", errors="replace") as fh:
            for r in csv.DictReader(fh, delimiter="\t", lineterminator="\n"):
                if r.get("Action") == "rescued":
                    rescued_n += 1
                else:
                    warn_n += 1
        if rescued_n > 0:
            rows.append({"Category": "Kraken2 contigs rescued by nuclear telomere/reference evidence (-Kpr yes)", "Count": rescued_n})
        if warn_n > 0:
            rows.append({"Category": "WARNING: Kraken2-excluded contigs carrying telomere/reference evidence (-Kpr warn)", "Count": warn_n})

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


def build_concordance_and_kmer_table(outdir, name, reference=""):
    rows = []
    final_fa = os.path.join(outdir, f"{name}.ILRA.fasta")
    asm_m = compute_fasta_metrics(final_fa) if os.path.isfile(final_fa) else None
    ref_m = compute_fasta_metrics(reference) if (reference and os.path.isfile(reference)) else None

    if asm_m and ref_m and ref_m["Total_bp"] > 0:
        sz_ratio = asm_m["Total_bp"] / float(ref_m["Total_bp"])
        gc_diff = float(asm_m["GC_pct"]) - float(ref_m["GC_pct"])
        sz_st = "NOTE" if (sz_ratio < 0.70 or sz_ratio > 1.40) else "OK"
        gc_st = "WARNING" if abs(gc_diff) > 5.0 else "OK"
        rows.append({
            "Metric": "Reference_Genome_Baseline",
            "Value": f"{ref_m['Total_bp']:,} bp ({ref_m['Sequences']} seqs, GC {ref_m['GC_pct']}%)",
            "Status": "OK",
            "Notes": os.path.basename(reference),
        })
        rows.append({
            "Metric": "Assembly_to_Reference_Size_Ratio",
            "Value": f"{sz_ratio:.2f}x ({asm_m['Total_bp']:,} vs {ref_m['Total_bp']:,} bp)",
            "Status": sz_st,
            "Notes": "Ratio >>1.4x with low BUSCO duplication suggests repeat expansion vs collapsed short-read ref; high BUSCO dup suggests haplotigs",
        })
        rows.append({
            "Metric": "Assembly_minus_Reference_GC_pct",
            "Value": f"{gc_diff:+.2f}% ({asm_m['GC_pct']}% vs {ref_m['GC_pct']}%)",
            "Status": gc_st,
            "Notes": "|delta GC| > 5% warrants checking for foreign contigs or AT/GC-biased repeat expansion",
        })

    hd_tsv = os.path.join(outdir, "0.Read_QC", "host_depletion_summary.tsv")
    if os.path.isfile(hd_tsv):
        with open(hd_tsv, "r", encoding="utf-8", errors="replace") as fh:
            for r in csv.DictReader(fh, delimiter="\t", lineterminator="\n"):
                pct = float(r.get("Host_Removed_pct", "0") or 0)
                rows.append({
                    "Metric": f"Host_Depleted_{r['Library']}_pct",
                    "Value": f"{pct:.2f}% ({r['Host_Removed_Reads']}/{r['Total_Reads']} removed, {r['Rescued_Target_Reads']} rescued)",
                    "Status": "NOTE" if pct >= 50.0 else "OK",
                    "Notes": f"Host alignment cutoff >= {r.get('Min_Aligned_Frac', '0.25')}",
                })

    pg_tsv = os.path.join(outdir, "QC_and_others", "tables", "05b_polishing_guard.tsv")
    if os.path.isfile(pg_tsv):
        with open(pg_tsv, "r", encoding="utf-8", errors="replace") as fh:
            for r in csv.DictReader(fh, delimiter="\t", lineterminator="\n"):
                rows.append({
                    "Metric": "Pre_Polishing_Divergence_Guard",
                    "Value": f"mapped={r['Mapped_pct']}%, subst_div={r['Substitution_Divergence_pct']}%, uncov_asm={r['Uncovered_Assembly_pct']}%",
                    "Status": r.get("Status", "OK"),
                    "Notes": r.get("Assessment", ""),
                })

    for sub in ("read_concordance_metrics.tsv", "kmer_qv_metrics.tsv"):
        sp = os.path.join(outdir, "7.Stats", sub)
        if os.path.isfile(sp):
            with open(sp, "r", encoding="utf-8", errors="replace") as fh:
                for r in csv.DictReader(fh, delimiter="\t", lineterminator="\n"):
                    rows.append({
                        "Metric": r.get("Metric", ""),
                        "Value": r.get("Value", ""),
                        "Status": r.get("Status", "OK"),
                        "Notes": r.get("Notes", ""),
                    })

    if rows:
        write_tsv(
            os.path.join(outdir, "QC_and_others", "tables", "10_read_concordance_and_kmer_qc.tsv"),
            ["Metric", "Value", "Status", "Notes"],
            rows,
        )


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--name", required=True)
    ap.add_argument("--orig-assembly", required=True)
    ap.add_argument("--reference", default="")
    args = ap.parse_args()

    build_progression_table(args.outdir, args.name, args.orig_assembly)
    build_polishing_table(args.outdir)
    build_telomeres_table(args.outdir, args.name)
    build_exclusion_and_decontam_table(args.outdir)
    copy_quast_and_busco_tables(args.outdir)
    build_concordance_and_kmer_table(args.outdir, args.name, args.reference)


if __name__ == "__main__":
    main()
