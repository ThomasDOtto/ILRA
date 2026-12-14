#!/usr/bin/env python3
"""Read-vs-Assembly concordance, clonality, breakpoint, and per-contig stoichiometry audit.

Computes:
  1) Per-contig short-read and long-read mean depth and Depth_vs_Nuclear_Median stoichiometry
     (<outdir>/7.Stats/contig_read_depths.tsv -> merged into 06_telomeres_and_organelles.tsv).
  2) Short-read base concordance via streaming bcftools mpileup:
       - sr_consensus_errors: DP >= 10 and >= 80% non-reference reads (residual base/indel errors
         or DNA-prep differences)
       - sr_mixed_het_sites: DP >= 10, alt >= 5 reads, and 30%-70% non-reference reads
         (non-clonal culture / heterozygosity / collapsed repeat)
       - Illumina mapping rate %, substitution mismatch %, and 0x-coverage assembly bases.
  3) Long-read structural concordance via primary MAPQ >= 10 alignments:
       - lr_SV: >= 50 bp indels supported by >= 50% of local depth (>= 3 reads)
       - lr_mixed_sv: >= 50 bp indels split 25%-75% with >= 3 unbroken spanning reads
         (mobile IS / non-clonal structural polymorphism)
       - lr_clip_hotspots_unspanned: >= 500 bp terminal clips (> 1 kb from contig ends) in >= 30%
         of reads with < 3 unbroken spanning reads (true putative misjoins / coverage walls)
       - lr_clip_hotspots_spanned: >= 500 bp clip pileups crossed by >= 3 unbroken spanning reads
         (benign NUMT / extrachromosomal homolog read pileups, NOT assembly breaks).
  4) Writes <outdir>/7.Stats/read_concordance_metrics.tsv and
     <outdir>/QC_and_others/tables/10b_disputed_loci.tsv.
"""

import argparse
import csv
import os
import re
import shutil
import subprocess
import sys
import tempfile

CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")


def read_contig_lengths(fa):
    lens = {}
    cid, cur = None, 0
    with open(fa, "r", encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if ln.startswith(">"):
                if cid is not None:
                    lens[cid] = cur
                cid = ln[1:].strip().split()[0]
                cur = 0
            else:
                cur += len(ln.strip())
        if cid is not None:
            lens[cid] = cur
    return lens


def weighted_median_depth(contig_lens, depth_map):
    items = []
    # Prefer contigs >= 10 kb for nuclear baseline if they represent >= 50% of assembly
    ge10k_bp = sum(l for c, l in contig_lens.items() if l >= 10000 and c in depth_map)
    tot_bp = sum(l for c, l in contig_lens.items() if c in depth_map)
    min_l = 10000 if (tot_bp > 0 and ge10k_bp >= 0.5 * tot_bp) else 0
    for cid, clen in contig_lens.items():
        if clen >= min_l and cid in depth_map:
            items.append((depth_map[cid], clen))
    if not items:
        return 0.0
    items.sort(key=lambda x: x[0])
    half = sum(x[1] for x in items) * 0.5
    acc = 0
    for d, l in items:
        acc += l
        if acc >= half:
            return d
    return items[-1][0]


def samtools_coverage_map(bam_path):
    """Return ({contig: meandepth}, zero_cov_bp_estimate)."""
    proc = subprocess.run(["samtools", "coverage", bam_path], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    dmap = {}
    zero_bp = 0
    for ln in proc.stdout.splitlines():
        if not ln or ln.startswith("#"):
            continue
        cols = ln.split("\t")
        if len(cols) >= 7:
            cid = cols[0]
            span = int(cols[2]) - int(cols[1]) + 1
            covbases = int(cols[4])
            zero_bp += max(0, span - covbases)
            dmap[cid] = float(cols[6])
    return dmap, zero_bp


def samtools_flag_and_nm_stats(bam_path, threads):
    proc = subprocess.run(
        ["samtools", "stats", "-@", str(threads), bam_path],
        stdout=subprocess.PIPE,
        stderr=subprocess.DEVNULL,
        text=True,
    )
    vals = {}
    for ln in proc.stdout.splitlines():
        if ln.startswith("SN\t"):
            parts = ln.split("\t")
            if len(parts) >= 3:
                k = parts[1].rstrip(":")
                try:
                    vals[k] = float(parts[2])
                except ValueError:
                    pass
    tot = vals.get("raw total sequences", 0.0)
    mapped = vals.get("reads mapped", 0.0)
    mapped_bp = vals.get("bases mapped (cigar)", 0.0)
    err_rate = vals.get("error rate", 0.0)
    mapped_pct = (100.0 * mapped / tot) if tot > 0 else 0.0
    return mapped_pct, 100.0 * err_rate, int(mapped_bp)


def scan_short_read_pileup(assembly_fa, sr_bam, threads):
    """Stream polymorphic sites via C/htslib bcftools mpileup -> view -> query."""
    if not shutil.which("bcftools"):
        return 0, 0, []
    mp_cmd = [
        "bcftools",
        "mpileup",
        "-Ou",
        "-f",
        assembly_fa,
        "-q",
        "10",
        "-Q",
        "20",
        "-d",
        "250",
        "-a",
        "INFO/AD",
        "--threads",
        str(max(1, threads)),
        sr_bam,
    ]
    vw_cmd = ["bcftools", "view", "-Ou", "-i", "INFO/DP>=10 && SUM(INFO/AD[1-])>=3"]
    qr_cmd = ["bcftools", "query", "-f", "%CHROM\t%POS\t%REF\t%ALT\t%INFO/DP\t%INFO/AD\n"]

    p1 = subprocess.Popen(mp_cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    p2 = subprocess.Popen(vw_cmd, stdin=p1.stdout, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
    if p1.stdout:
        p1.stdout.close()
    p3 = subprocess.Popen(qr_cmd, stdin=p2.stdout, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    if p2.stdout:
        p2.stdout.close()

    sr_errors = 0
    sr_mixed = 0
    loci = []
    assert p3.stdout is not None
    for ln in p3.stdout:
        cols = ln.rstrip("\n").split("\t")
        if len(cols) < 6:
            continue
        chrom, pos_s, ref, alt, _, ad_s = cols[:6]
        try:
            ads = [int(x) for x in ad_s.split(",") if x != "."]
        except ValueError:
            continue
        if len(ads) < 2:
            continue
        tot_ad = sum(ads)
        if tot_ad < 10:
            continue
        alt_ad = sum(ads[1:])
        frac = alt_ad / float(tot_ad)
        if frac >= 0.80:
            sr_errors += 1
            if len(loci) < 100:
                loci.append((chrom, int(pos_s), "SR_consensus_disagreement", alt_ad, ads[0], f"alt_frac={frac:.2f} ({ref}->{alt.split(',')[0]})"))
        elif 0.30 <= frac <= 0.70 and alt_ad >= 5:
            sr_mixed += 1
            if len(loci) < 100:
                loci.append((chrom, int(pos_s), "SR_mixed_heterozygous_site", alt_ad, ads[0], f"alt_frac={frac:.2f} ({ref}/{alt.split(',')[0]})"))
    p3.wait()
    p2.wait()
    p1.wait()
    return sr_errors, sr_mixed, loci


def scan_long_read_bam(lr_bam, contig_lens, threads):
    """Scan primary MAPQ>=10 long-read CIGARs for >=50bp SVs, mixed IS loci, and spanned vs unspanned clip hotspots."""
    BIN = 200
    SPAN_FLANK = 1000
    END_MARGIN = 1000
    MIN_SV = 50
    MIN_CLIP = 500

    span_bins = {}   # (chrom, pos // 500) -> count of unbroken reads spanning +-1kb
    sv_bins = {}     # (chrom, pos // 200) -> [count, sum_sv_len, op]
    clip_bins = {}   # (chrom, pos // 200) -> count

    proc = subprocess.Popen(
        ["samtools", "view", "-@", str(max(1, threads)), "-F", "260", "-q", "10", lr_bam],
        stdout=subprocess.PIPE,
        stderr=subprocess.DEVNULL,
        text=True,
    )
    assert proc.stdout is not None
    for ln in proc.stdout:
        cols = ln.split("\t", 7)
        if len(cols) < 6:
            continue
        chrom = cols[2]
        pos = int(cols[3])
        cigar = cols[5]
        if cigar == "*" or chrom not in contig_lens:
            continue
        clen = contig_lens[chrom]
        ops = [(int(l_s), op) for l_s, op in CIGAR_RE.findall(cigar)]
        if not ops:
            continue

        left_clip = ops[0][0] if ops[0][1] in ("S", "H") else 0
        right_clip = ops[-1][0] if ops[-1][1] in ("S", "H") else 0

        ref_cur = pos
        large_sv_positions = []
        for ln_i, op in ops:
            if op in ("M", "=", "X", "N"):
                ref_cur += ln_i
            elif op == "D":
                if ln_i >= MIN_SV:
                    b = (chrom, ref_cur // BIN)
                    ent = sv_bins.setdefault(b, [0, 0, "DEL"])
                    ent[0] += 1
                    ent[1] += ln_i
                    large_sv_positions.append(ref_cur)
                ref_cur += ln_i
            elif op == "I":
                if ln_i >= MIN_SV:
                    b = (chrom, ref_cur // BIN)
                    ent = sv_bins.setdefault(b, [0, 0, "INS"])
                    ent[0] += 1
                    ent[1] += ln_i
                    large_sv_positions.append(ref_cur)
        ref_end = ref_cur

        if left_clip >= MIN_CLIP and END_MARGIN < pos < (clen - END_MARGIN):
            b = (chrom, pos // BIN)
            clip_bins[b] = clip_bins.get(b, 0) + 1
        if right_clip >= MIN_CLIP and END_MARGIN < ref_end < (clen - END_MARGIN):
            b = (chrom, ref_end // BIN)
            clip_bins[b] = clip_bins.get(b, 0) + 1

        # Record clean spanning coverage (with 1 kb flanking anchor on each side) at 500-bp resolution
        s_clean = pos + SPAN_FLANK
        e_clean = ref_end - SPAN_FLANK
        if e_clean > s_clean:
            b_start = s_clean // 500
            b_end = e_clean // 500
            sv_500 = {p // 500 for p in large_sv_positions}
            for b5 in range(b_start, b_end + 1):
                if b5 not in sv_500:
                    key = (chrom, b5)
                    span_bins[key] = span_bins.get(key, 0) + 1
    proc.wait()

    lr_sv = 0
    lr_mixed_sv = 0
    lr_breaks_unspanned = 0
    lr_breaks_spanned = 0
    loci = []

    # Merge adjacent 200-bp SV bins
    for (chrom, b2), (cnt, sum_len, op) in sorted(sv_bins.items()):
        if cnt < 3:
            continue
        coord = b2 * BIN + (BIN // 2)
        clean_span = span_bins.get((chrom, coord // 500), 0)
        tot_local = cnt + clean_span
        if tot_local < 4:
            continue
        frac = cnt / float(tot_local)
        mean_sv = int(round(sum_len / cnt))
        if frac >= 0.50:
            lr_sv += 1
            loci.append((chrom, coord, f"LR_consensus_SV_{op}", cnt, clean_span, f"~{mean_sv}bp {op} ({cnt}/{tot_local} reads)"))
        elif 0.25 <= frac < 0.75 and clean_span >= 3:
            lr_mixed_sv += 1
            loci.append((chrom, coord, f"LR_mixed_polymorphic_{op}", cnt, clean_span, f"~{mean_sv}bp {op} split ({cnt} SV vs {clean_span} clean spanning)"))

    for (chrom, b2), clip_cnt in sorted(clip_bins.items()):
        if clip_cnt < 3:
            continue
        coord = b2 * BIN + (BIN // 2)
        clean_span = span_bins.get((chrom, coord // 500), 0)
        tot_local = clip_cnt + clean_span
        if clip_cnt / float(max(1, tot_local)) < 0.30:
            continue
        if clean_span < 3:
            lr_breaks_unspanned += 1
            loci.append((chrom, coord, "LR_unspanned_clip_break", clip_cnt, clean_span, "putative misjoin or coverage wall (<3 spanning reads)"))
        else:
            lr_breaks_spanned += 1
            loci.append((chrom, coord, "LR_spanned_clip_pileup", clip_cnt, clean_span, f"benign NUMT/homolog clip hotspot ({clean_span} unbroken spanning reads)"))

    return lr_sv, lr_mixed_sv, lr_breaks_unspanned, lr_breaks_spanned, loci


def build_ephemeral_sr_bam(assembly_fa, ill_prefix, max_depth, threads, workdir):
    r1, r2 = f"{ill_prefix}_1.fastq.gz", f"{ill_prefix}_2.fastq.gz"
    aligner = next((b for b in ("bwa-mem3", "bwa-mem2", "bwa") if shutil.which(b)), "")
    if not aligner:
        return ""
    asm_bp = sum(read_contig_lengths(assembly_fa).values())
    use_r1, use_r2 = r1, r2
    if max_depth > 0 and asm_bp > 0 and shutil.which("seqtk"):
        # Quick size check via compressed size heuristic or seqkit cache
        r1_sz = os.path.getsize(r1)
        if r1_sz * 7 > max_depth * asm_bp * 2:
            p_cnt = subprocess.run(
                f"pigz -p {max(1, threads)} -dc {shutil.quote(r1)} | awk 'NR%4==2{{b+=length($0)}} END{{print b+0}}'",
                shell=True,
                stdout=subprocess.PIPE,
                text=True,
            )
            ill_bp = int((p_cnt.stdout or "0").strip() or 0) * 2
            target_bp = max_depth * asm_bp
            if ill_bp > target_bp * 11 // 10:
                frac = f"{target_bp / float(ill_bp):.6f}"
                use_r1 = os.path.join(workdir, "sub_1.fq.gz")
                use_r2 = os.path.join(workdir, "sub_2.fq.gz")
                ht = max(1, threads // 2)
                p1 = subprocess.Popen(f"seqtk sample -s 42 {shutil.quote(r1)} {frac} | pigz -c --fast -p {ht} > {shutil.quote(use_r1)}", shell=True)
                p2 = subprocess.Popen(f"seqtk sample -s 42 {shutil.quote(r2)} {frac} | pigz -c --fast -p {ht} > {shutil.quote(use_r2)}", shell=True)
                p1.wait()
                p2.wait()
    idx_fa = os.path.join(workdir, "asm.fa")
    shutil.copyfile(assembly_fa, idx_fa)
    subprocess.run([aligner, "index", idx_fa], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
    out_bam = os.path.join(workdir, "sr.bam")
    st_thr = min(8, max(1, threads // 2))
    cmd = (
        f"{shutil.quote(aligner)} mem -t {threads} {shutil.quote(idx_fa)} {shutil.quote(use_r1)} {shutil.quote(use_r2)} 2>/dev/null "
        f"| samtools sort -l 1 -@ {st_thr} --write-index -o {shutil.quote(out_bam + '##idx##' + out_bam + '.bai')} -"
    )
    subprocess.run(cmd, shell=True, check=True)
    return out_bam


def build_ephemeral_lr_bam(assembly_fa, lr_path, lr_tech, max_depth, threads, workdir):
    if not shutil.which("minimap2"):
        return ""
    preset = "map-ont" if lr_tech == "ont" else "map-pb"
    use_lr = lr_path
    asm_bp = sum(read_contig_lengths(assembly_fa).values())
    if max_depth > 0 and asm_bp > 0 and shutil.which("seqtk"):
        lr_sz = os.path.getsize(lr_path)
        if lr_sz * 5 > max_depth * asm_bp * 2:
            cat_cmd = f"pigz -p {max(1, threads)} -dc {shutil.quote(lr_path)}" if lr_path.endswith(".gz") else f"cat {shutil.quote(lr_path)}"
            p_cnt = subprocess.run(
                f"{cat_cmd} | seqtk seq -A - | awk '!/^>/{{b+=length($0)}} END{{print b+0}}'",
                shell=True,
                stdout=subprocess.PIPE,
                text=True,
            )
            lr_bp = int((p_cnt.stdout or "0").strip() or 0)
            target_bp = max_depth * asm_bp
            if lr_bp > target_bp * 11 // 10:
                frac = f"{target_bp / float(lr_bp):.6f}"
                use_lr = os.path.join(workdir, "sub_lr.fq.gz")
                subprocess.run(
                    f"seqtk sample -s 42 {shutil.quote(lr_path)} {frac} | pigz -c --fast -p {max(1, threads)} > {shutil.quote(use_lr)}",
                    shell=True,
                    check=True,
                )
    out_bam = os.path.join(workdir, "lr.bam")
    st_thr = min(8, max(1, threads // 2))
    cmd = (
        f"minimap2 -ax {preset} -t {threads} {shutil.quote(assembly_fa)} {shutil.quote(use_lr)} 2>/dev/null "
        f"| samtools sort -l 1 -@ {st_thr} --write-index -o {shutil.quote(out_bam + '##idx##' + out_bam + '.bai')} -"
    )
    subprocess.run(cmd, shell=True, check=True)
    return out_bam


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--assembly", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--illumina-prefix", default="")
    ap.add_argument("--long-reads", default="")
    ap.add_argument("--long-tech", default="pb")
    ap.add_argument("--sr-bam", default="")
    ap.add_argument("--lr-bam", default="")
    ap.add_argument("--max-depth", type=int, default=50)
    ap.add_argument("--threads", type=int, default=8)
    a = ap.parse_args()

    if not os.path.isfile(a.assembly):
        return 0

    contig_lens = read_contig_lengths(a.assembly)
    tot_asm_bp = sum(contig_lens.values())
    stats_dir = os.path.join(a.outdir, "7.Stats")
    tables_dir = os.path.join(a.outdir, "QC_and_others", "tables")
    os.makedirs(stats_dir, exist_ok=True)
    os.makedirs(tables_dir, exist_ok=True)

    tmpdir = tempfile.mkdtemp(prefix="ilra_rqc_", dir=stats_dir)
    metrics = []
    all_loci = []
    sr_depths = {}
    lr_depths = {}
    try:
        sr_bam = a.sr_bam if (a.sr_bam and os.path.isfile(a.sr_bam)) else ""
        if not sr_bam and a.illumina_prefix and os.path.isfile(f"{a.illumina_prefix}_1.fastq.gz"):
            sr_bam = build_ephemeral_sr_bam(a.assembly, a.illumina_prefix, a.max_depth, a.threads, tmpdir)

        lr_bam = a.lr_bam if (a.lr_bam and os.path.isfile(a.lr_bam)) else ""
        if not lr_bam and a.long_reads and os.path.isfile(a.long_reads):
            lr_bam = build_ephemeral_lr_bam(a.assembly, a.long_reads, a.long_tech, a.max_depth, a.threads, tmpdir)

        if sr_bam:
            if not os.path.isfile(sr_bam + ".bai"):
                subprocess.run(["samtools", "index", "-@", str(a.threads), sr_bam], stderr=subprocess.DEVNULL)
            sr_depths, sr_zero_bp = samtools_coverage_map(sr_bam)
            sr_map_pct, sr_err_pct, _ = samtools_flag_and_nm_stats(sr_bam, a.threads)
            sr_cons_err, sr_mixed_het, sr_loci = scan_short_read_pileup(a.assembly, sr_bam, a.threads)
            all_loci.extend(sr_loci)
            zero_pct = (100.0 * sr_zero_bp / tot_asm_bp) if tot_asm_bp > 0 else 0.0
            metrics.extend([
                ("Illumina_Reads_Mapped_pct", f"{sr_map_pct:.2f}", "WARNING" if sr_map_pct < 70.0 else "OK", "Expected >= 85% (< 70% suggests host/foreign DNA or wrong reference)"),
                ("Illumina_Alignment_Error_Rate_pct", f"{sr_err_pct:.3f}", "NOTE" if sr_err_pct > 3.0 else "OK", "Raw read NM/CIGAR rate (includes untrimmed low-Q read bases & homopolymer indels; see Pre_Polishing_Divergence_Guard for Q>=30 isolate SNP divergence)"),
                ("Assembly_Zero_ShortRead_Coverage_bp", f"{sr_zero_bp} ({zero_pct:.2f}%)", "WARNING" if zero_pct > 10.0 else "OK", "Assembly bases with 0x Illumina coverage"),
                ("ShortRead_Consensus_Disagreements_ge80pct", str(sr_cons_err), "WARNING" if sr_cons_err > 20 else "OK", "Positions (DP>=10) where >=80% of Illumina reads disagree with assembly"),
                ("ShortRead_Mixed_Heterozygous_Sites_30_70pct", str(sr_mixed_het), "NOTE" if sr_mixed_het > 50 else "OK", "Positions (DP>=10) with 30%-70% alternate reads (non-clonal / het / collapsed repeat)"),
            ])

        if lr_bam:
            if not os.path.isfile(lr_bam + ".bai"):
                subprocess.run(["samtools", "index", "-@", str(a.threads), lr_bam], stderr=subprocess.DEVNULL)
            lr_depths, _ = samtools_coverage_map(lr_bam)
            lr_map_pct, _, _ = samtools_flag_and_nm_stats(lr_bam, a.threads)
            lr_sv, lr_mix_sv, lr_brk_unspan, lr_brk_span, lr_loci = scan_long_read_bam(lr_bam, contig_lens, a.threads)
            all_loci.extend(lr_loci)
            metrics.extend([
                ("LongRead_Reads_Mapped_pct", f"{lr_map_pct:.2f}", "WARNING" if lr_map_pct < 70.0 else "OK", "Expected >= 85% mapped long reads"),
                ("LongRead_Consensus_SV_Indels_ge50bp", str(lr_sv), "WARNING" if lr_sv > 0 else "OK", "Structural indels (>=50 bp) supported by >=50% of covering long reads"),
                ("LongRead_Unspanned_Clip_Breakpoints", str(lr_brk_unspan), "WARNING" if lr_brk_unspan > 0 else "OK", "Internal >=500 bp clip hotspots with <3 unbroken spanning reads (putative misjoins)"),
                ("LongRead_Spanned_Clip_Hotspots", str(lr_brk_span), "NOTE" if lr_brk_span > 0 else "OK", "Internal >=500 bp clip pileups crossed cleanly by >=3 unbroken reads (NUMT/homolog pileups)"),
                ("LongRead_Mixed_Polymorphic_SV_Loci", str(lr_mix_sv), "NOTE" if lr_mix_sv > 0 else "OK", "Structural indels (>=50 bp) split 25%-75% across spanning long reads (non-clonal / mobile IS)"),
            ])

        # Compute length-weighted median nuclear contig depth and write per-contig depth table
        primary_depths = lr_depths if lr_depths else sr_depths
        nuc_med = weighted_median_depth(contig_lens, primary_depths)
        if nuc_med > 0:
            metrics.append(("Nuclear_Weighted_Median_Depth_x", f"{nuc_med:.2f}", "OK", "Length-weighted median contig coverage (evaluation BAM, capped at -S7d if active)"))

        depth_tsv = os.path.join(stats_dir, "contig_read_depths.tsv")
        with open(depth_tsv, "w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(
                fh,
                fieldnames=["Sequence_ID", "Mean_ShortRead_Depth_x", "Mean_LongRead_Depth_x", "Depth_vs_Median"],
                delimiter="\t",
            lineterminator="\n",
            )
            w.writeheader()
            for cid in contig_lens:
                sd = sr_depths.get(cid)
                ld = lr_depths.get(cid)
                pd = ld if ld is not None else sd
                ratio = f"{(pd / nuc_med):.2f}x" if (pd is not None and nuc_med > 0) else "NA"
                w.writerow({
                    "Sequence_ID": cid,
                    "Mean_ShortRead_Depth_x": f"{sd:.2f}" if sd is not None else "NA",
                    "Mean_LongRead_Depth_x": f"{ld:.2f}" if ld is not None else "NA",
                    "Depth_vs_Median": ratio,
                })
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)

    if metrics:
        out_m = os.path.join(stats_dir, "read_concordance_metrics.tsv")
        with open(out_m, "w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=["Metric", "Value", "Status", "Notes"], delimiter="\t", lineterminator="\n")
            w.writeheader()
            for m, v, st, nt in metrics:
                w.writerow({"Metric": m, "Value": v, "Status": st, "Notes": nt})

    if all_loci:
        out_l = os.path.join(tables_dir, "10b_disputed_loci.tsv")
        with open(out_l, "w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(
                fh,
                fieldnames=["Contig", "Position_bp", "Category", "Alt_or_Clip_Reads", "Ref_or_Spanning_Reads", "Detail"],
                delimiter="\t",
            lineterminator="\n",
            )
            w.writeheader()
            for chrom, pos, cat, alt_c, ref_c, det in all_loci[:200]:
                w.writerow({
                    "Contig": chrom,
                    "Position_bp": pos,
                    "Category": cat,
                    "Alt_or_Clip_Reads": alt_c,
                    "Ref_or_Spanning_Reads": ref_c,
                    "Detail": det,
                })
    return 0


if __name__ == "__main__":
    sys.exit(main())
