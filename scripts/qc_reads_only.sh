#!/bin/bash
# Standalone Read-QC-Only module for ILRA v2.0
# Computes read-level quality & depth metrics for paired Illumina (-I) and long reads (-c / -rlr)
# WITHOUT trimming, filtering, or modifying any input reads.

out_dir="$1"
cores="${2:-4}"
illumina_prefix="$3"
corr_long="$4"
raw_long="$5"
asm_fasta="$6"
ref_fasta="$7"

mkdir -p "$out_dir/0.Read_QC" "$out_dir/QC_and_others/tables" "$out_dir/QC_and_others/plots"

_fasta_bp() {
	local f="$1"
	[ -n "$f" ] && [ -f "$f" ] || { echo 0; return; }
	if [[ "$f" == *.gz ]]; then
		pigz -p "$cores" -dc "$f" | awk '!/^>/ {gsub(/[[:space:]]/, ""); s += length($0)} END {print s+0}'
	else
		awk '!/^>/ {gsub(/[[:space:]]/, ""); s += length($0)} END {print s+0}' "$f"
	fi
}

asm_bp=$(_fasta_bp "$asm_fasta")
ref_bp=$(_fasta_bp "$ref_fasta")

_augment_seqkit_tsv() {
	local in_tsv="$1" out_tsv="$2"
	python3 - "$in_tsv" "$out_tsv" "$asm_bp" "$ref_bp" <<'PY'
import csv, os, sys
in_tsv, out_tsv, asm_bp, ref_bp = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
with open(in_tsv, "r", encoding="utf-8") as fh:
    rows = list(csv.DictReader(fh, delimiter="\t"))
if not rows:
    sys.exit(0)
fields = ["file_basename"] + [c for c in rows[0].keys() if c != "file"] + ["depth_vs_input_assembly_x"]
if ref_bp > 0:
    fields.append("depth_vs_reference_x")
with open(out_tsv, "w", encoding="utf-8", newline="") as out:
    w = csv.DictWriter(out, fieldnames=fields, delimiter="\t", lineterminator="\n")
    w.writeheader()
    tot_bp = 0
    tot_seqs = 0
    for r in rows:
        bp = int(str(r.get("sum_len", "0")).replace(",", "") or 0)
        seqs = int(str(r.get("num_seqs", "0")).replace(",", "") or 0)
        tot_bp += bp
        tot_seqs += seqs
        row_out = {"file_basename": os.path.basename(r.get("file", ""))}
        for k, v in r.items():
            if k != "file":
                row_out[k] = v
        row_out["depth_vs_input_assembly_x"] = f"{(bp / asm_bp):.2f}" if asm_bp > 0 else "NA"
        if ref_bp > 0:
            row_out["depth_vs_reference_x"] = f"{(bp / ref_bp):.2f}"
        w.writerow(row_out)
    if len(rows) > 1:
        sum_row = {k: "-" for k in fields}
        sum_row["file_basename"] = "TOTAL_PAIRED"
        if "num_seqs" in sum_row:
            sum_row["num_seqs"] = str(tot_seqs)
        if "sum_len" in sum_row:
            sum_row["sum_len"] = str(tot_bp)
        sum_row["depth_vs_input_assembly_x"] = f"{(tot_bp / asm_bp):.2f}" if asm_bp > 0 else "NA"
        if ref_bp > 0:
            sum_row["depth_vs_reference_x"] = f"{(tot_bp / ref_bp):.2f}"
        w.writerow(sum_row)
PY
}

# Run independent Illumina (seqkit || fastqc || fastp) and Long-Read (seqkit + distribution plot) QC branches concurrently
_s0_pids=()

# 1. Paired-end Illumina short reads QC (QC-only; 3 concurrent read-only workers sharing OS page cache)
if [ -n "$illumina_prefix" ] && [ -f "${illumina_prefix}_1.fastq.gz" ] && [ -f "${illumina_prefix}_2.fastq.gz" ]; then
	echo "  [Step 0] Running standalone concurrent QC on Illumina short reads (${illumina_prefix}_1/_2.fastq.gz)..."
	sq_ill_thr=$(( cores > 4 ? cores / 3 : 2 ))
	[ "$sq_ill_thr" -gt 8 ] && sq_ill_thr=8
	if command -v seqkit >/dev/null 2>&1; then
		(
			seqkit stats -a -T -t dna -j "$sq_ill_thr" "${illumina_prefix}_1.fastq.gz" "${illumina_prefix}_2.fastq.gz" > "$out_dir/0.Read_QC/illumina_seqkit_raw.tsv" 2> "$out_dir/0.Read_QC/illumina_seqkit_log_out.txt"
			_augment_seqkit_tsv "$out_dir/0.Read_QC/illumina_seqkit_raw.tsv" "$out_dir/QC_and_others/tables/01_illumina_reads_qc.tsv"
		) &
		_s0_pids+=("$!")
	fi
	if command -v fastqc >/dev/null 2>&1; then
		(
			fastqc --outdir "$out_dir/0.Read_QC" -q -t 2 "${illumina_prefix}_1.fastq.gz" "${illumina_prefix}_2.fastq.gz" &> "$out_dir/0.Read_QC/fastqc_log_out.txt" || true
		) &
		_s0_pids+=("$!")
	fi
	if command -v fastp >/dev/null 2>&1; then
		fp_threads=$(( cores > 4 ? (cores + 1) / 2 : cores ))
		[ "$fp_threads" -gt 16 ] && fp_threads=16
		(
			fastp --in1 "${illumina_prefix}_1.fastq.gz" --in2 "${illumina_prefix}_2.fastq.gz" \
				--disable_adapter_trimming --disable_quality_filtering --disable_length_filtering \
				--thread "$fp_threads" \
				--json "$out_dir/0.Read_QC/fastp_illumina_qc.json" \
				--html "$out_dir/0.Read_QC/fastp_illumina_qc.html" &> "$out_dir/0.Read_QC/fastp_qc.log" || true
		) &
		_s0_pids+=("$!")
	fi
fi

# 2. Long reads QC (corrected_reads -c and/or optional raw_long_reads -rlr; QC-only, runs concurrently with Illumina QC)
lr_files=()
[ -n "$corr_long" ] && [ -f "$corr_long" ] && lr_files+=("$corr_long")
[ -n "$raw_long" ]  && [ -f "$raw_long" ]  && lr_files+=("$raw_long")

if [ "${#lr_files[@]}" -gt 0 ] && command -v seqkit >/dev/null 2>&1; then
	echo "  [Step 0] Running standalone concurrent QC on long reads (${lr_files[*]})..."
	sq_lr_thr=$(( cores > 4 ? cores / 3 : 2 ))
	[ "$sq_lr_thr" -gt 8 ] && sq_lr_thr=8
	(
		seqkit stats -a -T -t dna -j "$sq_lr_thr" "${lr_files[@]}" > "$out_dir/0.Read_QC/long_reads_seqkit_raw.tsv" 2> "$out_dir/0.Read_QC/long_reads_seqkit_log_out.txt" &
		_lr_st_pid=$!

		# Sample up to 200k long reads for fast length & GC distribution plots concurrently with seqkit stats
		primary_lr="${lr_files[0]}"
		if [[ "$primary_lr" == *.gz ]] && command -v pigz >/dev/null 2>&1; then
			pigz -dc -p "$sq_lr_thr" "$primary_lr" 2>/dev/null | seqkit fx2tab -j "$sq_lr_thr" -n -l -g -q 2>/dev/null | head -n 200000 | awk -F'\t' '{print $2"\t"$3"\t"$4}' > "$out_dir/0.Read_QC/long_reads_len_gc_q.tsv" || true
		else
			seqkit fx2tab -j "$sq_lr_thr" -n -l -g -q "$primary_lr" 2>/dev/null | head -n 200000 | awk -F'\t' '{print $2"\t"$3"\t"$4}' > "$out_dir/0.Read_QC/long_reads_len_gc_q.tsv" || true
		fi
		wait "$_lr_st_pid" || true
		_augment_seqkit_tsv "$out_dir/0.Read_QC/long_reads_seqkit_raw.tsv" "$out_dir/QC_and_others/tables/02_long_reads_qc.tsv"

		if [ -s "$out_dir/0.Read_QC/long_reads_len_gc_q.tsv" ] && command -v Rscript >/dev/null 2>&1; then
			Rscript - "$out_dir/0.Read_QC/long_reads_len_gc_q.tsv" "$out_dir/QC_and_others/plots/long_reads_qc_distributions" "$(basename "$primary_lr")" &> "$out_dir/0.Read_QC/long_reads_plot_log_out.txt" <<'RSCRIPT' || true
args <- commandArgs(trailingOnly = TRUE)
df <- tryCatch(read.delim(args[1], header = FALSE, stringsAsFactors = FALSE), error = function(e) NULL)
if (is.null(df) || nrow(df) == 0) quit(status = 0)
colnames(df) <- c("length", "gc", "qual")[seq_len(ncol(df))]
df$length <- as.numeric(df$length)
df <- df[!is.na(df$length) & df$length > 0, , drop = FALSE]
if (nrow(df) == 0) quit(status = 0)

lens_sorted <- sort(df$length, decreasing = TRUE)
csum <- cumsum(as.numeric(lens_sorted))
n50 <- lens_sorted[which(csum >= sum(as.numeric(lens_sorted)) * 0.5)[1]]
med_len <- median(df$length)

if (requireNamespace("ggplot2", quietly = TRUE)) {
  suppressWarnings(suppressPackageStartupMessages(library(ggplot2)))
  p1 <- ggplot(df, aes(x = length)) +
    geom_histogram(bins = 60, fill = "#3b7ddd", color = "white", alpha = 0.9) +
    geom_vline(xintercept = med_len, linetype = "dashed", color = "#d9534f", linewidth = 0.8) +
    geom_vline(xintercept = n50, linetype = "solid", color = "#2ca02c", linewidth = 0.8) +
    scale_x_log10() +
    labs(
      title = paste0("Long-Read Length Distribution (", args[3], ")"),
      subtitle = sprintf("Sampled reads: %s | Median: %s bp (red dashed) | N50: %s bp (green solid)",
                         format(nrow(df), big.mark = ","), format(round(med_len), big.mark = ","), format(round(n50), big.mark = ",")),
      x = "Read length (bp, log10 scale)", y = "Read count"
    ) +
    theme_minimal(base_size = 11)
  ggsave(paste0(args[2], ".pdf"), p1, width = 8, height = 4.5)
  ggsave(paste0(args[2], ".png"), p1, width = 8, height = 4.5, dpi = 150)
}
RSCRIPT
		fi
	) &
	_s0_pids+=("$!")
fi

if [ "${#_s0_pids[@]}" -gt 0 ]; then
	wait "${_s0_pids[@]}" || true
fi
