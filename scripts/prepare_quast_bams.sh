#!/bin/bash
# Build coordinate-sorted, deduplicated BAM alignments for Step 7 QUAST (--bam / --ref-bam)
# using bwa-mem3 + minimap2 + streaming samtools with zero uncompressed .sam files and
# zero single-threaded Python FASTQ read-name rewriting.

set -euo pipefail

pre_fa="${1:-}"
post_fa="${2:-}"
ref_fa="${3:-}"
ill_prefix="${4:-}"
lr_input="${5:-}"
lr_tech="${6:-pb}"
threads="${7:-8}"
comp_lvl="${8:-6}"
workdir="${9:-}"
aligner_pref="${10:-bwa-mem3}"
max_qc_depth="${11:-50}"

[ -z "$workdir" ] && { echo "Usage: prepare_quast_bams.sh <pre_fa> <post_fa> <ref_fa> <ill_prefix> <lr_file> <pb|ont> <threads> <comp_lvl> <workdir> [aligner] [max_qc_depth]" >&2; exit 1; }
[ -z "$ref_fa" ] || [ ! -f "$ref_fa" ] && exit 0

has_ill=0
if [ -n "$ill_prefix" ] && [ -f "${ill_prefix}_1.fastq.gz" ] && [ -f "${ill_prefix}_2.fastq.gz" ]; then
	has_ill=1
fi
has_lr=0
if [ -n "$lr_input" ] && [ -f "$lr_input" ]; then
	has_lr=1
fi

if [ "$has_ill" -eq 0 ] && [ "$has_lr" -eq 0 ]; then
	exit 0
fi

mkdir -p "$workdir"

# Preprocess pre, post, and reference FASTAs with QUAST's exact qutils.correct_fasta
# so @SQ names and contig counts (>=500 bp) match QUAST's internal checks 100%.
python3 - "$pre_fa" "$post_fa" "$ref_fa" "$workdir" <<'PY'
import os, sys
from quast_libs import qconfig, qutils

pre_fa, post_fa, ref_fa, workdir = sys.argv[1:5]
qconfig.min_contig = 500
qconfig.no_check = False

qutils.correct_fasta(pre_fa, 500, os.path.join(workdir, "pre.target.fa"), is_reference=False)
qutils.correct_fasta(post_fa, 500, os.path.join(workdir, "post.target.fa"), is_reference=False)
qutils.correct_fasta(ref_fa, 500, os.path.join(workdir, "ref.target.fa"), is_reference=True)
PY

# Optional evaluation-only read-depth cap (-S7d / step7_max_depth, default 50x matching Tapestry; 0 = uncapped)
_lookup_seqkit_bp() {
	local tsv="$1" target="$2"
	[ -s "$tsv" ] && [ -f "$target" ] || return 1
	python3 - "$tsv" "$(readlink -f "$target" 2>/dev/null || echo "$target")" <<'PY'
import csv, os, sys
tsv, rp = sys.argv[1], sys.argv[2]
for r in csv.DictReader(open(tsv, encoding="utf-8"), delimiter="\t"):
    if os.path.realpath(r.get("file", "")) == rp:
        s = int(str(r.get("sum_len", "0")).replace(",", "") or 0)
        if s > 0:
            print(s)
            sys.exit(0)
sys.exit(1)
PY
}

if [[ "$max_qc_depth" =~ ^[0-9]+$ ]] && [ "$max_qc_depth" -gt 0 ] && [ -s "$workdir/post.target.fa" ]; then
	qc_asm_bp=$(awk '!/^>/{b+=length($0)} END{print b+0}' "$workdir/post.target.fa")
	if [ "$qc_asm_bp" -gt 0 ]; then
		target_qc_bp=$(( max_qc_depth * qc_asm_bp ))
		_sub_pids=()
		_did_ill_sub=0
		_did_lr_sub=0
		_s0_dir="$(dirname "$(dirname "$workdir")")/0.Read_QC"
		if [ "$has_ill" -eq 1 ]; then
			r1_qc_bp=$(_lookup_seqkit_bp "$_s0_dir/illumina_seqkit_raw.tsv" "${ill_prefix}_1.fastq.gz" 2>/dev/null || true)
			if [ -z "$r1_qc_bp" ]; then
				r1_qc_bp=$(pigz -p "$threads" -dc "${ill_prefix}_1.fastq.gz" | awk 'NR%4==2{b+=length($0)} END{print b+0}')
			fi
			r2_qc_bp=$(_lookup_seqkit_bp "$_s0_dir/illumina_seqkit_raw.tsv" "${ill_prefix}_2.fastq.gz" 2>/dev/null || true)
			if [ -n "$r2_qc_bp" ]; then
				ill_qc_bp=$(( r1_qc_bp + r2_qc_bp ))
			else
				ill_qc_bp=$(( r1_qc_bp * 2 ))
			fi
			if [ "$ill_qc_bp" -gt $(( target_qc_bp * 11 / 10 )) ]; then
				ill_qc_frac=$(awk -v t="$target_qc_bp" -v tot="$ill_qc_bp" 'BEGIN{printf "%.6f", t/tot}')
				sub_t=$(( threads > 3 ? threads / 3 : 1 ))
				echo "Step 7 QUAST depth cap (-S7d ${max_qc_depth}x): subsampling Illumina ~$((ill_qc_bp / qc_asm_bp))x -> ${max_qc_depth}x (frac=$ill_qc_frac, seed=42)..."
				seqtk sample -s 42 "${ill_prefix}_1.fastq.gz" "$ill_qc_frac" | pigz -c --fast -p "$sub_t" > "$workdir/qc_sub_ill_1.fastq.gz" &
				_sub_pids+=("$!")
				seqtk sample -s 42 "${ill_prefix}_2.fastq.gz" "$ill_qc_frac" | pigz -c --fast -p "$sub_t" > "$workdir/qc_sub_ill_2.fastq.gz" &
				_sub_pids+=("$!")
				_did_ill_sub=1
			fi
		fi
		if [ "$has_lr" -eq 1 ]; then
			lr_qc_bp=$(_lookup_seqkit_bp "$_s0_dir/long_reads_seqkit_raw.tsv" "$lr_input" 2>/dev/null || true)
			if [ -z "$lr_qc_bp" ]; then
				if [[ "$lr_input" == *.gz ]]; then
					lr_qc_bp=$(pigz -p "$threads" -dc "$lr_input" | awk 'NR%4==2{b+=length($0)} END{print b+0}')
				else
					lr_qc_bp=$(awk 'NR%4==2{b+=length($0)} END{print b+0}' "$lr_input")
				fi
			fi
			if [ "$lr_qc_bp" -gt $(( target_qc_bp * 11 / 10 )) ]; then
				lr_qc_frac=$(awk -v t="$target_qc_bp" -v tot="$lr_qc_bp" 'BEGIN{printf "%.6f", t/tot}')
				sub_lr_t=$(( threads > 3 ? threads / 3 : 1 ))
				echo "Step 7 QUAST depth cap (-S7d ${max_qc_depth}x): subsampling long reads ~$((lr_qc_bp / qc_asm_bp))x -> ${max_qc_depth}x (frac=$lr_qc_frac, seed=42)..."
				seqtk sample -s 42 "$lr_input" "$lr_qc_frac" | pigz -c --fast -p "$sub_lr_t" > "$workdir/qc_sub_lr.fq.gz" &
				_sub_pids+=("$!")
				_did_lr_sub=1
			fi
		fi
		if [ "${#_sub_pids[@]}" -gt 0 ]; then
			wait "${_sub_pids[@]}"
		fi
		if [ "$_did_ill_sub" -eq 1 ] && [ -s "$workdir/qc_sub_ill_1.fastq.gz" ] && [ -s "$workdir/qc_sub_ill_2.fastq.gz" ]; then
			ill_prefix="$workdir/qc_sub_ill"
		fi
		if [ "$_did_lr_sub" -eq 1 ] && [ -s "$workdir/qc_sub_lr.fq.gz" ]; then
			lr_input="$workdir/qc_sub_lr.fq.gz"
		fi
	fi
fi

# Select modern SIMD short-read aligner (bwa-mem3 -> bwa-mem2 -> bwa)
sr_bin=""
if [ "$has_ill" -eq 1 ]; then
	for cand in "$aligner_pref" bwa-mem3 bwa-mem2 bwa; do
		if [ -n "$cand" ] && [ "$cand" != "auto" ] && [ "$cand" != "bowtie2" ] && command -v "$cand" >/dev/null 2>&1; then
			sr_bin="$cand"
			break
		fi
	done
fi

mm2_preset="map-pb"
[ "$lr_tech" == "ont" ] && mm2_preset="map-ont"

sort_thr=$(( threads > 4 ? threads / 3 : 1 ))
[ "$sort_thr" -gt 12 ] && sort_thr=12

# Pre-build all 3 short-read FM-indexes concurrently (single-threaded indexers run 3x faster in parallel!)
if [ "$has_ill" -eq 1 ] && [ -n "$sr_bin" ]; then
	for _tfa in "$workdir/pre.target.fa" "$workdir/post.target.fa" "$workdir/ref.target.fa"; do
		[ -s "$_tfa" ] && "$sr_bin" index "$_tfa" >/dev/null 2>&1 &
	done
	wait
fi

# Ephemeral QUAST evaluation BAMs are deleted immediately after quast.py finishes; use level=1 fast BGZF deflate
align_short_to_target() {
	local target_fa="$1" out_bam="$2"
	"$sr_bin" mem -t "$threads" "$target_fa" "${ill_prefix}_1.fastq.gz" "${ill_prefix}_2.fastq.gz" 2>/dev/null \
		| samtools fixmate -m -u -@ 2 - - \
		| samtools sort -l 1 -m 1G -@ "$sort_thr" -u -T "${out_bam}.stmp" - \
		| samtools markdup -r -@ 4 --output-fmt "bam,level=1" - "$out_bam" 2>/dev/null
	rm -f "${target_fa}".bwt* "${target_fa}".pac "${target_fa}".ann "${target_fa}".amb "${target_fa}".sa "${target_fa}".0123 "${out_bam}".stmp* 2>/dev/null || true
}

align_long_to_target() {
	local target_fa="$1" out_bam="$2"
	minimap2 -ax "$mm2_preset" -t "$threads" "$target_fa" "$lr_input" 2>/dev/null \
		| samtools sort -l 1 -m 1G -@ "$sort_thr" -T "${out_bam}.stmp" -o "$out_bam" -
	rm -f "${out_bam}".stmp* 2>/dev/null || true
}

build_combined_target_bam() {
	local tag="$1" target_fa="$2" out_bam="$3"
	local sr_bam="$workdir/${tag}.sr.bam"
	local lr_bam="$workdir/${tag}.lr.bam"
	[ -s "$target_fa" ] || return 0

	if [ "$has_ill" -eq 1 ] && [ -n "$sr_bin" ]; then
		align_short_to_target "$target_fa" "$sr_bam"
	fi
	if [ "$has_lr" -eq 1 ]; then
		align_long_to_target "$target_fa" "$lr_bam"
	fi

	if [ -f "$sr_bam" ] && [ -f "$lr_bam" ]; then
		samtools merge -f -@ "$threads" -O "bam,level=1" --write-index "${out_bam}##idx##${out_bam}.bai" "$sr_bam" "$lr_bam"
		if [ "$tag" != "post" ]; then
			rm -f "$sr_bam" "$lr_bam"
		fi
	elif [ -f "$sr_bam" ]; then
		if [ "$tag" == "post" ]; then
			cp -f "$sr_bam" "$out_bam"
		else
			mv -f "$sr_bam" "$out_bam"
		fi
		samtools index -@ "$threads" "$out_bam"
	elif [ -f "$lr_bam" ]; then
		if [ "$tag" == "post" ]; then
			cp -f "$lr_bam" "$out_bam"
		else
			mv -f "$lr_bam" "$out_bam"
		fi
		samtools index -@ "$threads" "$out_bam"
	fi
}

build_combined_target_bam "pre"  "$workdir/pre.target.fa"  "$workdir/pre_quast.bam"
build_combined_target_bam "post" "$workdir/post.target.fa" "$workdir/post_quast.bam"
build_combined_target_bam "ref"  "$workdir/ref.target.fa"  "$workdir/ref_quast.bam"
rm -f "$workdir"/*.target.fa 2>/dev/null || true
