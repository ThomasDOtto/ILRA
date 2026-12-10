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

[ -z "$workdir" ] && { echo "Usage: prepare_quast_bams.sh <pre_fa> <post_fa> <ref_fa> <ill_prefix> <lr_file> <pb|ont> <threads> <comp_lvl> <workdir> [aligner]" >&2; exit 1; }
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

align_short_to_target() {
	local target_fa="$1" out_bam="$2"
	"$sr_bin" index "$target_fa" >/dev/null 2>&1
	"$sr_bin" mem -t "$threads" "$target_fa" "${ill_prefix}_1.fastq.gz" "${ill_prefix}_2.fastq.gz" 2>/dev/null \
		| samtools fixmate -m -u -@ 2 - - \
		| samtools sort -l 1 -m 1G -@ "$sort_thr" -u -T "${out_bam}.stmp" - \
		| samtools markdup -r -@ 4 --output-fmt "bam,level=$comp_lvl" - "$out_bam" 2>/dev/null
	rm -f "${target_fa}".bwt* "${target_fa}".pac "${target_fa}".ann "${target_fa}".amb "${target_fa}".sa "${target_fa}".0123 "${out_bam}".stmp* 2>/dev/null || true
}

align_long_to_target() {
	local target_fa="$1" out_bam="$2"
	minimap2 -ax "$mm2_preset" -t "$threads" "$target_fa" "$lr_input" 2>/dev/null \
		| samtools sort -l "$comp_lvl" -m 1G -@ "$sort_thr" -T "${out_bam}.stmp" -o "$out_bam" -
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
		samtools merge -f -@ "$threads" -O "bam,level=$comp_lvl" --write-index "${out_bam}##idx##${out_bam}.bai" "$sr_bam" "$lr_bam"
		rm -f "$sr_bam" "$lr_bam"
	elif [ -f "$sr_bam" ]; then
		mv -f "$sr_bam" "$out_bam"
		samtools index -@ "$threads" "$out_bam"
	elif [ -f "$lr_bam" ]; then
		mv -f "$lr_bam" "$out_bam"
		samtools index -@ "$threads" "$out_bam"
	fi
}

build_combined_target_bam "pre"  "$workdir/pre.target.fa"  "$workdir/pre_quast.bam"
build_combined_target_bam "post" "$workdir/post.target.fa" "$workdir/post_quast.bam"
build_combined_target_bam "ref"  "$workdir/ref.target.fa"  "$workdir/ref_quast.bam"
rm -f "$workdir"/*.target.fa 2>/dev/null || true
