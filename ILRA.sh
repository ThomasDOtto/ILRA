#!/bin/bash
# Authors: José Luis Ruiz & Thomas Dan Otto
# License: GNU General Public License v3.0
# https://github.com/ThomasDOtto/ILRA

########## ILRA v2.1
base64 -d <<<"H4sIAAAAAAAAA7VVyUoEMRC95yvq5ChoR+YbPIkgiHgK1HjTg8zB8SL18aa2LE2PjJ0xTaeTl6pXL1t1AEAusLZ0nsJznGsx0imh0WoMQBKC/qSxFoLGMzJPh8xseT5pmSCmBY/OhuASr4J3kblk9tIqfV0x+VYTKF3S+QqgbRfQcImfjCBecYUOIZp5BJkIFhFtPHE0eh914QQbhF22TdKSGiP38xNBW25Su9mOYytA0Cx0rFzc3vnyQJQRhWyAraMGkqBIfTyXREDujBQ0mkW0h9dFnrwnmeCFF4Qpq0nbRdu9spO8phVRHm+xPnFWSGtRzKcncaXHqI9XJfGAmASJkyO5/vxOeZC/TJL9k7ydSdNNWCzFx/iwIGpzDeqcLcWZIa8h5gjgQxFVWxsPTZJF5hAx/H7RzlRkARdCrc4GR8uRSZ1SpptZmUawVRpoTjQBjWArRZQ8pTmfmJxapGJ6TLHD1LnYjYio/wwnb/8ihpFl0jQTYalzWERtVPJ6SwrmWbyzszT4nyKwF8ErETs7z2hnEIH+W6tnQqYdZWv8TEidp40Fw6iaBBw+E5JqoT0TVqg5E9LV9K8YuYV8h7ejAUawlSI2/V3fMPl6bF3CnPEw0wAW7h+evt6/4QKe3/Yfr59wN8Hj4bCfYHu73YYfi5OSru8KAAA=" | gunzip 2>/dev/null || true
echo -e "\n\nCurrent time: $(date)\n"
start=$(date +%s)

if [ -z "${FONTCONFIG_FILE:-}" ] && [ -f "/opt/conda/etc/fonts/fonts.conf" ]; then
	export FONTCONFIG_PATH="/opt/conda/etc/fonts"
	export FONTCONFIG_FILE="/opt/conda/etc/fonts/fonts.conf"
fi
ILRA_SCRIPT_DIR=$( cd "$( dirname "${BASH_SOURCE[0]}" )" &> /dev/null && pwd )
arguments=("$@")
source "$ILRA_SCRIPT_DIR/scripts/parse_options.sh"
source "$ILRA_SCRIPT_DIR/scripts/provenance.sh"

##### Dry-run mode (validates everything without modifying $dir)
if [ "$dry_run" == "yes" ]; then
	source "$ILRA_SCRIPT_DIR/scripts/dry_run.sh"
	exit $?
fi

echo -e "ILRA v${ILRA_VERSION} (commit: $(ilra_pipeline_commit))"
echo -e "Run 'ILRA.sh -h' for help or pass '-options scripts/config_template.yaml' for YAML-driven configuration.\n"

##### Pre-flight file existence checks
if [ ! -f "$assembly" ]; then
	echo -e "ERROR: Input assembly does not exist: $assembly"
	exit 1
fi
if [ "$perform_correction" == "yes" ] && [ "${illumina_reads_is_acc:-0}" -eq 0 ]; then
	if [ ! -f "${illuminaReads}_1.fastq.gz" ] || [ ! -f "${illuminaReads}_2.fastq.gz" ]; then
		echo -e "ERROR: Illumina paired-end files not found: ${illuminaReads}_1.fastq.gz / ${illuminaReads}_2.fastq.gz"
		echo -e "Check naming/paths, pass an ENA/SRA accession, or pass '-C no' to run without Illumina reads."
		exit 1
	fi
fi
if [ -n "$reference" ] && [ ! -f "$reference" ]; then
	echo -e "ERROR: Reference FASTA does not exist: $reference"
	exit 1
fi
if [ -n "$gff_file" ] && [ ! -f "$gff_file" ]; then
	echo -e "ERROR: Reference GFF/BED file does not exist: $gff_file"
	exit 1
fi
if [ -n "${ref_proteome:-}" ] && [ ! -f "$ref_proteome" ]; then
	echo -e "ERROR: Reference proteome FASTA (-faa) does not exist: $ref_proteome"
	exit 1
fi
if [ -n "${host_reference:-}" ] && [ ! -f "$host_reference" ]; then
	echo -e "ERROR: Host reference FASTA (-Hr) does not exist: $host_reference"
	exit 1
fi
if [ -n "$correctedReads" ] && [ "${corrected_reads_is_acc:-0}" -eq 0 ] && [ ! -f "$correctedReads" ]; then
	echo -e "ERROR: Corrected long reads file does not exist: $correctedReads"
	exit 1
fi

##### Signal Trap for Scoped Kraken2 Daemon Cleanup
export ILRA_THREADS="$cores"
_ilra_k2_tmp=""
_ilra_cleanup_trap() {
	if [ -n "$_ilra_k2_tmp" ] && [ -d "$_ilra_k2_tmp" ]; then
		command -v k2 >/dev/null 2>&1 && TMPDIR="$_ilra_k2_tmp" k2 clean --stop-daemon &>/dev/null || true
		rm -rf "$_ilra_k2_tmp" 2>/dev/null || true
	fi
}
trap '_ilra_cleanup_trap; exit 130' INT
trap '_ilra_cleanup_trap; exit 143' TERM

##### Resume / Overwrite Handling
if [[ "$debug" == "all" ]] && [[ -d "$dir" ]] && [ -n "$(ls -A "$dir" 2>/dev/null | grep -E '^[0-9]\.')" ]; then
	step_to_resume=$(ls -1 "$dir" | grep -E '^[0-9]\.' | sort | tail -1 | sed 's/\..*//')
	if [ "$non_interactive" == "no" ]; then
		echo -e "\nOutput directory $dir already contains step folders; resuming from step${step_to_resume} in 30s (Ctrl+C to abort, or use -d / -y yes)..."
		secs=30
		while [ "$secs" -gt 0 ]; do
			echo -ne "$secs\033[0K\r"
			sleep 1
			: $((secs--))
		done
		export debug="step${step_to_resume}"
		debug_step="$debug"
	else
		echo -e "\nNon-interactive run: cleaning previous step folders in $dir for full rerun (debug_step=all)."
	fi
fi

##### Database Pre-flight Checks (Step 6 Decontamination)
if [[ "$mode" == "blast" || "$mode" == "taxon" || "$mode" == "both" ]]; then
	mkdir -p "$databases"
	if [[ "$mode" == "taxon" || "$mode" == "both" ]]; then
		_kdb_path="$databases/$kraken2_databases"
		[[ "$kraken2_databases" == /* ]] && _kdb_path="$kraken2_databases"
		if [[ ! -f "$_kdb_path/hash.k2d" ]] && [[ "$kraken2_databases" == "k2_pluspfp" ]]; then
			for _alt_kdb in k2_pluspfp_16gb k2_pluspf k2_eupathdb48 k2_core_nt standard_eupathdb_48_kraken2_db; do
				if [ -f "$databases/$_alt_kdb/hash.k2d" ]; then
					kraken2_databases="$_alt_kdb"
					_kdb_path="$databases/$_alt_kdb"
					break
				fi
			done
		fi
		if [[ ! -f "$databases/taxdump/names.dmp" ]] || [[ ! -f "$databases/taxdump/nodes.dmp" ]] || [[ ! -f "$_kdb_path/hash.k2d" ]]; then
			echo -e "\nERROR: Missing Kraken2 or NCBI taxdump databases in $databases (expected taxdump/{names,nodes}.dmp and $_kdb_path/hash.k2d)."
			echo -e "Stage official Langmead AWS k2 + NCBI databases with: bash $CURRENT_DIR_SCRIPTS/download_databases.sh -D \"$databases\" --preset pluspfp_16gb"
			echo -e "(Catalog: https://benlangmead.github.io/aws-indexes/k2 | or run with '-m light' to skip Step 6 decontamination)."
			exit 1
		fi
	fi
	if [[ "$mode" == "blast" || "$mode" == "both" ]]; then
		for _req_db in contam_in_euks.fa contam_in_prok.fa adaptors_for_screening_euks.fa adaptors_for_screening_proks.fa mito.ndb taxdb.btd rrna; do
			if [[ ! -f "$databases/$_req_db" ]]; then
				echo -e "\nERROR: Missing NCBI FCS database '$_req_db' in $databases (mode=$mode). Run with '-m light' or '-m taxon' to skip."
				exit 1
			fi
		done
	fi
fi

mkdir -p "$dir" "$dir/QC_and_others/tables" "$dir/QC_and_others/plots"
record_run_parameters

##### Optional ENA / SRA Auto-Download for -I, -c, and -rlr
if [ "${illumina_reads_is_acc:-0}" -eq 1 ]; then
	echo -e "\nDownloading paired-end Illumina reads from ENA/SRA ($illuminaReads, compression_level=$compression_level)..."
	mkdir -p "$dir/0.Read_QC/ena_reads"
	illuminaReads=$(python3 "$CURRENT_DIR_SCRIPTS/ena_download.py" --accession "$illuminaReads" --mode paired --download --dest-dir "$dir/0.Read_QC/ena_reads" --out-name "illumina_ena" --threads "$cores" --compression-level "$compression_level")
	illumina_reads="$illuminaReads"
fi
if [ "${corrected_reads_is_acc:-0}" -eq 1 ]; then
	echo -e "\nDownloading corrected/long reads from ENA/SRA ($correctedReads, compression_level=$compression_level)..."
	mkdir -p "$dir/0.Read_QC/ena_reads"
	correctedReads=$(python3 "$CURRENT_DIR_SCRIPTS/ena_download.py" --accession "$correctedReads" --mode long --download --dest-dir "$dir/0.Read_QC/ena_reads" --out-name "long_reads_ena" --threads "$cores" --compression-level "$compression_level")
	corrected_reads="$correctedReads"
fi
if [ "${raw_long_reads_is_acc:-0}" -eq 1 ]; then
	echo -e "\nDownloading raw long reads from ENA/SRA ($raw_long_reads, compression_level=$compression_level)..."
	mkdir -p "$dir/0.Read_QC/ena_reads"
	raw_long_reads=$(python3 "$CURRENT_DIR_SCRIPTS/ena_download.py" --accession "$raw_long_reads" --mode long --download --dest-dir "$dir/0.Read_QC/ena_reads" --out-name "raw_long_reads_ena" --threads "$cores" --compression-level "$compression_level")
fi

orig_assembly_input="$assembly"
orig_illumina_input="$illuminaReads"
orig_corrected_input="$correctedReads"
if [[ "$assembly" == *.gz ]]; then
	echo -e "Decompressing gzipped input assembly into $dir/input_assembly.fasta..."
	pigz -p "$cores" -dc "$assembly" > "$dir/input_assembly.fasta"
	assembly="$dir/input_assembly.fasta"
fi

n_init_contigs=$(grep -c ">" "$assembly" || echo 1)
if [[ "$blocks_size" -gt "$n_init_contigs" ]] && [[ "$n_init_contigs" -gt 0 ]]; then
	blocks_size=$n_init_contigs
fi

echo -e "=== Effective ILRA Configuration ==="
echo -e "  assembly          = $assembly"
echo -e "  output            = $dir"
echo -e "  name              = $name"
echo -e "  illumina_reads    = ${illuminaReads:-none} (correction=$perform_correction)"
echo -e "  corrected_reads   = ${correctedReads:-none} ($long_reads_technology)"
echo -e "  reference         = ${reference:-none}"
echo -e "  gff_file          = ${gff_file:-none}"
[ -n "${ref_proteome:-}" ] && echo -e "  ref_proteome      = $ref_proteome"
[ -n "${host_reference:-}" ] && echo -e "  host_reference    = $host_reference (min_aligned_frac=$host_min_aligned_frac)"
echo -e "  mode              = $mode (taxon_id=$taxonid)"
echo -e "  polisher          = $polisher_engine (guard=$polishing_guard)"
echo -e "  threads / blocks  = $cores / $blocks_size (java_memory=$java_memory)"
echo -e "  steps             = $debug_step -> $end_step\n"

_check_end_step() {
	local completed="$1"
	if [ "$end_step" == "$completed" ]; then
		echo -e "\nReached requested end_step='$end_step'. Finalizing provenance and stopping cleanly."
		write_provenance
		exit 0
	fi
}

_format_final_assembly() {
	local src_fa="$1" dst_fa="$2"
	if [ -z "$reference" ]; then
		perl -nle 'if (/>(\S+)$/){ $n=$1; print ">".$ENV{name}."_".$n } else { print }' < "$src_fa" \
			| ILRA.fasta2singleLine.pl - \
			| awk '/^>/ { if (h) {printf("%s_%d\n%s", h, len, seq)} h=$0; seq=""; len=0; next} NF > 0 {seq = seq $0 "\n"; len += length()} END { if (h) {printf("%s_%d\n%s", h, len, seq)} }' > "$dst_fa"
	else
		perl -nle 'if (/>(\S+)$/){ $n=$1; print ">".$ENV{name}."_with_ref_".$n } else { print }' < "$src_fa" \
			| ILRA.fasta2singleLine.pl - \
			| awk '/^>/ { if (h) {printf("%s_%d\n%s", h, len, seq)} h=$0; seq=""; len=0; next} NF > 0 {seq = seq $0 "\n"; len += length()} END { if (h) {printf("%s_%d\n%s", h, len, seq)} }' > "$dst_fa"
	fi
}

#### STEP 0: Standalone Read-QC-Only (never trims or alters reads)
if [[ "$debug" == "all" || "$debug" == "step0" ]]; then
	if [ "$qc_reads" == "yes" ] && [ -x "$CURRENT_DIR_SCRIPTS/qc_reads_only.sh" ]; then
		time_s0=$(date +%s)
		echo -e "\n\nSTEP 0: Standalone Read QC (read-QC-only) starting... ($(date))\n"
		"$CURRENT_DIR_SCRIPTS/qc_reads_only.sh" \
			"$dir" "$cores" "${illuminaReads:-}" "${correctedReads:-}" "${raw_long_reads:-}" "$assembly" "$reference"
		time_s0_end=$(date +%s)
		record_step_time "Step 0" "Input Read QC (QC-only)" "$time_s0" "$time_s0_end" "completed"
		echo -e "STEP 0: DONE ($((time_s0_end - time_s0)) secs)"
	fi
	[ "$debug" == "step0" ] && debug="all"
	_check_end_step "step0"
fi

#### Optional Host-Read Depletion (-Hr / host_reference; evaluated after Step 0 raw QC and BEFORE -Mdc/-Mdl depth caps)
if [ -n "${host_reference:-}" ] && [ -f "$host_reference" ]; then
	if { [ -n "$illuminaReads" ] && [ -f "${illuminaReads}_1.fastq.gz" ]; } || { [ -n "$correctedReads" ] && [ -f "$correctedReads" ]; }; then
		time_hd=$(date +%s)
		echo -e "\nDepleting host reads against $host_reference (min_aligned_frac=$host_min_aligned_frac)..."
		_hd_out=$(python3 "$CURRENT_DIR_SCRIPTS/deplete_host_reads.py" \
			--host-ref "$host_reference" \
			--target-ref "${reference:-}" \
			--illumina-prefix "${illuminaReads:-}" \
			--long-reads "${correctedReads:-}" \
			--long-tech "$seq_technology" \
			--min-frac "$host_min_aligned_frac" \
			--outdir "$dir" \
			--threads "$cores" \
			--compression-level "$compression_level")
		_hd_ill=$(printf '%s\n' "$_hd_out" | sed -n 's/^ILLUMINA_OUT=//p' | tail -1)
		_hd_lr=$(printf '%s\n' "$_hd_out" | sed -n 's/^LONG_OUT=//p' | tail -1)
		if [ -n "$_hd_ill" ] && [ -f "${_hd_ill}_1.fastq.gz" ]; then
			illuminaReads="$_hd_ill"
			illumina_reads="$illuminaReads"
		fi
		if [ -n "$_hd_lr" ] && [ -f "$_hd_lr" ]; then
			correctedReads="$_hd_lr"
			corrected_reads="$correctedReads"
		fi
		time_hd_end=$(date +%s)
		record_step_time "Step 0b" "Host Read Depletion" "$time_hd" "$time_hd_end" "completed"
	fi
fi

#### Optional Deterministic Read-Depth Cap (-Mdc / -Mdl; evaluated after Step 0 Read QC on full reads)
if [ "${max_depth_illumina:-0}" -gt 0 ] || [ "${max_depth_long:-0}" -gt 0 ]; then
	mkdir -p "$dir/0.Read_QC"
	asm_bp_est=$(awk '!/^>/{b+=length($0)} END{print b+0}' "$assembly")
	if [ "$asm_bp_est" -gt 0 ]; then
		if [ "${max_depth_illumina:-0}" -gt 0 ] && [ -n "$illuminaReads" ] && [ -f "${illuminaReads}_1.fastq.gz" ]; then
			sub_ill_prefix="$dir/0.Read_QC/subsampled_illumina"
			if [ "$debug_step" != "all" ] && [ "$debug_step" != "step0" ] && [ -s "${sub_ill_prefix}_1.fastq.gz" ] && [ -s "${sub_ill_prefix}_2.fastq.gz" ]; then
				echo -e "\nReusing existing subsampled Illumina reads (${sub_ill_prefix}_{1,2}.fastq.gz) for resumed run."
				illuminaReads="$sub_ill_prefix"
				illumina_reads="$illuminaReads"
			else
				ill_total_bp=""
				if [ -s "$dir/0.Read_QC/illumina_seqkit_raw.tsv" ]; then
					ill_total_bp=$(awk -F'\t' -v t1="$(basename "${illuminaReads}_1.fastq.gz")" -v t2="$(basename "${illuminaReads}_2.fastq.gz")" 'NR>1 && ($1 == t1 || $1 == t2 || index($1, "/" t1) > 0 || index($1, "/" t2) > 0) {gsub(/,/, "", $5); s += $5} END {if (s>0) print s}' "$dir/0.Read_QC/illumina_seqkit_raw.tsv" 2>/dev/null || true)
				fi
				if [ -z "$ill_total_bp" ]; then
					r1_bp=$(pigz -p "$cores" -dc "${illuminaReads}_1.fastq.gz" | awk 'NR%4==2{b+=length($0)} END{print b+0}')
					ill_total_bp=$(( r1_bp * 2 ))
				fi
				target_ill_bp=$(( max_depth_illumina * asm_bp_est ))
				if [ "$ill_total_bp" -gt $(( target_ill_bp * 11 / 10 )) ]; then
					ill_frac=$(awk -v t="$target_ill_bp" -v tot="$ill_total_bp" 'BEGIN{printf "%.6f", t/tot}')
					half_sub=$(( cores > 2 ? cores / 2 : 1 ))
					echo -e "\nDeterministic Illumina depth cap (-Mdc ${max_depth_illumina}x): downsampling ~$((ill_total_bp / asm_bp_est))x -> ${max_depth_illumina}x (frac=$ill_frac, seed=42)..."
					seqtk sample -s 42 "${illuminaReads}_1.fastq.gz" "$ill_frac" | pigz -c -"$compression_level" -p "$half_sub" > "${sub_ill_prefix}_1.fastq.gz" &
					_sp1=$!
					seqtk sample -s 42 "${illuminaReads}_2.fastq.gz" "$ill_frac" | pigz -c -"$compression_level" -p "$half_sub" > "${sub_ill_prefix}_2.fastq.gz" &
					_sp2=$!
					wait "$_sp1" "$_sp2"
					if [ -s "${sub_ill_prefix}_1.fastq.gz" ] && [ -s "${sub_ill_prefix}_2.fastq.gz" ]; then
						illuminaReads="$sub_ill_prefix"
						illumina_reads="$illuminaReads"
					fi
				fi
			fi
		fi
		if [ "${max_depth_long:-0}" -gt 0 ] && [ -n "$correctedReads" ] && [ -f "$correctedReads" ]; then
			lr_ext="fastq"
			case "$correctedReads" in
				*.fasta|*.fa|*.fasta.gz|*.fa.gz) lr_ext="fasta" ;;
			esac
			sub_lr_file="$dir/0.Read_QC/subsampled_long_reads.${lr_ext}.gz"
			if [ "$debug_step" != "all" ] && [ "$debug_step" != "step0" ] && [ -s "$sub_lr_file" ]; then
				echo -e "\nReusing existing subsampled long reads ($sub_lr_file) for resumed run."
				correctedReads="$sub_lr_file"
				corrected_reads="$correctedReads"
			else
				lr_total_bp=""
				if [ -s "$dir/0.Read_QC/long_reads_seqkit_raw.tsv" ]; then
					lr_total_bp=$(awk -F'\t' -v target="$(basename "$correctedReads")" 'NR>1 && ($1 == target || index($1, "/" target) > 0) {gsub(/,/, "", $5); if ($5+0 > 0) {print $5; exit}}' "$dir/0.Read_QC/long_reads_seqkit_raw.tsv" 2>/dev/null || true)
				fi
				if [ -z "$lr_total_bp" ]; then
					if [[ "$correctedReads" == *.gz ]]; then
						lr_total_bp=$(pigz -p "$cores" -dc "$correctedReads" | seqtk seq -A - | awk '!/^>/{b+=length($0)} END{print b+0}')
					else
						lr_total_bp=$(seqtk seq -A "$correctedReads" | awk '!/^>/{b+=length($0)} END{print b+0}')
					fi
				fi
				target_lr_bp=$(( max_depth_long * asm_bp_est ))
				if [ "$lr_total_bp" -gt $(( target_lr_bp * 11 / 10 )) ]; then
					lr_frac=$(awk -v t="$target_lr_bp" -v tot="$lr_total_bp" 'BEGIN{printf "%.6f", t/tot}')
					echo -e "\nDeterministic long-read depth cap (-Mdl ${max_depth_long}x): downsampling ~$((lr_total_bp / asm_bp_est))x -> ${max_depth_long}x (frac=$lr_frac, seed=42)..."
					seqtk sample -s 42 "$correctedReads" "$lr_frac" | pigz -c -"$compression_level" -p "$cores" > "$sub_lr_file"
					if [ -s "$sub_lr_file" ]; then
						correctedReads="$sub_lr_file"
						corrected_reads="$correctedReads"
					fi
				fi
			fi
		fi
	fi
fi

#### STEP 1: Contig Size Filtering & Header Sanitization
if [[ "$debug" == "all" || "$debug" == "step1" ]]; then
	test_installation_dependencies.sh step1
	time1=$(date +%s)
	echo -e "\n\nSTEP 1: Size filtering starting... ($(date))\n"
	mkdir -p "$dir/1.Filtering"; cd "$dir/1.Filtering" || exit 1; rm -rf ./*
	echo -e "### Excluded contigs and length based on length threshold of $contigs_threshold_size: (ILRA.removesmalls.pl)" > ../Excluded.contigs.fofn
	ILRA.fasta2singleLine.pl "$assembly" \
		| ILRA.removesmalls.pl "$contigs_threshold_size" - \
		| sed 's/|/_/g' \
		| ILRA.fasta2singleLine.pl - \
		| awk -F ' ' '{ if ($0 ~ /^>/) { print $1;} else { print $0}}' \
		| sed '/[[:punct:]]*/{s/[^[:alnum:][:space:]>_]/_/g}' > 01.assembly.fa
	short_contigs=$(grep -v "###" ../Excluded.contigs.fofn | awk 'NF' | cut -f1 | tr '\n' '|')
	ILRA.removesmalls.R "$PWD/01.assembly.fa" "$assembly" "$short_contigs" "$cores" &> removesmalls_R_log_out.txt
	makeblastdb -dbtype nucl -in "$dir/1.Filtering/01.assembly.fa" >/dev/null 2>&1
	if [ -n "$short_contigs" ]; then
		echo -e "\nDiscarded $(echo -n "$short_contigs" | sed 's,|$,,g' | tr '|' '\n' | awk 'NF' | wc -l) short contigs (< ${contigs_threshold_size} bp): $(grep 'overall alignment rate' Contigs_length_stats.txt 2>/dev/null)"
	fi
	echo "Before Step 1:"; assembly-stats "$assembly" | head -n 2
	echo -e "\nAfter Step 1:"; assembly-stats 01.assembly.fa | head -n 2
	time2=$(date +%s)
	record_step_time "Step 1" "Contig Size Filtering" "$time1" "$time2" "completed"
	echo -e "\nSTEP 1: DONE ($((time2 - time1)) secs)"
	debug="all"
	_check_end_step "step1"
fi

#### STEP 2a: Self-Alignment (BLAST+ -mt_mode 1 or minimap2 -x asm5) & Contained Contig Removal
if [[ "$debug" == "all" || "$debug" == "step2a" ]]; then
	if [[ ! -d "$dir/1.Filtering" ]]; then
		mkdir -p "$dir/1.Filtering"; ln -sf "$assembly" "$dir/1.Filtering/01.assembly.fa"
	fi
	_s2a_bp=$(awk '!/^>/{b+=length($0)} END{print b+0}' "$dir/1.Filtering/01.assembly.fa")
	_eff_s2a_engine="$step2a_engine"
	if [ "$_eff_s2a_engine" == "auto" ]; then
		if [ "${step2a_auto_mb:-100}" -gt 0 ] && [ "$_s2a_bp" -ge $(( step2a_auto_mb * 1000000 )) ] && command -v minimap2 >/dev/null 2>&1; then
			_eff_s2a_engine="minimap2"
		else
			_eff_s2a_engine="blast"
		fi
	fi
	step2a_engine_effective="$_eff_s2a_engine"
	step2a_engine="$_eff_s2a_engine" test_installation_dependencies.sh step2a
	time1=$(date +%s)
	mkdir -p "$dir/2.MegaBLAST"; cd "$dir/2.MegaBLAST" || exit 1; rm -rf ./*

	if [ "$_eff_s2a_engine" == "minimap2" ]; then
		_s2a_mb_disp=$(awk -v b="$_s2a_bp" 'BEGIN { printf "%.2f", b / 1000000.0 }')
		echo -e "\n\nSTEP 2a: Self-minimap2 (-x asm5, repeat-safe engine; assembly=${_s2a_mb_disp} Mbp) & contained contig filtering starting... ($(date))\n"
		_end_win=$(( (contained_end_deviation > overlap_end_deviation ? contained_end_deviation : overlap_end_deviation) * 4 ))
		[ "$_end_win" -lt 5000 ] && _end_win=5000
		echo -e "STEP 2a: Identifying contained contigs (identity > ${overlap_identity}%, length > ${overlap_length} bp, fraction > ${overlap_fraction}%)..."
		\time -f "mem=%K RSS=%M elapsed=%E cpu.sys=%S .user=%U" python3 "$CURRENT_DIR_SCRIPTS/step2a_minimap2.py" \
			--input-fasta "$dir/1.Filtering/01.assembly.fa" \
			--workdir "$dir/2.MegaBLAST" \
			--threads "$cores" \
			--overlap-identity "$overlap_identity" \
			--overlap-length "$overlap_length" \
			--overlap-fraction "$overlap_fraction" \
			--end-window "$_end_win" &>> minimap2_step2a_log_out.txt
		echo -e "\n### Excluded contigs that are contained in others: (minimap2 -x asm5/step2a_minimap2.py)" >> ../Excluded.contigs.fofn
		cat List.Contained.fofn >> ../Excluded.contigs.fofn
		record_step_time "Step 2a" "minimap2 asm5 Containment" "$time1" "$(date +%s)" "completed"
	else
		if [[ ! -f "$dir/1.Filtering/01.assembly.fa.nhr" ]] && [[ ! -f "$dir/1.Filtering/01.assembly.fa.nin" ]] && [[ ! -f "$dir/1.Filtering/01.assembly.fa.ndb" ]]; then
			makeblastdb -dbtype nucl -in "$dir/1.Filtering/01.assembly.fa" >/dev/null 2>&1
		fi
		echo -e "\n\nSTEP 2a: Self-MegaBLAST (BLAST+ -mt_mode 1) & contained contig filtering starting... ($(date))\n"
		mb_dust_opt="no"
		mb_soft_opt="false"
		if [ "$megablast_dust" == "yes" ]; then
			mb_dust_opt="yes"
			mb_soft_opt="true"
		fi

		BATCH_SIZE="$blast_batch_size" \time -f "mem=%K RSS=%M elapsed=%E cpu.sys=%S .user=%U" \
			blastn -task megablast -mt_mode 1 -num_threads "$cores" \
			-word_size "$megablast_word_size" -dust "$mb_dust_opt" -soft_masking "$mb_soft_opt" \
			-reward 1 -penalty -3 -window_size 0 \
			-perc_identity "$overlap_identity" -evalue "$megablast_evalue" \
			-outfmt 6 -db "$dir/1.Filtering/01.assembly.fa" -query "$dir/1.Filtering/01.assembly.fa" \
			-out comp.self1.raw.blast &> megablast_log_out.txt

		awk -v overlap_identity="$overlap_identity" -v overlap_length="$overlap_length" \
			'$3 > overlap_identity && $4 > overlap_length && $1 != $2' comp.self1.raw.blast > comp.self1.blast
		rm -f comp.self1.raw.blast
		ILRA.addLengthBlast.pl "$dir/1.Filtering/01.assembly.fa" "$dir/1.Filtering/01.assembly.fa" comp.self1.blast &> /dev/null

		echo -e "STEP 2a: Identifying contained contigs (identity > ${overlap_identity}%, length > ${overlap_length} bp, fraction > ${overlap_fraction}%)..."
		awk -v overlap_identity="$overlap_identity" -v overlap_length="$overlap_length" '$3 > overlap_identity && $4 > overlap_length && $13 < $14' comp.self1.blast.length \
			| ILRA.getOverlap.pl > 02.ListContained.txt
		awk -v overlap_fraction="$overlap_fraction" '$4 > overlap_fraction {print $1}' 02.ListContained.txt > List.Contained.fofn
		echo -e "\n### Excluded contigs that are contained in others: (MegaBLAST/ILRA.getOverlap.pl/ILRA.deleteContigs.pl)" >> ../Excluded.contigs.fofn
		cat List.Contained.fofn >> ../Excluded.contigs.fofn
		ILRA.deleteContigs.pl List.Contained.fofn "$dir/1.Filtering/01.assembly.fa" 02.assembly.fa
		awk -v overlap_identity="$overlap_identity" -v overlap_length="$overlap_length" '$3 > overlap_identity && $4 > overlap_length' comp.self1.blast.length \
			| ILRA.deleteEntryinBlast.pl List.Contained.fofn > Blast.merge.blast.length
		time2a_end=$(date +%s)
		record_step_time "Step 2a" "BLAST+ MegaBLAST Containment" "$time1" "$time2a_end" "completed"
	fi
	debug="all"
	_check_end_step "step2a"
fi

#### STEP 2b: Overlap Validation & Merging via bwa-mem3 + Streaming findoverlaps
if [[ "$debug" == "all" || "$debug" == "step2b" ]]; then
	test_installation_dependencies.sh step2b
	time2b=$(date +%s)
	echo -e "\n\nSTEP 2b: Overlap validation & merging starting... ($(date))\n"
	cd "$dir/2.MegaBLAST" || exit 1
	if [ "$perform_correction" == "yes" ] && [ -f "${illuminaReads}_1.fastq.gz" ]; then
		echo -e "Step 2b alignment parameters: aligner=$step2b_aligner, insert_range=$InsertsizeRange, compression_level=1 (ephemeral BAM)"
		\time -f "mem=%K RSS=%M elapsed=%E cpu.sys=%S .user=%U" ILRA.runAlignment_step2b.sh \
			02.assembly.fa "${illuminaReads}_1.fastq.gz" "${illuminaReads}_2.fastq.gz" \
			first "$InsertsizeRange" "$cores" 1 "$step2b_aligner" &> ILRA.runAlignment_step2b.sh_log_out.txt

		ILRA.findoverlaps_ver3.pl \
			Blast.merge.blast.length first.bam 02.assembly.fa OUT \
			"$merging_coverage_threshold" "$merging_coverage_deviation" \
			"$contained_end_deviation" "$overlap_end_deviation" \
			"$notcovered_ratio_threshold" "$merging_two_sided" \
			1> ILRA.findoverlaps_ver3.pl_log_out.txt 2> ILRA.findoverlaps_ver3.pl_log_out_perl_warnings_errors.txt

		[ -f overlap_audit_OUT.tsv ] && cp overlap_audit_OUT.tsv "$dir/QC_and_others/tables/04_overlap_merging_audit.tsv"
		[ -f overlap_merges_OUT.tsv ] && cp overlap_merges_OUT.tsv "$dir/QC_and_others/tables/04b_overlap_merged_pairs.tsv"

		echo -e "\n### New contigs merging overlapping contigs (ILRA.findoverlaps_ver3.pl):" >> ../Excluded.contigs.fofn
		if [ "$(awk '/^sequences:/ {print $2+0}' log_OUT.txt)" -eq 0 ]; then
			echo "Nothing merged by ILRA.findoverlaps_ver3.pl"
		else
			cat results_OUT.txt >> ../Excluded.contigs.fofn
		fi

		if [ "$contigs_illumina_filter" == "yes" ]; then
			echo -e "\n### Contigs not covered: (ILRA.findoverlaps_ver3.pl)" >> ../Excluded.contigs.fofn
			awk 'BEGIN {RS = ">"; FS = "\n"; ORS = ""} $2 {print ">"$0}' notcovered_OUT.fasta | grep ">" >> ../Excluded.contigs.fofn || true
			cp mergedseq_OUT.fasta 03.assembly.fa
		else
			echo -e "\nRetaining contigs without Illumina coverage (-F no)..."
			cat mergedseq_OUT.fasta notcovered_OUT.fasta > 03.assembly.fa
		fi
		find "$dir/2.MegaBLAST/" \( -name "first.bam*" -o -name "Genome*" \) -delete 2>/dev/null || true
	else
		echo -e "Illumina correction disabled or reads not provided: skipping Step 2b overlap merging.\n"
		cp 02.assembly.fa 03.assembly.fa
	fi
	echo -e "\nStep 2 summary (02.assembly.fa -> 03.assembly.fa):"
	assembly-stats 02.assembly.fa | head -n 2
	assembly-stats 03.assembly.fa | head -n 2
	time2b_end=$(date +%s)
	record_step_time "Step 2b" "Overlap Validation & Merging" "$time2b" "$time2b_end" "completed"
	echo -e "\nSTEP 2: DONE ($((time2b_end - time2b)) secs)"
	debug="all"
	_check_end_step "step2b"
fi

#### STEP 3: ABACAS2 Reference-Guided Contig Ordering
if [[ "$debug" == "all" || "$debug" == "step3" ]]; then
	test_installation_dependencies.sh step3
	if [[ ! -d "$dir/2.MegaBLAST" ]]; then
		mkdir -p "$dir/2.MegaBLAST"; ln -sf "$assembly" "$dir/2.MegaBLAST/03.assembly.fa"
	fi
	time1=$(date +%s)
	echo -e "\n\nSTEP 3: ABACAS2 starting... ($(date))\n"
	mkdir -p "$dir/3.ABACAS2"; cd "$dir/3.ABACAS2" || exit 1; rm -rf ./*
	if [ "$doAbacas2" -eq 1 ]; then
		export ABA_CHECK_OVERLAP="$abacas_check_overlap"
		export ABA_MAX_CONTIG_END="$abacas_max_contig_end"
		export ABA_GAP_SIZE="$abacas_gap_size"
		export ABA_COMPARISON="$abacas_comparison"
		export ABA_WORD_SIZE="$abacas_word_size"
		export ABA_splitContigs="$abacas_split_contigs"
		export ABA_SPLIT_PARTS="$abacas2_split"
		echo -e "ABACAS2 settings: comparison=$ABA_COMPARISON, word_size=$ABA_WORD_SIZE, min_len=$abacas_min_length, min_id=$abacas_min_identity, check_overlap=$ABA_CHECK_OVERLAP (max_end=$ABA_MAX_CONTIG_END), gap_size=$ABA_GAP_SIZE, split_contigs=$ABA_splitContigs, split_parts=$ABA_SPLIT_PARTS, blast=$abacas2_blast"
		abacas2.nonparallel.sh "$reference" "$dir/2.MegaBLAST/03.assembly.fa" "$cores" "$abacas_min_length" "$abacas_min_identity" "$abacas2_blast" \
			1> abacas_log_out.txt 2> abacas_log_out_warnings_errors.txt
		fastaq trim_Ns_at_end Genome.abacas.fasta 03b.assembly.fa

		if [ "$abacas_check_overlap" -eq 1 ] && ls ./*.overlap_report.gz >/dev/null 2>&1; then
			echo -e "\n### Overlapping contigs fused by ABACAS2 (ABA_CHECK_OVERLAP=1):" >> ../Excluded.contigs.fofn
			zcat ./*.overlap_report.gz >> ../Excluded.contigs.fofn
		fi

		echo -e "\n### Contigs NOT mapped to the reference (excluded going forward; saved in 3.ABACAS2/unplaced_abacasBin.fna):" >> ../Excluded.contigs.fofn
		if [ -s Res.abacasBin.fna ]; then
			cp Res.abacasBin.fna unplaced_abacasBin.fna
			grep ">" Res.abacasBin.fna >> ../Excluded.contigs.fofn
			n_bin=$(grep -c ">" Res.abacasBin.fna)
			n_mapped=$(grep -c ">" Genome.abacas.fasta 2>/dev/null || echo 0)
			echo -e "\n*** WARNING: ABACAS2 placed $n_mapped scaffold(s) on the reference; $n_bin contig(s) were unplaced (saved in $dir/3.ABACAS2/unplaced_abacasBin.fna)."
			assembly-stats unplaced_abacasBin.fna | head -n 2
		else
			echo "(No bin file produced by ABACAS2 - all contigs mapped to the reference)" >> ../Excluded.contigs.fofn
			echo -e "\nAll contigs were mapped to the reference by ABACAS2."
		fi

		echo -e "\n### Contigs mapped to the reference (reordered into pseudochromosomes by ABACAS2):" >> ../Excluded.contigs.fofn
		mkdir -p act_tiling
		for gff_i in ./*.contigs.gff; do
			[ -f "$gff_i" ] || continue
			cp -f "$gff_i" act_tiling/ 2>/dev/null || true
			base_i=$(basename "$gff_i")
			echo "# $(echo "$base_i" | sed 's/^[^.]*\.\([^.]*\)\..*/\1/'):" >> ../Excluded.contigs.fofn
			grep contig "$gff_i" | awk '{ print $9 }' | sed 's/^[^"]*"\([^"]*\)".*/\1/; s/.*=//' >> ../Excluded.contigs.fofn
		done
		rm -rf Ref.* Res.* ./*.coords Reference 2>/dev/null || true
	else
		echo -e "Reference genome not provided: skipping Step 3 ABACAS2.\n"
		ln -sf "$dir/2.MegaBLAST/03.assembly.fa" 03b.assembly.fa
	fi
	echo -e "\nAfter Step 3:"; assembly-stats 03b.assembly.fa | head -n 2
	time2=$(date +%s)
	record_step_time "Step 3" "ABACAS2 Reference Ordering" "$time1" "$time2" "completed"
	echo -e "\nSTEP 3: DONE ($((time2 - time1)) secs)"
	debug="all"
	_check_end_step "step3"
fi

#### STEP 4: Iterative Short-Read Polishing (iCORN2, Pilon, or Polypolish)
if [[ "$debug" == "all" || "$debug" == "step4" || "$debug" == "step4i" ]]; then
	test_installation_dependencies.sh step4
	if [[ ! -d "$dir/3.ABACAS2" ]]; then
		mkdir -p "$dir/3.ABACAS2"; ln -sf "$assembly" "$dir/3.ABACAS2/03b.assembly.fa"
	fi
	time1=$(date +%s)
	if [ "$perform_correction" == "yes" ] && [ -f "${illuminaReads}_1.fastq.gz" ] && [ "${polishing_guard:-warn}" != "off" ] && [ -f "$CURRENT_DIR_SCRIPTS/polishing_guard.py" ]; then
		if ! python3 "$CURRENT_DIR_SCRIPTS/polishing_guard.py" \
			--assembly "$dir/3.ABACAS2/03b.assembly.fa" \
			--illumina-prefix "$illuminaReads" \
			--outdir "$dir" \
			--mode "$polishing_guard" \
			--threads "$cores"; then
			exit 1
		fi
	fi
	if [[ "$polisher_engine" == "polypolish" ]]; then
		echo -e "\n\nSTEP 4: Polypolish repeat-aware short-read polishing starting... ($(date))\n"
		mkdir -p "$dir/4.polypolish"; cd "$dir/4.polypolish" || exit 1; rm -rf ./*
		if [ "$perform_correction" == "yes" ] && [ -f "${illuminaReads}_1.fastq.gz" ]; then
			echo -e "Polypolish changes per iteration:"
			\time -f "mem=%K RSS=%M elapsed=%E cpu.sys=%S .user=%U" python3 "$CURRENT_DIR_SCRIPTS/run_polypolish.py" \
				--input-fasta "$dir/3.ABACAS2/03b.assembly.fa" \
				--illumina-prefix "$illuminaReads" \
				--workdir "$dir/4.polypolish" \
				--iterations "$number_iterations_icorn" \
				--threads "$cores" \
				--low-space "$low_spa" 2>> polypolish_time_log_out.txt
			mkdir -p "$dir/7.Stats"
			cp -f 04.polypolish.final_corrections.results.txt "$dir/7.Stats/07.polypolish.final_corrections.results.txt"
		else
			echo -e "Illumina reads not provided or -C no: skipping Step 4 Polypolish.\n"
			ln -sf "$dir/3.ABACAS2/03b.assembly.fa" 04.assembly.fa
		fi
	elif [[ "$polisher_engine" == "icorn2" ]]; then
		echo -e "\n\nSTEP 4: iCORN2 polishing starting... ($(date))\n"
		mkdir -p "$dir/4.iCORN2"; cd "$dir/4.iCORN2" || exit 1
		[ "$debug" != "step4i" ] && rm -rf ./*
		if [ "$perform_correction" == "yes" ] && [ -f "${illuminaReads}_1.fastq.gz" ]; then
			echo "iCORN2 parameters: caller=$polisher_caller, aligner=$step4_aligner, reorder=$step4_reorder, parts=$parts_icorn2_split, whole_snpomatic=$icorn2_whole_snpomatic, zero_var_skip=$icorn2_zero_var_skip, skip_converged=$icorn2_skip_converged, early_stop=$icorn2_early_stop, fragment_size=$icorn2_fragment_size, min_qual=$icorn2_min_qual, max_contig=$icorn2_max_contig_size, iterations=$number_iterations_icorn, bowtie2_maxins=$bowtie2_maxins"
			\time -f "mem=%K RSS=%M elapsed=%E cpu.sys=%S .user=%U" icorn2.serial_bowtie2.sh \
				"$illuminaReads" "$icorn2_fragment_size" "$dir/3.ABACAS2/03b.assembly.fa" \
				1 "$number_iterations_icorn" "$blocks_size" "$cores" "$java_memory" \
				"$parts_icorn2_split" "$low_mem" "$low_spa" &> icorn2.serial_bowtie2.sh_log_out.txt

			for ic_d in $(find "$dir/4.iCORN2" -type d -name "ICORN2_*"); do
				( cd "$ic_d" && if ls ./*.out 1>/dev/null 2>&1; then tar cf out_all.tar ./*.out && rm -rf ./*.out; fi )
			done
			cd "$dir/4.iCORN2" || exit 1

			# Fix v1.5.3 Bug #7: use $((number_iterations_icorn + 1)) and copy so 04.assembly.fa survives tidy_tmp_files!
			cp -f "ICORN2.03b.assembly.fa.$((number_iterations_icorn + 1))" 04.assembly.fa

			# Fix v1.5.3 Bug #1: save summary inside 4.iCORN2 AND 7.Stats so Step 7 never wipes it!
			if [ "$(find "$dir/4.iCORN2" -name "*pilon.fa*" | wc -l)" -eq 0 ]; then
				icorn2.collectResults.pl "$PWD" > 04.iCORN2.final_corrections.results.txt
				{
					echo -e "### Total SNP: "
					awk '!/^###/ && NF>=9 {sum+=$6} END{print sum+0}' 04.iCORN2.final_corrections.results.txt
					echo -e "### Total INS: "
					awk '!/^###/ && NF>=9 {sum+=$7} END{print sum+0}' 04.iCORN2.final_corrections.results.txt
					echo -e "### Total DEL: "
					awk '!/^###/ && NF>=9 {sum+=$8} END{print sum+0}' 04.iCORN2.final_corrections.results.txt
					echo -e "### Total HETERO: "
					awk '!/^###/ && NF>=9 {sum+=$9} END{print sum+0}' 04.iCORN2.final_corrections.results.txt
				} >> 04.iCORN2.final_corrections.results.txt
				mkdir -p "$dir/7.Stats"
				cp 04.iCORN2.final_corrections.results.txt "$dir/7.Stats/07.iCORN2.final_corrections.results.txt"
				echo -e "\niCORN2 correction summary:"
				cat 04.iCORN2.final_corrections.results.txt
			else
				grep -E "^Corrected SNP-o-matic|^Corrected Pilon" icorn2.serial_bowtie2.sh_log_out.txt | tee 04.iCORN2.final_corrections.results.txt
			fi

			for ((i=1; i<=number_iterations_icorn; i++)); do
				if ls ./*."$i".o >/dev/null 2>&1; then
					sed -s -e $'$a\\\n' ./*."$i".o > "log.$i.out"
					rm -f ./*."$i".o
				fi
				rm -rf tmp_dir
				if [ -d "$dir/4.iCORN2/ICORN2_$i" ]; then
					( cd "$dir/4.iCORN2/ICORN2_$i" && ls -l &> list_files_prev_cleaning.txt && rm -f ./*.bam ./*.bai ./*.fa ./*.fai ./*.dict )
				fi
			done
		else
			echo -e "Illumina reads not provided or -C no: skipping Step 4 iCORN2 polishing.\n"
			ln -sf "$dir/3.ABACAS2/03b.assembly.fa" 04.assembly.fa
		fi
	else
		echo -e "\n\nSTEP 4: Pilon polishing starting... ($(date))\n"
		mkdir -p "$dir/4.pilon"; cd "$dir/4.pilon" || exit 1; rm -rf ./*
		if [ "$perform_correction" == "yes" ] && [ -f "${illuminaReads}_1.fastq.gz" ]; then
			read -r -a bt2_pilon_extra <<< "$bowtie2_extra_args"
			if [ "${step4_reorder:-no}" == "yes" ]; then
				_has_p_ro=0
				for _arg in "${bt2_pilon_extra[@]}"; do [ "$_arg" == "--reorder" ] && _has_p_ro=1; done
				[ "$_has_p_ro" -eq 0 ] && bt2_pilon_extra+=(--reorder)
			fi
			for i in $(seq 1 1 "$number_iterations_icorn"); do
				mkdir -p "$dir/4.pilon/iter_$i"
				if [ "$i" -eq 1 ]; then
					in_pil_fa="$dir/3.ABACAS2/03b.assembly.fa"
				else
					prev_i=$((i - 1))
					in_pil_fa="$dir/4.pilon/iter_${prev_i}/genome_pilon${prev_i}.fasta"
				fi
				\time -f "mem=%K RSS=%M elapsed=%E cpu.sys=%S .user=%U" bowtie2-build --threads "$cores" "$in_pil_fa" "genome_iter$i" &>> bowtie_log_out.txt
				\time -f "mem=%K RSS=%M elapsed=%E cpu.sys=%S .user=%U" bowtie2 -t -x "genome_iter$i" -p "$cores" -X "$bowtie2_maxins" "${bt2_pilon_extra[@]}" \
					-1 "${illuminaReads}_1.fastq.gz" -2 "${illuminaReads}_2.fastq.gz" 2>> bowtie_log_out.txt \
					| samtools sort -l "$compression_level" -m 2G -@ "$cores" --write-index -o "ill_reads$i.bam##idx##ill_reads$i.bam.bai" &>> bowtie_log_out.txt
				rm -f "genome_iter$i".*.bt2* 2>/dev/null || true
				# Fix v1.5.3 Bug #7: pass --threads $cores and --fix $pilon_fix!
				\time -f "mem=%K RSS=%M elapsed=%E cpu.sys=%S .user=%U" pilon \
					--genome "$in_pil_fa" --frags "ill_reads$i.bam" --threads "$cores" --fix "$pilon_fix" \
					--output "genome_pilon$i" --outdir "$dir/4.pilon/iter_$i" --changes --vcf --tracks &>> pilon_log_out.txt
			done
			echo -e "Pilon changes per iteration:"
			wc -l "$dir"/4.pilon/iter_*/*.changes 2>/dev/null | tee 04.pilon.final_corrections.results.txt
			cp -f "$dir/4.pilon/iter_${number_iterations_icorn}/genome_pilon${number_iterations_icorn}.fasta" 04.assembly.fa
		else
			echo -e "Illumina reads not provided or -C no: skipping Step 4 Pilon polishing.\n"
			ln -sf "$dir/3.ABACAS2/03b.assembly.fa" 04.assembly.fa
		fi
	fi
	echo -e "\nAfter Step 4:"; assembly-stats 04.assembly.fa | head -n 2
	time2=$(date +%s)
	record_step_time "Step 4" "Short-Read Polishing ($polisher_engine)" "$time1" "$time2" "completed"
	echo -e "\nSTEP 4: DONE ($((time2 - time1)) secs)"
	debug="all"
	_check_end_step "step4"
fi

#### STEP 5: Organelle Circularization via Meryl + Winnowmap + Circlator
if [[ "$debug" == "all" || "$debug" == "step5" ]]; then
	test_installation_dependencies.sh step5
	step4_fa=$(find "$dir" -maxdepth 2 -name "04.assembly.fa" | head -1)
	if [ -z "$step4_fa" ]; then
		mkdir -p "$dir/4.iCORN2_pilon"
		ln -sf "$assembly" "$dir/4.iCORN2_pilon/04.assembly.fa"
		step4_fa="$dir/4.iCORN2_pilon/04.assembly.fa"
	fi
	time1=$(date +%s)
	mkdir -p "$dir/5.Circlator"; cd "$dir/5.Circlator" || exit 1
	if [ -n "$correctedReads" ]; then
		rm -rf ./*
		echo -e "\n\nSTEP 5: Circlator circularization starting... ($(date))\n"
		if grep -q -E "$seqs_circl" "$step4_fa"; then
			wm_preset="map-pb"
			[ "$seq_technology" == "ont" ] && wm_preset="map-ont"
			rm -f ForCirc.reads.fasta ForCirc.Ref.fasta List.circular_sequences.fofn .circ_seen_ids.tmp Mapped.corrected.04.bam

			\time -f "mem=%K RSS=%M elapsed=%E cpu.sys=%S .user=%U" meryl count k="$winnowmap_kmer" threads="$cores" output merylDB "$step4_fa" &> meryl_count_log_out.txt
			meryl print greater-than distinct="$winnowmap_distinct" merylDB > "repetitive_k${winnowmap_kmer}.txt" 2> meryl_print_log_out.txt

			if [ "${step5_bait_organelles:-yes}" == "yes" ]; then
				grep "^>" "$step4_fa" | sed 's/^>//; s/[[:space:]].*//' | grep -E "$seqs_circl" > .organelle_target_ids.txt
				samtools faidx "$step4_fa" $(cat .organelle_target_ids.txt) > ForCirc.BaitRef.fasta 2>> mapping_corrected_reads_log_out.txt
				\time -f "mem=%K RSS=%M elapsed=%E cpu.sys=%S .user=%U" winnowmap -W "repetitive_k${winnowmap_kmer}.txt" -x "$wm_preset" -t "$cores" --secondary=no ForCirc.BaitRef.fasta "$correctedReads" 2>> mapping_corrected_reads_log_out.txt \
					| cut -f1 | sort -u > .baited_read_ids.txt
				if [ -s .baited_read_ids.txt ]; then
					echo -e "Step 5 organelle baiting (-S5b yes): baited $(wc -l < .baited_read_ids.txt) candidate long read(s); mapping competitively against full assembly..."
					if [[ "$correctedReads" == *.gz ]]; then
						pigz -p "$cores" -dc "$correctedReads" 2>> mapping_corrected_reads_log_out.txt | seqtk subseq - .baited_read_ids.txt > .baited_long_reads.fq 2>> mapping_corrected_reads_log_out.txt
					else
						seqtk subseq "$correctedReads" .baited_read_ids.txt > .baited_long_reads.fq 2>> mapping_corrected_reads_log_out.txt
					fi
					winnowmap -W "repetitive_k${winnowmap_kmer}.txt" -ax "$wm_preset" -t "$cores" "$step4_fa" .baited_long_reads.fq 2>> mapping_corrected_reads_log_out.txt \
						| samtools view -@ "$cores" -O "bam,level=$compression_level" -F 260 -F 2048 -o Mapped.corrected.04.bam - 2>> mapping_corrected_reads_log_out.txt
				else
					echo -e "WARNING: Step 5 organelle baiting found 0 candidate long reads mapping to '$seqs_circl'."
				fi
				rm -f .baited_long_reads.fq .baited_read_ids.txt .organelle_target_ids.txt ForCirc.BaitRef.fasta ForCirc.BaitRef.fasta.fai 2>/dev/null || true
			else
				winnowmap -W "repetitive_k${winnowmap_kmer}.txt" -ax "$wm_preset" -t "$cores" "$step4_fa" "$correctedReads" 2>> mapping_corrected_reads_log_out.txt \
					| samtools view -@ "$cores" -O "bam,level=$compression_level" -F 260 -F 2048 -o Mapped.corrected.04.bam - 2>> mapping_corrected_reads_log_out.txt
			fi

			# Single-pass multithreaded BAM scan extracting all organelle reads & matched contig IDs simultaneously
			if [ -s Mapped.corrected.04.bam ]; then
				samtools view -@ "$cores" Mapped.corrected.04.bam 2>> mapping_corrected_reads_log_out.txt \
					| awk -v pat="$seqs_circl" -v idfile=".circ_seen_ids.tmp" '
						$3 ~ pat {
							print ">"$1"\n"$10
							if (!seen[$3]++) print $3 > idfile
						}
					' > ForCirc.reads.fasta
			fi
			if [ -s .circ_seen_ids.tmp ]; then
				sort -u .circ_seen_ids.tmp > List.circular_sequences.fofn
				samtools faidx "$step4_fa" $(cat List.circular_sequences.fofn) > ForCirc.Ref.fasta 2>> mapping_corrected_reads_log_out.txt
			fi
			rm -f .circ_seen_ids.tmp
			[ -f ForCirc.reads.fasta ] && awk 'BEGIN {RS = ">"; FS = "\n"; ORS = ""} {if ($2) print ">"$0}' ForCirc.reads.fasta > ForCirc.reads_2.fasta
			[ -f ForCirc.Ref.fasta ] && awk 'BEGIN {RS = ">"; FS = "\n"; ORS = ""} {if ($2) print ">"$0}' ForCirc.Ref.fasta > ForCirc.Ref_2.fasta

			if [ -s ForCirc.Ref_2.fasta ] && [ -s ForCirc.reads_2.fasta ]; then
				if [ "${step5_max_depth:-250}" -gt 0 ]; then
					python3 - ForCirc.Ref_2.fasta ForCirc.reads_2.fasta "$step5_max_depth" <<'PY_S5_CAP'
import sys
ref_fa, reads_fa, max_cov = sys.argv[1], sys.argv[2], int(sys.argv[3])
ref_bp = sum(len(ln.strip()) for ln in open(ref_fa) if not ln.startswith(">"))
if ref_bp > 0 and max_cov > 0:
    target_bp = max_cov * ref_bp
    recs, hdr, seq = [], None, []
    with open(reads_fa) as fh:
        for ln in fh:
            ln = ln.strip()
            if not ln:
                continue
            if ln.startswith(">"):
                if hdr is not None and seq:
                    s = "".join(seq)
                    recs.append((len(s), hdr, s))
                hdr, seq = ln, []
            else:
                seq.append(ln)
        if hdr is not None and seq:
            s = "".join(seq)
            recs.append((len(s), hdr, s))
    tot_bp = sum(r[0] for r in recs)
    if tot_bp > target_bp * 11 // 10:
        recs.sort(key=lambda r: (-r[0], r[1]))
        acc = 0
        kept = []
        for l, h, s in recs:
            kept.append((h, s))
            acc += l
            if acc >= target_bp:
                break
        with open(reads_fa, "w") as out:
            for h, s in kept:
                out.write(f"{h}\n{s}\n")
        print(f"Step 5 organelle depth cap (-S5d {max_cov}x): retained {len(kept)}/{len(recs)} longest organelle reads ({acc}/{tot_bp} bp, ~{acc // ref_bp}x of {ref_bp} bp).")
PY_S5_CAP
				fi
				circ_dt_args=()
				if [ "$circlator_data_type" != "auto" ]; then
					circ_dt_args=(--data_type "$circlator_data_type")
				elif [ "$seq_technology" == "ont" ]; then
					circ_dt_args=(--data_type "nanopore-corrected")
				fi
				CIRC_PY=$(head -n 1 "$(command -v circlator)" | sed 's/^#!//; s/[[:space:]].*//')
				[ ! -x "$CIRC_PY" ] && CIRC_PY="python3"
				\time -f "mem=%K RSS=%M elapsed=%E cpu.sys=%S .user=%U" "$CIRC_PY" -c '
import re, sys, circlator.external_progs as ep, circlator.tasks.all
ep.prog_to_version_cmd["canu"] = ("-version", re.compile(r"^[Cc]anu\s+\D*([\d][\d\.]*)"))
sys.argv = ["circlator all"] + sys.argv[1:]
circlator.tasks.all.run()
' --threads "$cores" "${circ_dt_args[@]}" --merge_min_id "$circlator_min_id" --merge_min_length "$circlator_min_len" \
					ForCirc.Ref_2.fasta ForCirc.reads_2.fasta Out.Circ &> circlator_log_out.txt
				rm -rf "$dir/5.Circlator/merylDB"

				ILRA.deleteContigs.pl List.circular_sequences.fofn "$step4_fa" 05.assembly.fa
				if [ ! -s "$dir/5.Circlator/Out.Circ/06.fixstart.fasta" ]; then
					echo -e "WARNING: Circlator did not produce 06.fixstart.fasta (check circlator_log_out.txt). Keeping un-circularized contigs."
					ln -sf "$step4_fa" 05.assembly.fa
				else
					cat Out.Circ/06.fixstart.fasta >> 05.assembly.fa
				fi
			else
				rm -rf "$dir/5.Circlator/merylDB"
				echo -e "WARNING: No reads mapped competitively to '$seqs_circl' contigs. Keeping un-circularized contigs."
				ln -sf "$step4_fa" 05.assembly.fa
			fi
		else
			echo -e "No contig names matched circularization regex '$seqs_circl': skipping Circlator."
			ln -sf "$step4_fa" 05.assembly.fa
		fi
	else
		rm -rf ./*
		echo -e "\nCorrected long reads (-c) not provided: skipping Circlator reassembly."
		ln -sf "$step4_fa" 05.assembly.fa
	fi
	# Direct terminal self-overlap trimming, concatemer monomer collapse, and optional canonical origin rotation
	if { [ "${step5_trim_overlaps:-yes}" != "no" ] || [ "${step5_rotate_origin:-no}" != "no" ]; } && [ -f "$CURRENT_DIR_SCRIPTS/circularize_direct.py" ]; then
		_circ_done_fofn=""
		if [ -s "$dir/5.Circlator/Out.Circ/06.fixstart.fasta" ] && [ -s "$dir/5.Circlator/List.circular_sequences.fofn" ]; then
			_circ_done_fofn="$dir/5.Circlator/List.circular_sequences.fofn"
		fi
		python3 "$CURRENT_DIR_SCRIPTS/circularize_direct.py" \
			--input-fasta "$dir/5.Circlator/05.assembly.fa" \
			--output-fasta "$dir/5.Circlator/.05.direct_circ.fa" \
			--audit-tsv "$dir/5.Circlator/direct_circularization_audit.tsv" \
			--circular-fofn "$dir/5.Circlator/List.circular_sequences.fofn" \
			--target-regex "$seqs_circl" \
			--trim-mode "$step5_trim_overlaps" \
			--rotate-mode "$step5_rotate_origin" \
			--reference "${reference:-}" \
			--already-circularized-fofn "$_circ_done_fofn" \
			--threads "$cores" &>> "$dir/5.Circlator/direct_circularization_log_out.txt"
		if [ -s "$dir/5.Circlator/.05.direct_circ.fa" ]; then
			# Replace 05.assembly.fa only if direct circularizer/rotator actually modified at least one sequence
			if awk -F'\t' 'NR>1 {gsub(/\r$/, "", $7); if ($7 != "unchanged") found=1} END{exit !found}' "$dir/5.Circlator/direct_circularization_audit.tsv" 2>/dev/null; then
				rm -f "$dir/5.Circlator/05.assembly.fa"
				mv "$dir/5.Circlator/.05.direct_circ.fa" "$dir/5.Circlator/05.assembly.fa"
				echo -e "Step 5 direct overlap trimming / origin rotation applied (see 5.Circlator/direct_circularization_audit.tsv)."
			else
				rm -f "$dir/5.Circlator/.05.direct_circ.fa"
			fi
		fi
	fi
	echo -e "\nAfter Step 5:"; assembly-stats 05.assembly.fa | head -n 2
	time2=$(date +%s)
	record_step_time "Step 5" "Organelle Circularization" "$time1" "$time2" "completed"
	echo -e "\nSTEP 5: DONE ($((time2 - time1)) secs)"
	debug="all"
	_check_end_step "step5"
fi

#### STEP 6: Decontamination (Kraken2 / NCBI FCS BLAST) & Final Sequence Formatting
if [[ "$debug" == "all" || "$debug" == "step6" ]]; then
	test_installation_dependencies.sh step6
	if [[ ! -d "$dir/5.Circlator" ]]; then
		mkdir -p "$dir/5.Circlator"; ln -sf "$assembly" "$dir/5.Circlator/05.assembly.fa"
	fi
	time_s6=$(date +%s)
	if [[ "$mode" == "taxon" || "$mode" == "both" ]]; then
		echo -e "\n\nSTEP 6: Kraken2 taxonomic decontamination starting... ($(date))\n"
		mkdir -p "$dir/6.Decontamination"; cd "$dir/6.Decontamination" || exit 1; rm -rf ./*
		_kdb_src="$databases/$kraken2_databases"
		[[ "$kraken2_databases" == /* ]] && _kdb_src="$kraken2_databases"

		if command -v k2 >/dev/null 2>&1; then
			echo -e "Running Kraken2 >=2.17.1 via 'k2 classify' (use_daemon=$kraken2_use_daemon, keep_daemon=$kraken2_keep_daemon)..."
			k2_daemon_flags=()
			[ "$kraken2_use_daemon" == "yes" ] && k2_daemon_flags=(--use-daemon)
			k2_conf_flags=()
			[[ "$kraken2_confidence" != "0" && "$kraken2_confidence" != "0.0" ]] && k2_conf_flags=(--confidence "$kraken2_confidence")
			if [ "$kraken2_keep_daemon" == "yes" ]; then
				_k2_env_tmp="${TMPDIR:-/tmp}"
			else
				_ilra_k2_tmp=$(mktemp -d "${TMPDIR:-/tmp}/ilra_k2.XXXXXXXX")
				_k2_env_tmp="$_ilra_k2_tmp"
			fi
			TMPDIR="$_k2_env_tmp" \time -f "mem=%K RSS=%M elapsed=%E cpu.sys=%S .user=%U" k2 classify \
				"${k2_daemon_flags[@]}" --db "$_kdb_src" --threads "$cores" "${k2_conf_flags[@]}" \
				--classified-out classification.txt --unclassified-out classification_unknwn.txt \
				--report report.txt --output kraken2_output.txt --use-names "$dir/5.Circlator/05.assembly.fa" \
				1> kraken2_log_out.txt 2> kraken2_log_warnings_errors.txt || true
			if [ "$kraken2_keep_daemon" != "yes" ] && [ -n "$_ilra_k2_tmp" ]; then
				TMPDIR="$_ilra_k2_tmp" k2 clean --stop-daemon &>/dev/null || true
				rm -rf "$_ilra_k2_tmp" 2>/dev/null || true
				_ilra_k2_tmp=""
			fi
		else
			\time -f "mem=%K RSS=%M elapsed=%E cpu.sys=%S .user=%U" kraken2 \
				--db "$_kdb_src" --threads "$cores" --confidence "$kraken2_confidence" \
				--classified-out classification.txt --unclassified-out classification_unknwn.txt \
				--report report.txt --output kraken2_output.txt --use-names "$dir/5.Circlator/05.assembly.fa" \
				1> kraken2_log_out.txt 2> kraken2_log_warnings_errors.txt
		fi

		if [ -s report.txt ]; then
			cp report.txt report_final.txt
			\time -f "mem=%K RSS=%M elapsed=%E cpu.sys=%S .user=%U" rcf -n "$databases/taxdump" -k kraken2_output.txt -o recentrifuge_contamination_report.html -e CSV &> rcf_log_out.txt || true
			if [[ "$taxonid" =~ ^[0-9]+$ ]]; then
				taxon_name=$(taxonkit list --ids "$taxonid" -n -r --data-dir "$databases/taxdump" | grep "$taxonid" || true)
			else
				taxonid=$(echo "$taxonid" | taxonkit name2taxid --data-dir "$databases/taxdump" | head -1 | cut -f2)
				taxon_name=$(taxonkit list --ids "$taxonid" -n -r --data-dir "$databases/taxdump" | grep "$taxonid" || true)
			fi
			echo -e "Retaining contigs classified under Taxon ID $taxonid ($taxon_name); keep_unclassified=$kraken2_keep_unclassified"
			\time -f "mem=%K RSS=%M elapsed=%E cpu.sys=%S .user=%U" extract_kraken_reads.py \
				-k kraken2_output.txt -U "$dir/5.Circlator/05.assembly.fa" -o 06.assembly.fa \
				-t "$taxonid" -r report.txt --include-children &> extract_kraken2_log_out.txt
			if [ "$kraken2_keep_unclassified" == "yes" ] && [ -s classification_unknwn.txt ]; then
				cat classification_unknwn.txt >> 06.assembly.fa
			fi
			if [ "${kraken2_protect_evidence:-warn}" != "no" ] && [ -f "$CURRENT_DIR_SCRIPTS/protect_nuclear_contigs.py" ] && [ -s 06.assembly.fa ]; then
				python3 "$CURRENT_DIR_SCRIPTS/protect_nuclear_contigs.py" \
					--pre-fasta "$dir/5.Circlator/05.assembly.fa" \
					--post-fasta "$PWD/06.assembly.fa" \
					--kraken-out "$PWD/kraken2_output.txt" \
					--mode "$kraken2_protect_evidence" \
					--reference "${reference:-}" \
					--telo1 "$telomere_seq_1" \
					--telo2 "$telomere_seq_2" \
					--telo-window "$telomere_window" \
					--audit-tsv "$PWD/kraken2_evidence_guard.tsv" \
					--threads "$cores" || true
			fi
			echo -e "\n### Excluded contigs by Kraken2 taxonomic decontamination:" >> ../Excluded.contigs.fofn
			comm -23 <(grep ">" "$dir/5.Circlator/05.assembly.fa" | sort) <(grep ">" 06.assembly.fa | sort) >> ../Excluded.contigs.fofn
			[ -f classification.txt ] && pigz -"$compression_level" -p "$cores" classification.txt
		fi
		if [ ! -s 06.assembly.fa ]; then
			echo -e "WARNING: Kraken2 output empty or failed; bypassing taxonomic removal."
			ln -sf "$dir/5.Circlator/05.assembly.fa" 06.assembly.fa
		fi
		_format_final_assembly 06.assembly.fa "$dir/$name.ILRA.fasta"
	fi

	if [[ "$mode" == "blast" || "$mode" == "both" ]]; then
		mkdir -p "$dir/6.Decontamination/blast_filtering_for_Genbank_upload"
		cd "$dir/6.Decontamination/blast_filtering_for_Genbank_upload" || exit 1; rm -rf ./*
		echo -e "\n\nSTEP 6: NCBI FCS BLAST/VecScreen screening starting... ($(date))\n"
		[ "$mode" == "blast" ] && _format_final_assembly "$dir/5.Circlator/05.assembly.fa" "$dir/$name.ILRA.fasta"

		for _vdb in "$databases/adaptors_for_screening_euks.fa" "$databases/adaptors_for_screening_proks.fa"; do
			if [ -f "$_vdb" ] && [ ! -f "${_vdb}.nhr" ] && [ -w "$(dirname "$_vdb")" ]; then
				makeblastdb -dbtype nucl -blastdb_version 4 -in "$_vdb" >/dev/null 2>&1 || true
			fi
		done

		# Run all 6 independent whole-assembly FCS screens concurrently (13x faster than 6 x N_contigs GNU parallel process spawns, 100% byte-identical BED & mito hits)
		fcs_thr=$(( cores / 4 ))
		[ "$fcs_thr" -lt 1 ] && fcs_thr=1
		(
			\time -f "mem=%K RSS=%M elapsed=%E cpu.sys=%S .user=%U" blastn \
				-query "$dir/$name.ILRA.fasta" -db "$databases/contam_in_euks.fa" \
				-task megablast -word_size 28 -best_hit_overhang 0.1 -best_hit_score_edge 0.1 -dust yes -evalue 0.0001 -perc_identity 90.0 \
				-outfmt "7 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore" \
				-num_threads "$fcs_thr" -out contam_in_euks_genbank.raw 2> blast_contam_euks_log_out.txt
			grep -v "^#" contam_in_euks_genbank.raw | awk '($3>=98.0 && $4>=50)||($3>=94.0 && $4>=100)||($3>=90.0 && $4>=200)' > contam_in_euks_genbank.out
			rm -f contam_in_euks_genbank.raw
		) &
		_fcs_p1=$!

		(
			\time -f "mem=%K RSS=%M elapsed=%E cpu.sys=%S .user=%U" blastn \
				-query "$dir/$name.ILRA.fasta" -db "$databases/contam_in_prok.fa" \
				-task megablast -word_size 28 -best_hit_overhang 0.1 -best_hit_score_edge 0.1 -dust yes -evalue 0.0001 -perc_identity 90.0 \
				-outfmt "7 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore" \
				-num_threads "$fcs_thr" -out contam_in_proks_genbank.raw 2> blast_contam_proks_log_out.txt
			grep -v "^#" contam_in_proks_genbank.raw | awk '($3>=98.0 && $4>=50)||($3>=94.0 && $4>=100)||($3>=90.0 && $4>=200)' > contam_in_proks_genbank.out
			rm -f contam_in_proks_genbank.raw
		) &
		_fcs_p2=$!

		(
			\time -f "mem=%K RSS=%M elapsed=%E cpu.sys=%S .user=%U" vecscreen \
				-d "$databases/adaptors_for_screening_euks.fa" -f3 -i "$dir/$name.ILRA.fasta" -o vecscreen_in_euks_genbank &> vecscreen_contam_euks_log_out.txt
			VSlistTo1HitPerLine.sh suspect=0 weak=0 vecscreen_in_euks_genbank > vecscreen_in_euks_genbank.out
		) &
		_fcs_p3=$!

		(
			\time -f "mem=%K RSS=%M elapsed=%E cpu.sys=%S .user=%U" vecscreen \
				-d "$databases/adaptors_for_screening_proks.fa" -f3 -i "$dir/$name.ILRA.fasta" -o vecscreen_in_proks_genbank &> vecscreen_contam_proks_log_out.txt
			VSlistTo1HitPerLine.sh suspect=0 weak=0 vecscreen_in_proks_genbank > vecscreen_in_proks_genbank.out
		) &
		_fcs_p4=$!

		(
			\time -f "mem=%K RSS=%M elapsed=%E cpu.sys=%S .user=%U" blastn \
				-query "$dir/$name.ILRA.fasta" -db "$databases/mito" -out mito_sequences.raw \
				-task megablast -word_size 28 -best_hit_overhang 0.1 -best_hit_score_edge 0.1 -dust yes -evalue 0.0001 -perc_identity 98.6 -soft_masking true \
				-outfmt 7 -num_threads "$fcs_thr" 2> blast_mito_log_out.txt
			grep -v "^#" mito_sequences.raw > mito_sequences || : > mito_sequences
			rm -f mito_sequences.raw
		) &
		_fcs_p5=$!

		(
			\time -f "mem=%K RSS=%M elapsed=%E cpu.sys=%S .user=%U" blastn \
				-query "$dir/$name.ILRA.fasta" -db "$databases/rrna" -out rrna_genbank.raw \
				-task megablast -template_length 18 -template_type coding -window_size 120 -word_size 12 -xdrop_gap 20 -no_greedy \
				-best_hit_overhang 0.1 -best_hit_score_edge 0.1 -dust yes -evalue 1E-9 -gapextend 2 -gapopen 4 -penalty -4 -perc_identity 95 -reward 3 -soft_masking true \
				-outfmt 7 -num_threads "$fcs_thr" 2> blast_rrna_log_out.txt
			grep -v "^#" rrna_genbank.raw | awk '$4>=100' > rrna_genbank.out
			rm -f rrna_genbank.raw
		) &
		_fcs_p6=$!

		wait "$_fcs_p1" "$_fcs_p2" "$_fcs_p3" "$_fcs_p4" "$_fcs_p5" "$_fcs_p6"

		seq_mit=""
		if [ -s mito_sequences ]; then
			echo "#Hits:" > mito_sequences.out
			cat mito_sequences >> mito_sequences.out
			echo -e "\n#Filtering hits - largest alignments:" >> mito_sequences.out
			for m_id in $(cut -f1 mito_sequences | sort -u); do
				aln_len=$(grep -e "^${m_id}[[:space:]]" mito_sequences | sort -n -k4 -r | head -n 1 | cut -f 4)
				grep -e "^${m_id}[[:space:]]" mito_sequences | awk -v l="$aln_len" '$4 == l' >> mito_sequences.out
			done
			seq_mit=$(awk '/#Filtering hits/,0' mito_sequences.out | awk '!/^#/' | sort -n -k4 -r | head -n 1 | cut -f 1)
		fi

		# Fix v1.5.3 Bug #4: parse BOTH 4-col VecScreen hits AND 12-col BLAST outfmt-7 hits into 0-based BED!
		awk '
			!/^#/ {
				if ($1 ~ /^VecScreen_(Strong|Moderate|Weak|Suspect)/ && NF >= 4) {
					s = ($3 < $4 ? $3 : $4) - 1; if (s < 0) s = 0;
					e = ($3 > $4 ? $3 : $4);
					if (e > s) print $2 "\t" s "\t" e;
				} else if ($1 !~ /^VecScreen_/ && NF >= 8) {
					s = ($7 < $8 ? $7 : $8) - 1; if (s < 0) s = 0;
					e = ($7 > $8 ? $7 : $8);
					if (e > s) print $1 "\t" s "\t" e;
				}
			}
		' ./*genbank.out | bedtools sort -i - | bedtools merge -i - > sequences_from_blast_to_mask.bed

		bedtools maskfasta -fi "$dir/$name.ILRA.fasta" -bed sequences_from_blast_to_mask.bed -fo "$name.ILRA_masked.fasta" -fullHeader 2>> bedtools_maskfasta_log_out.txt
		awk '{if(NR==1) {print $0} else {if($0 ~ /^>/) {print "\n"$0} else {printf $0}}}' "$name.ILRA_masked.fasta" > "$name.ILRA.fasta"
		rm -f "$name.ILRA_masked.fasta" "$dir/$name.ILRA.fasta"

		if [ -n "$seq_mit" ] && [ "$(cut -f1 mito_sequences | sort -u | grep -v -F "$seq_mit" | wc -l)" -gt 0 ]; then
			echo -e "\n### Excluded contigs based on blast against mitochondrion sequences:" >> "$dir/Excluded.contigs.fofn"
			cut -f1 mito_sequences | sort -u | grep -v -F "$seq_mit" | tee mito_sequences_to_remove >> "$dir/Excluded.contigs.fofn"
			sed -i "s/${seq_mit}/${seq_mit} [location=mitochondrion]/" "$name.ILRA.fasta"
			samtools faidx "$name.ILRA.fasta"
			contigs_to_retain=$(awk '{print $1}' "$name.ILRA.fasta.fai" | grep -v -F -f mito_sequences_to_remove)
			samtools faidx "$name.ILRA.fasta" -o "$dir/$name.ILRA.fasta" $contigs_to_retain
			rm -f "$name.ILRA.fasta"*
		else
			mv "$name.ILRA.fasta" "$dir/$name.ILRA.fasta"
		fi
	fi

	if [ "$mode" == "light" ]; then
		echo -e "\nSTEP 6 decontamination skipped (mode=light): formatting final sequences -> $dir/$name.ILRA.fasta"
		_format_final_assembly "$dir/5.Circlator/05.assembly.fa" "$dir/$name.ILRA.fasta"
	fi
	time_s6_end=$(date +%s)
	record_step_time "Step 6" "Decontamination & Formatting ($mode)" "$time_s6" "$time_s6_end" "completed"
	debug=""
	_check_end_step "step6"
fi

#### Link input data references (always link original user inputs, even when -Mdc/-Mdl subsampling is active)
mkdir -p "$dir/data"
ln -sf "$orig_assembly_input" "$dir/data/"
if [ -n "$orig_illumina_input" ] && [ -f "${orig_illumina_input}_1.fastq.gz" ]; then
	ln -sf "${orig_illumina_input}_1.fastq.gz" "$dir/data/"
	ln -sf "${orig_illumina_input}_2.fastq.gz" "$dir/data/"
elif [ -n "$illuminaReads" ] && [ -f "${illuminaReads}_1.fastq.gz" ]; then
	ln -sf "${illuminaReads}_1.fastq.gz" "$dir/data/"
	ln -sf "${illuminaReads}_2.fastq.gz" "$dir/data/"
fi
if [ -n "$orig_corrected_input" ] && [ -f "$orig_corrected_input" ]; then
	ln -sf "$orig_corrected_input" "$dir/data/"
fi

#### STEP 7: Assembly Evaluation, Telomeres, Synteny, MultiQC, AI Insights & Sphinx Report
if [[ "$debug" == "all" || "$debug" == "step7" || "$quality_step" == "yes" ]]; then
	test_installation_dependencies.sh step7
	[ ! -f "$dir/$name.ILRA.fasta" ] && ln -sf "$assembly" "$dir/$name.ILRA.fasta"
	time1=$(date +%s)
	echo -e "\n\nSTEP 7: Assembly evaluation, QC & final reporting starting... ($(date))"
	mkdir -p "$dir/7.Stats"; cd "$dir/7.Stats" || exit 1

	# Fix v1.5.3 Bug #1: preserve iCORN2 summary when cleaning 7.Stats!
	rm -rf ./*
	if [ -f "$dir/4.iCORN2/04.iCORN2.final_corrections.results.txt" ]; then
		cp "$dir/4.iCORN2/04.iCORN2.final_corrections.results.txt" "$dir/7.Stats/07.iCORN2.final_corrections.results.txt"
	elif [ -f "$dir/4.pilon/04.pilon.final_corrections.results.txt" ]; then
		cp "$dir/4.pilon/04.pilon.final_corrections.results.txt" "$dir/7.Stats/07.pilon.final_corrections.results.txt"
	elif [ -f "$dir/4.polypolish/04.polypolish.final_corrections.results.txt" ]; then
		cp "$dir/4.polypolish/04.polypolish.final_corrections.results.txt" "$dir/7.Stats/07.polypolish.final_corrections.results.txt"
	fi

	assembly-stats "$assembly" > .orig_asm_stats.tmp
	echo "Original:"; head -n 3 .orig_asm_stats.tmp; cat .orig_asm_stats.tmp > 07.assembly_stats_original_correction_ILRA.txt
	assembly-stats "../$name.ILRA.fasta" > .corr_asm_stats.tmp
	echo "Corrected:"; head -n 3 .corr_asm_stats.tmp; cat .corr_asm_stats.tmp >> 07.assembly_stats_original_correction_ILRA.txt
	rm -f .orig_asm_stats.tmp .corr_asm_stats.tmp

	# Telomere repeat analysis with configurable terminal window (-Tw / telomere_window)
	export telomere_window
	perl -nle '$w=$ENV{telomere_window}||1000; if (/>/){ print } else { print "Left:\t".substr($_,0,$w) }' "../$name.ILRA.fasta" \
		| tr "\n" "\t" | sed 's/>/\n&/g; 1d' > 07.Telomeres_seq_window.txt
	perl -nle '$w=$ENV{telomere_window}||1000; if (/>/){ print } else { $s = length($_) > $w ? length($_)-$w : 0; print "Right:\t".substr($_,$s,$w) }' "../$name.ILRA.fasta" \
		| tr "\n" "\t" | sed 's/>/\n&/g' >> 07.Telomeres_seq_window.txt
	cp 07.Telomeres_seq_window.txt 07.Telomeres_seq_1kb.txt

	{
		echo -e "### Sequences with left telomere motif $telomere_seq_1 (within ${telomere_window} bp terminal window):"
		grep 'Left' 07.Telomeres_seq_window.txt | grep -i "$telomere_seq_1" | awk '{print $1}' | sort
		echo -e "\n### Sequences with right telomere motif $telomere_seq_2 (within ${telomere_window} bp terminal window):"
		grep 'Right' 07.Telomeres_seq_window.txt | grep -i "$telomere_seq_2" | awk '{print $1}' | sort
	} > 07.TelomeresContigs.txt

	n_telo_l=$(grep 'Left' 07.Telomeres_seq_window.txt | grep -i -c "$telomere_seq_1" || true)
	n_telo_r=$(grep 'Right' 07.Telomeres_seq_window.txt | grep -i -c "$telomere_seq_2" || true)
	contigs_both=$(comm -12 \
		<(grep 'Left' 07.Telomeres_seq_window.txt | grep -i "$telomere_seq_1" | awk '{print $1}' | sort -u) \
		<(grep 'Right' 07.Telomeres_seq_window.txt | grep -i "$telomere_seq_2" | awk '{print $1}' | sort -u))
	n_both=0
	[ -n "$contigs_both" ] && n_both=$(printf '%s\n' "$contigs_both" | grep -c . || true)
	{
		echo "# Terminal scan window (bp): $telomere_window"
		echo "# Amount of telomere repeats left: $n_telo_l"
		echo "# Amount of telomere repeats right: $n_telo_r"
		echo "# Amount of telomere repeats: $((n_telo_l + n_telo_r))"
		echo "# Amount of contigs with telomere repeats left: $n_telo_l"
		echo "# Amount of contigs with telomere repeats right: $n_telo_r"
		echo "# Amount of contigs/potential chromosomes with telomere repeats at both ends: $n_both"
		echo -e "\n# Contigs/potential chromosomes with telomere repeats at both ends: (Length, bp)"
		if [ -n "$contigs_both" ]; then
			awk '/^>/ {if (seqlen){print seqlen}; printf "%s\t", $1; seqlen=0; next} {seqlen += length($0)} END{if (seqlen) print seqlen}' "../$name.ILRA.fasta" \
				| grep -F -f <(printf '%s\n' "$contigs_both") | sort
		fi
	} > 07.TelomeresSummary.txt

	# Single-pass O(L) GC & size statistics (100% byte-identical to gtool.py -sg + per-contig gtool.py loop without N_contigs Python cold-starts)
	python3 - "../$name.ILRA.fasta" > 07.Contigs_GC_size.txt <<'PY_GC'
import os, sys
fa = sys.argv[1]
sname = os.path.basename(fa).split(".")[0]
contigs = []
hdr, sz, gc = None, 0, 0
with open(fa, "r", encoding="utf-8", errors="replace") as fh:
    for ln in fh:
        s = ln.strip()
        if not s:
            continue
        if s[0] == ">":
            if hdr is not None:
                contigs.append((hdr, sz, gc))
            hdr = s[1:]
            sz = gc = 0
        else:
            su = s.upper()
            sz += len(su)
            gc += su.count("G") + su.count("C")
    if hdr is not None:
        contigs.append((hdr, sz, gc))
tot_sz = sum(c[1] for c in contigs)
tot_gc = sum(c[2] for c in contigs)
print(f"SeqName: {sname}")
print(f"\tContig: {len(contigs)}")
print(f"\tSize: {tot_sz}")
print(f"\tGC%: {round(tot_gc / tot_sz * 100, 2) if tot_sz else 0.0}")
print("\nIndividual contigs:")
for h, c_sz, c_gc in contigs:
    print("SeqName: ")
    print(f"\tContig: {h}")
    print(f"\tSize: {c_sz}")
    print(f"\tGC%: {round(c_gc / c_sz * 100, 2) if c_sz else 0.0}")
PY_GC
	head -n 4 07.Contigs_GC_size.txt

	# Illumina depth & FastQC (reuses Step 0 seqkit stats & FastQC if already generated)
	if [ -n "$illuminaReads" ] && [ -f "${illuminaReads}_1.fastq.gz" ]; then
		ILRA_SEQKIT_ILL_TSV="$dir/0.Read_QC/illumina_seqkit_raw.tsv" fastq-info.sh "${illuminaReads}_1.fastq.gz" "${illuminaReads}_2.fastq.gz" "../$name.ILRA.fasta" > 07.fastq_info_depth_IlluminaReads_assembly.txt
		if ls "$dir/0.Read_QC"/*fastqc.zip >/dev/null 2>&1; then
			cp -f "$dir/0.Read_QC"/*fastqc.* "$PWD/" 2>/dev/null || true
		else
			fastqc --outdir "$PWD" -q -t "$cores" "${illuminaReads}_1.fastq.gz" "${illuminaReads}_2.fastq.gz" &> fastqc_step7_log_out.txt || true
		fi
	fi

	# Determine Eukaryota ('E') vs Prokaryota/Bacteria/Archaea ('P') cleanly (Fixes v1.5.3 Bug #3!)
	top_level="E"
	_tmp_taxdump=""
	if command -v taxonkit >/dev/null 2>&1; then
		_td_dir="$databases/taxdump"
		if [[ ! -f "$_td_dir/names.dmp" ]]; then
			if mkdir -p "$_td_dir" 2>/dev/null && [ -w "$_td_dir" ]; then
				:
			else
				_tmp_taxdump="$dir/7.Stats/.taxdump"
				mkdir -p "$_tmp_taxdump"
				_td_dir="$_tmp_taxdump"
			fi
			( cd "$_td_dir" && wget -q --timeout=30 https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdmp.zip && unzip -o -qq taxdmp.zip && rm -f taxdmp.zip ) || true
		fi
		if [[ -f "$_td_dir/names.dmp" ]]; then
			if [[ "$taxonid" =~ ^[0-9]+$ ]]; then
				taxon_name=$(taxonkit list --ids "$taxonid" -n -r --data-dir "$_td_dir" 2>> taxonkit_log_out.txt | grep "$taxonid" || true)
			else
				taxonid=$(echo "$taxonid" | taxonkit name2taxid --data-dir "$_td_dir" 2>> taxonkit_log_out.txt | head -1 | cut -f2)
				taxon_name=$(taxonkit list --ids "$taxonid" -n -r --data-dir "$_td_dir" 2>> taxonkit_log_out.txt | grep "$taxonid" || true)
			fi
			lin_str=$(echo "$taxonid" | taxonkit lineage --data-dir "$_td_dir" 2>/dev/null || true)
			if echo "$lin_str" | grep -q "Eukaryota"; then
				top_level="E"
			elif echo "$lin_str" | grep -q -E "Bacteria|Archaea|Prokaryota|Viruses"; then
				top_level="P"
			fi
		fi
		[ -n "$_tmp_taxdump" ] && rm -rf "$_tmp_taxdump" 2>/dev/null || true
	fi
	cd "$dir/7.Stats" || exit 1

	# Assembly metric JSONs (fast; run upfront before heavy QC branches)
	(
		mkdir -p "$dir/7.Stats/asm2stats_results"; cd "$dir/7.Stats/asm2stats_results" || exit 1
		asm2stats.pl "$dir/$name.ILRA.fasta" > output.json &
		_a1=$!
		asm2stats.minmaxgc.pl "$dir/$name.ILRA.fasta" > output.minmaxgc.json &
		_a2=$!
		wait "$_a1" "$_a2" || true
	)
	cd "$dir/7.Stats" || exit 1

	# Convert FASTA long reads to temporary FASTQ.gz once upfront if needed by QUAST (-r) or Tapestry (weave)
	lr_fq_for_qc=""
	tmp_quast_lr=""
	if [ -n "$correctedReads" ] && [ -f "$correctedReads" ]; then
		if [ -n "$reference" ] || command -v weave >/dev/null 2>&1; then
			case "$correctedReads" in
				*.fasta.gz|*.fa.gz)
					tmp_quast_lr="$dir/7.Stats/tmp_long_reads_qc.fq.gz"
					pigz -p "$cores" -dc "$correctedReads" | seqtk seq -F '#' - | pigz -c -p "$cores" --fast > "$tmp_quast_lr"
					lr_fq_for_qc="$tmp_quast_lr" ;;
				*.fasta|*.fa)
					tmp_quast_lr="$dir/7.Stats/tmp_long_reads_qc.fq.gz"
					seqtk seq -F '#' "$correctedReads" | pigz -c -p "$cores" --fast > "$tmp_quast_lr"
					lr_fq_for_qc="$tmp_quast_lr" ;;
				*)
					lr_fq_for_qc="$correctedReads" ;;
			esac
		fi
	fi

	# Branch A: QUAST (with bwa-mem3 + minimap2 BAM pre-alignment when -S7b yes) + Tapestry (multithreaded subsampling + indexed SQLite)
	_run_step7_quast_tapestry() {
		local b_thr="$1"
		(
			cd "$dir/7.Stats" || exit 1
			echo -e "\nRunning QUAST (top_level=$top_level, threads=$b_thr, reuse_bams=$step7_reuse_bams)..."
			local quast_cmd=(quast.py "$assembly" "$dir/$name.ILRA.fasta" --threads "$b_thr" --labels "${name}_preILRA,${name}")
			[ "$top_level" = "E" ] && quast_cmd+=(--eukaryote)
			[ -n "$quast_sv_flag" ] && quast_cmd+=("$quast_sv_flag")
			[ -n "$reference" ] && quast_cmd+=(-r "$reference")
			[ -n "$gff_file" ] && quast_cmd+=(-g "$gff_file")

			local used_prealigned_bams=0
			local q_work="$dir/7.Stats/quast_align_work"
			if [ "${step7_reuse_bams:-yes}" == "yes" ] && [ "$quast_sv" != "yes" ] && [ -n "$reference" ] && [ -x "$CURRENT_DIR_SCRIPTS/prepare_quast_bams.sh" ]; then
				if { [ -n "$illuminaReads" ] && [ -f "${illuminaReads}_1.fastq.gz" ]; } || [ -n "$lr_fq_for_qc" ]; then
					\time -f "mem=%K RSS=%M elapsed=%E cpu.sys=%S .user=%U" "$CURRENT_DIR_SCRIPTS/prepare_quast_bams.sh" \
						"$assembly" "$dir/$name.ILRA.fasta" "$reference" \
						"${illuminaReads:-}" "${lr_fq_for_qc:-}" "$seq_technology" \
						"$b_thr" "$compression_level" "$q_work" "$step2b_aligner" "$step7_max_depth" &> "$dir/7.Stats/prepare_quast_bams_log_out.txt" || true
					if [ -s "$q_work/pre_quast.bam" ] && [ -s "$q_work/post_quast.bam" ] && [ -s "$q_work/ref_quast.bam" ]; then
						quast_cmd+=(--bam "$q_work/pre_quast.bam,$q_work/post_quast.bam" --ref-bam "$q_work/ref_quast.bam")
						used_prealigned_bams=1
					fi
				fi
			fi
			if [ "$used_prealigned_bams" -eq 0 ]; then
				if [ -n "$reference" ] && [ -n "$illuminaReads" ] && [ -f "${illuminaReads}_1.fastq.gz" ]; then
					quast_cmd+=(--pe1 "${illuminaReads}_1.fastq.gz" --pe2 "${illuminaReads}_2.fastq.gz")
				fi
				if [ -n "$reference" ] && [ -n "$lr_fq_for_qc" ] && [ -f "$lr_fq_for_qc" ]; then
					local lr_flag="--pacbio"
					[ "$long_reads_quast_mode" == "ont2d" ] && lr_flag="--nanopore"
					quast_cmd+=("$lr_flag" "$lr_fq_for_qc")
				fi
			fi
			\time -f "mem=%K RSS=%M elapsed=%E cpu.sys=%S .user=%U" "${quast_cmd[@]}" &> "$dir/7.Stats/quast.py_log_out.txt" || true
			if [ "${step7_read_concordance:-yes}" == "yes" ] && [ -f "$CURRENT_DIR_SCRIPTS/assembly_read_qc.py" ]; then
				python3 "$CURRENT_DIR_SCRIPTS/assembly_read_qc.py" \
					--assembly "$dir/$name.ILRA.fasta" \
					--outdir "$dir" \
					--illumina-prefix "${illuminaReads:-}" \
					--long-reads "${lr_fq_for_qc:-${correctedReads:-}}" \
					--long-tech "$seq_technology" \
					--sr-bam "$q_work/post.sr.bam" \
					--lr-bam "$q_work/post.lr.bam" \
					--max-depth "$step7_max_depth" \
					--threads "$b_thr" &> "$dir/7.Stats/assembly_read_qc_log_out.txt" || true
			fi
			rm -rf "$q_work" 2>/dev/null || true
		)
	}

	_run_step7_tapestry() {
		local b_thr="$1"
		[ -n "$lr_fq_for_qc" ] && [ -f "$lr_fq_for_qc" ] && command -v weave >/dev/null 2>&1 || return 0
		(
			mkdir -p "$dir/7.Stats/tapestry_results/out"; cd "$dir/7.Stats/tapestry_results" || exit 1
			IFS=',' read -r -a tap_extra <<< "$tapestry_extra_motifs"
			local tap_motifs=() _m
			for _m in "${tap_extra[@]}" "$telomere_seq_1" "$telomere_seq_2"; do
				[ -n "$_m" ] && tap_motifs+=("$_m")
			done
			local tap_asm_bp
			tap_asm_bp=$(awk '!/^>/{b+=length($0)} END{print b+0}' "$dir/$name.ILRA.fasta")
			if [ "$tap_asm_bp" -gt 0 ] && [ ! -s out/reads.fastq.gz ]; then
				pigz -p "$b_thr" -dc "$lr_fq_for_qc" \
					| awk -v asm_bp="$tap_asm_bp" '
						NR%4==1 {h=$0; next}
						NR%4==2 {s=$0; l=length(s); next}
						NR%4==3 {p=$0; next}
						NR%4==0 {
							if (l >= 10000) {
								printf "%s\n%s\n%s\n%s\n", h, s, p, $0
								sb += l
								if (sb * 2 > 99 * asm_bp) exit
							}
						}
					' | pigz -c -p "$b_thr" --fast > out/reads.fastq.gz || rm -f out/reads.fastq.gz
			fi
			weave -a "$dir/$name.ILRA.fasta" -r "$lr_fq_for_qc" -t "${tap_motifs[@]}" -o out -c "$b_thr" &> weave_log_out.txt || true
			if [ -d out ]; then
				find out -maxdepth 1 -type f ! -name "*.tsv" ! -name "*.html" -delete 2>/dev/null || true
			fi
		)
	}

	# Branch B: BUSCO (pre- and post-ILRA + cogeqc plots) -> BlobTools snail plot
	_run_step7_busco_blobtools() {
		local b_thr="$1"
		(
			cd "$dir/7.Stats" || exit 1
			echo -e "\nRunning BUSCO (predictor=$busco_predictor, lineage=${quality_step_busco_db:-auto}, threads=$b_thr)..."
			local busco_help_txt busco_pred_flags=() pre_label busco_dl_flags auto_flag half_busco bp1 bp2 aug_overlay_dir=""
			busco_help_txt=$(busco --help 2>&1 || true)
			if [ "$top_level" = "E" ]; then
				case "$busco_predictor" in
					metaeuk)
						echo "$busco_help_txt" | grep -Eq '(^|[[:space:],])--metaeuk([[:space:],]|$)' && busco_pred_flags=(--metaeuk) ;;
					augustus)
						echo "$busco_help_txt" | grep -Eq '(^|[[:space:],])--augustus([[:space:],]|$)' && busco_pred_flags=(--augustus)
						local aug_src="${AUGUSTUS_CONFIG_PATH:-}" aug_bin _ai _sp
						if [ -z "$aug_src" ] || [ ! -d "$aug_src/species" ]; then
							aug_bin=$(command -v augustus 2>/dev/null || true)
							[ -n "$aug_bin" ] && [ -d "$(dirname "$aug_bin")/../config/species" ] && aug_src="$(cd "$(dirname "$aug_bin")/../config" && pwd)"
						fi
						if [ -n "$aug_src" ] && [ -d "$aug_src/species" ]; then
							if [ ! -w "$aug_src/species" ]; then
								aug_overlay_dir="$dir/7.Stats/.augustus_config"
								rm -rf "$aug_overlay_dir"
								mkdir -p "$aug_overlay_dir/species"
								for _ai in "$aug_src"/*; do
									[ "$(basename "$_ai")" = "species" ] && continue
									ln -s "$_ai" "$aug_overlay_dir/$(basename "$_ai")"
								done
								for _sp in "$aug_src/species"/*; do
									ln -s "$_sp" "$aug_overlay_dir/species/$(basename "$_sp")"
								done
								export AUGUSTUS_CONFIG_PATH="$aug_overlay_dir"
							else
								export AUGUSTUS_CONFIG_PATH="$aug_src"
							fi
						fi
						;;
					miniprot)
						echo "$busco_help_txt" | grep -Eq '(^|[[:space:],])--miniprot([[:space:],]|$)' && busco_pred_flags=(--miniprot) ;;
				esac
			fi
			pre_label="$(basename "$assembly" | sed -E 's/\.(fasta|fa|fna).*//')_preILRA"
			if [ -n "$quality_step_busco_db" ]; then
				local resolved_busco_lineage="$quality_step_busco_db"
				busco_dl_flags=(--download_path "$dir/7.Stats/busco_results/downloads")
				if [ ! -d "$resolved_busco_lineage" ] && [ "$b_thr" -ge 4 ]; then
					busco --download "$quality_step_busco_db" --download_path "$dir/7.Stats/busco_results/downloads" &> busco_download.log || true
					local cand_lin
					cand_lin=$(find "$dir/7.Stats/busco_results/downloads" -maxdepth 3 -type d -name "${quality_step_busco_db}*" 2>/dev/null | head -1)
					[ -n "$cand_lin" ] && [ -d "$cand_lin" ] && resolved_busco_lineage="$cand_lin"
				fi
				if [ -d "$resolved_busco_lineage" ] && [ "$b_thr" -ge 4 ]; then
					busco_dl_flags=(--offline)
					local thr_post thr_pre
					thr_post=$(( (b_thr + 1) / 2 ))
					thr_pre=$(( b_thr - thr_post ))
					[ "$thr_pre" -lt 2 ] && thr_pre=2
					\time -f "mem=%K RSS=%M elapsed=%E cpu.sys=%S .user=%U" busco -i "$dir/$name.ILRA.fasta" -o "$name" -m genome -f -c "$thr_post" \
						--lineage_dataset "$resolved_busco_lineage" "${busco_pred_flags[@]}" --tar --out_path "$dir/7.Stats/busco_results" "${busco_dl_flags[@]}" &> busco_post.log &
					bp1=$!
					\time -f "mem=%K RSS=%M elapsed=%E cpu.sys=%S .user=%U" busco -i "$assembly" -o "$pre_label" -m genome -f -c "$thr_pre" \
						--lineage_dataset "$resolved_busco_lineage" "${busco_pred_flags[@]}" --tar --out_path "$dir/7.Stats/busco_results" "${busco_dl_flags[@]}" &> busco_pre.log &
					bp2=$!
					wait "$bp1" "$bp2" || true
					cat busco_download.log busco_post.log busco_pre.log > busco_log_out.txt 2>/dev/null || cat busco_post.log busco_pre.log > busco_log_out.txt
					rm -f busco_download.log busco_post.log busco_pre.log
				else
					[ -d "$resolved_busco_lineage" ] && busco_dl_flags=(--offline)
					\time -f "mem=%K RSS=%M elapsed=%E cpu.sys=%S .user=%U" busco -i "$dir/$name.ILRA.fasta" -o "$name" -m genome -f -c "$b_thr" \
						--lineage_dataset "$resolved_busco_lineage" "${busco_pred_flags[@]}" --tar --out_path "$dir/7.Stats/busco_results" "${busco_dl_flags[@]}" &> busco_log_out.txt || true
					\time -f "mem=%K RSS=%M elapsed=%E cpu.sys=%S .user=%U" busco -i "$assembly" -o "$pre_label" -m genome -f -c "$b_thr" \
						--lineage_dataset "$resolved_busco_lineage" "${busco_pred_flags[@]}" --tar --out_path "$dir/7.Stats/busco_results" "${busco_dl_flags[@]}" &>> busco_log_out.txt || true
				fi
			else
				if [ "$top_level" = "E" ]; then
					auto_flag="--auto-lineage-euk"
				elif [ "$top_level" = "P" ]; then
					auto_flag="--auto-lineage-prok"
				else
					auto_flag="--auto-lineage"
				fi
				if [ "$b_thr" -ge 4 ]; then
					local thr_post thr_pre
					thr_post=$(( (b_thr + 1) / 2 ))
					thr_pre=$(( b_thr - thr_post ))
					[ "$thr_pre" -lt 2 ] && thr_pre=2
					\time -f "mem=%K RSS=%M elapsed=%E cpu.sys=%S .user=%U" busco -i "$dir/$name.ILRA.fasta" -o "$name" -m genome -f -c "$thr_post" \
						"$auto_flag" "${busco_pred_flags[@]}" --tar --out_path "$dir/7.Stats/busco_results" --download_path "$dir/7.Stats/busco_results/downloads_post" &> busco_post.log &
					bp1=$!
					\time -f "mem=%K RSS=%M elapsed=%E cpu.sys=%S .user=%U" busco -i "$assembly" -o "$pre_label" -m genome -f -c "$thr_pre" \
						"$auto_flag" "${busco_pred_flags[@]}" --tar --out_path "$dir/7.Stats/busco_results" --download_path "$dir/7.Stats/busco_results/downloads_pre" &> busco_pre.log &
					bp2=$!
					wait "$bp1" "$bp2" || true
					cat busco_post.log busco_pre.log > busco_log_out.txt && rm -f busco_post.log busco_pre.log
				else
					\time -f "mem=%K RSS=%M elapsed=%E cpu.sys=%S .user=%U" busco -i "$dir/$name.ILRA.fasta" -o "$name" -m genome -f -c "$b_thr" \
						"$auto_flag" "${busco_pred_flags[@]}" --tar --out_path "$dir/7.Stats/busco_results" --download_path "$dir/7.Stats/busco_results/downloads" &> busco_log_out.txt || true
					\time -f "mem=%K RSS=%M elapsed=%E cpu.sys=%S .user=%U" busco -i "$assembly" -o "$pre_label" -m genome -f -c "$b_thr" \
						"$auto_flag" "${busco_pred_flags[@]}" --tar --out_path "$dir/7.Stats/busco_results" --download_path "$dir/7.Stats/busco_results/downloads" &>> busco_log_out.txt || true
				fi
			fi
			rm -rf "$dir/7.Stats/busco_results/downloads" "$dir/7.Stats/busco_results/downloads_post" "$dir/7.Stats/busco_results/downloads_pre" ${aug_overlay_dir:+"$aug_overlay_dir"}
			busco_cogeqc_plots.R "$dir/7.Stats/busco_results" &> "$dir/7.Stats/busco_plots_log_out.txt" || true

			if command -v blobtools >/dev/null 2>&1; then
				mkdir -p "$dir/7.Stats/blobdir_results"; cd "$dir/7.Stats/blobdir_results" || exit 1
				local busco_tsv=""
				if [ -d "../busco_results/${name}" ]; then
					busco_tsv=$(find "../busco_results/${name}" -name "full_table.tsv" | grep -v auto_lineage | head -1)
				fi
				[ -z "$busco_tsv" ] && busco_tsv=$(find ../busco_results/ -path "*${name}*" -name "full_table.tsv" | grep -v "_preILRA/" | grep -v auto_lineage | head -1)
				if [ -n "$busco_tsv" ]; then
					blobtools create --fasta "$dir/$name.ILRA.fasta" --busco "$busco_tsv" "$PWD" &> blobtools.log || true
				else
					blobtools create --fasta "$dir/$name.ILRA.fasta" "$PWD" &> blobtools.log || true
				fi
				if [ -f "$PWD/meta.json" ]; then
					python3 -c '
from blobtk import plot
plot.snail(blobdir=".", output="blobdir_results.snail.png")
plot.snail(blobdir=".", output="blobdir_results.snail.svg")
' &>> blobtools.log || blobtools view --plot --view snail "$PWD" &>> blobtools.log || true
				fi
			fi
		)
	}

	# Branch C: Reference synteny & structural rearrangements (SyRI + plotsr + NGenomeSyn)
	_run_step7_synteny() {
		local b_thr="$1"
		[ -z "$reference" ] && return 0
		(
			echo -e "\nRunning SyRI, plotsr & NGenomeSyn (threads=$b_thr)..."
			mkdir -p "$dir/7.Stats/plotsr_results"; cd "$dir/7.Stats/plotsr_results" || exit 1
			ln -sf "$dir/$name.ILRA.fasta" assembly_ILRA.fasta; ln -sf "$reference" ref.fa
			paste \
				<(for f in $(grep ">" ref.fa | awk '{print $1}' | sort); do grep ">" assembly_ILRA.fasta | awk '{print $1}' | sort | grep -F "${f:1}" | head -1 | sed 's/^>//'; done) \
				<(for f in $(grep ">" ref.fa | awk '{print $1}' | sort); do if grep ">" assembly_ILRA.fasta | awk '{print $1}' | grep -q -F "${f:1}"; then echo "${f:1}"; fi; done) \
				| awk 'NF==2 {print $0}' > contigs_pairs.txt
			if [ -s contigs_pairs.txt ]; then
				seqkit replace -p "(.+)" -r '{kv}' -k contigs_pairs.txt -j "$b_thr" -m to_remove --quiet assembly_ILRA.fasta \
					| awk '!/to_remove/' RS=">" ORS=">" | sed 's,>$,,g' > assembly_ILRA_reduced_comp_ref.fasta
				awk 'NR==FNR {keep[$2]=1; next} /^>/ {id=substr($1,2); ok=(id in keep)} ok {print}' contigs_pairs.txt <(ILRA.fasta2singleLine.pl ref.fa) > ref_reduced_comp_assembly.fasta
				samtools faidx ref_reduced_comp_assembly.fasta 2>> winnowmap_log_out.txt
				meryl count k=19 threads="$b_thr" output merylDB assembly_ILRA_reduced_comp_ref.fasta &> meryl_count_log_out.txt
				meryl print greater-than distinct="$winnowmap_distinct" merylDB > repetitive_k19.txt 2> meryl_print_log_out.txt
				winnowmap -W repetitive_k19.txt -ax asm5 --eqx -t "$b_thr" ref_reduced_comp_assembly.fasta assembly_ILRA_reduced_comp_ref.fasta 2> winnowmap_log_out.txt \
					| samtools view -@ "$b_thr" -O "bam,level=$compression_level" -F 260 -F 2048 -o plotsr_fix.bam - 2>> winnowmap_log_out.txt
				\time -f "mem=%K RSS=%M elapsed=%E cpu.sys=%S .user=%U" syri -c plotsr_fix.bam -r ref_reduced_comp_assembly.fasta -q assembly_ILRA_reduced_comp_ref.fasta -F B --nc "$b_thr" --seed 1 --dir . --prefix plotsr_ &> syri_log_out.txt || true
				if [ -s plotsr_syri.out ]; then
					printf '#file\tname\ttags\n%s/ref_reduced_comp_assembly.fasta\treference\tlw:1.5\n%s/assembly_ILRA_reduced_comp_ref.fasta\tassembly\tlw:1.5\n' "$PWD" "$PWD" > genomes.txt
					plotsr --sr plotsr_syri.out --genomes genomes.txt -o plotsr_assembly_reference_plot.pdf &>> syri_log_out.txt || true
				fi
				rm -rf merylDB plotsr_fix.bam
			fi

			local ngsyn_bin="" _w ng_jobs ng_threads
			if command -v GetTwoGenomeSyn.pl >/dev/null 2>&1; then
				_w=$(command -v GetTwoGenomeSyn.pl)
				if [ -f "$(dirname "$_w")/NGenomeSyn-1.41/bin/GetTwoGenomeSyn.pl" ]; then
					ngsyn_bin="$(dirname "$_w")/NGenomeSyn-1.41/bin/GetTwoGenomeSyn.pl"
				else
					ngsyn_bin="$_w"
				fi
			fi
			if [ -n "$ngsyn_bin" ]; then
				mkdir -p "$dir/7.Stats/NGenomeSyn"; cd "$dir/7.Stats/NGenomeSyn" || exit 1
				awk '{ if (substr($0, 1, 1)==">") {sub(/[[:space:]].*/, "", $0); filename=(substr($0,2) "_first.fa")} print $0 >> filename; close(filename) }' "$dir/$name.ILRA.fasta"
				awk '{ if (substr($0, 1, 1)==">") {sub(/[[:space:]].*/, "", $0); filename=(substr($0,2) "_second.fa")} print $0 >> filename; close(filename) }' "$reference"
				minimap2 -x asm20 -t "$b_thr" "$reference" "$dir/$name.ILRA.fasta" 2>> GetTwoGenomeSyn.pl_log_out.txt \
					| awk -v ml="$ngenomesyn_min_len" '$10 >= ml || $11 >= ml {print $1"\t"$6}' | sort -u > .syntenic_pairs.tsv
				if [ -s .syntenic_pairs.tsv ]; then
					ng_jobs=$blocks_size
					[ "$ng_jobs" -gt "$b_thr" ] && ng_jobs=$b_thr
					[ "$ng_jobs" -lt 1 ] && ng_jobs=1
					ng_threads=$(( b_thr / ng_jobs ))
					[ "$ng_threads" -lt 1 ] && ng_threads=1
					export ngsyn_bin ngenomesyn_min_len ng_threads
					parallel --colsep '\t' -j "$ng_jobs" '
						f1="{1}_first.fa"; f2="{2}_second.fa"
						if [ -f "$f1" ] && [ -f "$f2" ]; then
							len1=$(assembly-stats "$f1" | grep sum | sed "s/^sum = //;s/, .*//")
							len2=$(assembly-stats "$f2" | grep sum | sed "s/^sum = //;s/, .*//")
							perl "$ngsyn_bin" -InGenomeA "$f1" -InGenomeB "$f2" -OutPrefix "${f1%.*}vs${f2%.*}" \
								-MappingBin minimap2 -MinAlgLen "$ngenomesyn_min_len" -MinLenA "$len1" -MinLenB "$len2" -NumThreads "$ng_threads" &>> GetTwoGenomeSyn.pl_log_out.txt || true
						fi
					' :::: .syntenic_pairs.tsv
				fi
				rm -f ./*.fa .syntenic_pairs.tsv
				tar -cf NGenomeSyn_full_out.tar . &>> GetTwoGenomeSyn.pl_log_out.txt || true
				find . -maxdepth 1 -type f ! -name "*.png" ! -name "*.pdf" ! -name "*.svg" ! -name "*.tar" ! -name "*_log_out.txt" -delete 2>/dev/null || true
			fi
		)
	}

	if [ "${step7_parallel:-yes}" == "yes" ] && [ "$cores" -ge 6 ]; then
		if [ -n "$reference" ]; then
			# Off-critical-path Tapestry scheduling: Branch C runs Synteny -> Tapestry concurrently alongside QUAST (40%) and BUSCO+BlobTools (42%)
			s7_thr_a=$(( cores * 40 / 100 )); [ "$s7_thr_a" -lt 2 ] && s7_thr_a=2
			s7_thr_b=$(( cores * 42 / 100 )); [ "$s7_thr_b" -lt 4 ] && s7_thr_b=4
			s7_thr_c=$(( cores - s7_thr_a - s7_thr_b )); [ "$s7_thr_c" -lt 2 ] && s7_thr_c=2
			echo -e "\nStep 7 parallel DAG (-S7p yes): QUAST=${s7_thr_a}t || BUSCO+BlobTools=${s7_thr_b}t || Synteny+Tapestry=${s7_thr_c}t"
			_run_step7_quast_tapestry "$s7_thr_a" &
			_s7_pid_a=$!
			_run_step7_busco_blobtools "$s7_thr_b" &
			_s7_pid_b=$!
			( _run_step7_synteny "$s7_thr_c"; _run_step7_tapestry "$s7_thr_c" ) &
			_s7_pid_c=$!
			wait "$_s7_pid_a" "$_s7_pid_b" "$_s7_pid_c" || true
		else
			s7_thr_a=$(( cores * 35 / 100 )); [ "$s7_thr_a" -lt 2 ] && s7_thr_a=2
			s7_thr_b=$(( cores - s7_thr_a )); [ "$s7_thr_b" -lt 4 ] && s7_thr_b=4
			echo -e "\nStep 7 parallel DAG (-S7p yes): QUAST+Tapestry=${s7_thr_a}t || BUSCO+BlobTools=${s7_thr_b}t"
			( _run_step7_quast_tapestry "$s7_thr_a"; _run_step7_tapestry "$s7_thr_a" ) &
			_s7_pid_a=$!
			_run_step7_busco_blobtools "$s7_thr_b" &
			_s7_pid_b=$!
			wait "$_s7_pid_a" "$_s7_pid_b" || true
		fi
	else
		_run_step7_quast_tapestry "$cores"
		_run_step7_tapestry "$cores"
		_run_step7_busco_blobtools "$cores"
		[ -n "$reference" ] && _run_step7_synteny "$cores"
	fi
	[ -n "$tmp_quast_lr" ] && rm -f "$tmp_quast_lr"
	cd "$dir/7.Stats" || exit 1

	# Reference-free meryl k=21 Merqury QV/genome-size & reference-proteome/prodigal ORF integrity checks (concurrent)
	_s7_extra_pids=()
	if [ "${step7_kmer_qv:-yes}" == "yes" ] && [ -f "$CURRENT_DIR_SCRIPTS/kmer_qv_stats.py" ]; then
		python3 "$CURRENT_DIR_SCRIPTS/kmer_qv_stats.py" \
			--assembly "$dir/$name.ILRA.fasta" \
			--outdir "$dir" \
			--illumina-prefix "${illuminaReads:-}" \
			--long-reads "${correctedReads:-}" \
			--threads "$(( cores > 2 ? cores / 2 : 1 ))" &> "$dir/7.Stats/kmer_qv_log_out.txt" &
		_s7_extra_pids+=("$!")
	fi
	if [ -f "$CURRENT_DIR_SCRIPTS/proteome_orf_qc.py" ]; then
		if [ -n "${ref_proteome:-}" ] || [ "$top_level" == "P" ]; then
			python3 "$CURRENT_DIR_SCRIPTS/proteome_orf_qc.py" \
				--pre-assembly "$assembly" \
				--post-assembly "$dir/$name.ILRA.fasta" \
				--outdir "$dir" \
				--name "$name" \
				--ref-proteome "${ref_proteome:-}" \
				--top-level "$top_level" \
				--threads "$(( cores > 2 ? cores / 2 : 1 ))" &> "$dir/7.Stats/proteome_orf_qc_log_out.txt" &
			_s7_extra_pids+=("$!")
		fi
	fi
	[ "${#_s7_extra_pids[@]}" -gt 0 ] && wait "${_s7_extra_pids[@]}" || true

	time2=$(date +%s)
	record_step_time "Step 7" "Assembly QC, BUSCO, QUAST & Synteny" "$time1" "$time2" "completed"
	echo -e "\nSTEP 7 core evaluations: DONE ($((time2 - time1)) secs)"
else
	echo "Step 7 quality assessment skipped (-q no)."
fi

#### Structured QC Tables, Excel Export, MultiQC (+ AI), Gantt Chart, QC PDF, IGV & Sphinx Report
if [ -f "$CURRENT_DIR_SCRIPTS/collect_qc_tables.py" ]; then
	python3 "$CURRENT_DIR_SCRIPTS/collect_qc_tables.py" --outdir "$dir" --name "$name" --orig-assembly "$assembly" --reference "${reference:-}" || true
fi

if [ -n "${LLM_ENDPOINT:-}" ] && [ "$ai_insights" != "no" ]; then
	# AI-enabled path: keep LLM-querying tools strictly sequential (llm_common invariant #2) while running non-LLM tasks concurrently
	_post_bg_pids=()
	if [ "$convert_tables_excel" == "yes" ] && [ -f "$CURRENT_DIR_SCRIPTS/convert_tables_xlsx.py" ]; then
		python3 "$CURRENT_DIR_SCRIPTS/convert_tables_xlsx.py" --dir "$dir/QC_and_others/tables" 2> "$dir/QC_and_others/excel_export_log_out.txt" &
		_post_bg_pids+=("$!")
	fi
	_gantt_pid=""
	if [ -s "$dir/provenance/step_times.tsv" ] && [ -f "$CURRENT_DIR_SCRIPTS/R_gantt_chart.R" ]; then
		Rscript "$CURRENT_DIR_SCRIPTS/R_gantt_chart.R" "$dir/provenance/step_times.tsv" "$dir/QC_and_others/plots/pipeline_gantt_chart" &> "$dir/QC_and_others/gantt_chart_log_out.txt" &
		_gantt_pid="$!"
	fi
	if [ -f "$CURRENT_DIR_SCRIPTS/build_act_viewer.py" ]; then
		python3 "$CURRENT_DIR_SCRIPTS/build_act_viewer.py" --outdir "$dir" --name "$name" --reference "${reference:-}" --gff "${gff_file:-}" 2> "$dir/QC_and_others/act_viewer_log_out.txt" &
		_post_bg_pids+=("$!")
	fi
	if [ -f "$CURRENT_DIR_SCRIPTS/build_igv_session.py" ]; then
		python3 "$CURRENT_DIR_SCRIPTS/build_igv_session.py" --outdir "$dir" --name "$name" --reference "${reference:-}" --gff "${gff_file:-}" 2> "$dir/QC_and_others/igv_viewer_log_out.txt" &
		_post_bg_pids+=("$!")
	fi
	write_provenance &
	_post_bg_pids+=("$!")

	if [[ "$quality_step" == "yes" ]]; then
		mkdir -p "$dir/QC_and_others/multiqc"
		if [[ ",$ai_insights," == *",all,"* || ",$ai_insights," == *",multiqc,"* ]] && [ -f "$CURRENT_DIR_SCRIPTS/multiqc_ai.py" ]; then
			read -r -a mqa_arr <<< "$multiqc_ai_args"
			python3 "$CURRENT_DIR_SCRIPTS/multiqc_ai.py" "${mqa_arr[@]}" --force -o "$dir/QC_and_others/multiqc" "$dir" &> "$dir/QC_and_others/multiqc/multiqc_log_out.txt" || \
				{ command -v multiqc >/dev/null 2>&1 && multiqc --force -o "$dir/QC_and_others/multiqc" "$dir" &>> "$dir/QC_and_others/multiqc/multiqc_log_out.txt" || true; }
		elif command -v multiqc >/dev/null 2>&1; then
			multiqc --force -o "$dir/QC_and_others/multiqc" "$dir" &> "$dir/QC_and_others/multiqc/multiqc_log_out.txt" || true
		fi
		if [ -f "$CURRENT_DIR_SCRIPTS/llm_insight.py" ]; then
			python3 "$CURRENT_DIR_SCRIPTS/llm_insight.py" --outdir "$dir" --name "$name" --reference "${reference:-}" --tasks "$ai_insights" &> "$dir/QC_and_others/ai_insights_log_out.txt" || true
		fi
		[ -n "$_gantt_pid" ] && wait "$_gantt_pid" || true
		if [ -f "$CURRENT_DIR_SCRIPTS/build_qc_pdf.py" ]; then
			python3 "$CURRENT_DIR_SCRIPTS/build_qc_pdf.py" --outdir "$dir" --name "$name" --ai-pdf "$ai_qc_pdf" &> "$dir/QC_and_others/qc_pdf_log_out.txt" || true
		fi
	else
		[ -n "$_gantt_pid" ] && wait "$_gantt_pid" || true
	fi
	[ "${#_post_bg_pids[@]}" -gt 0 ] && wait "${_post_bg_pids[@]}" || true
else
	# Standard non-AI path: run independent reporting, viewer, MultiQC, Gantt->PDF, Excel, and provenance tasks concurrently
	_post_pids=()
	if [ "$convert_tables_excel" == "yes" ] && [ -f "$CURRENT_DIR_SCRIPTS/convert_tables_xlsx.py" ]; then
		python3 "$CURRENT_DIR_SCRIPTS/convert_tables_xlsx.py" --dir "$dir/QC_and_others/tables" 2> "$dir/QC_and_others/excel_export_log_out.txt" &
		_post_pids+=("$!")
	fi
	(
		if [ -s "$dir/provenance/step_times.tsv" ] && [ -f "$CURRENT_DIR_SCRIPTS/R_gantt_chart.R" ]; then
			Rscript "$CURRENT_DIR_SCRIPTS/R_gantt_chart.R" "$dir/provenance/step_times.tsv" "$dir/QC_and_others/plots/pipeline_gantt_chart" &> "$dir/QC_and_others/gantt_chart_log_out.txt" || true
		fi
		if [[ "$quality_step" == "yes" ]] && [ -f "$CURRENT_DIR_SCRIPTS/build_qc_pdf.py" ]; then
			python3 "$CURRENT_DIR_SCRIPTS/build_qc_pdf.py" --outdir "$dir" --name "$name" --ai-pdf "$ai_qc_pdf" &> "$dir/QC_and_others/qc_pdf_log_out.txt" || true
		fi
	) &
	_post_pids+=("$!")
	if [[ "$quality_step" == "yes" ]] && command -v multiqc >/dev/null 2>&1; then
		mkdir -p "$dir/QC_and_others/multiqc"
		multiqc --force -o "$dir/QC_and_others/multiqc" "$dir" &> "$dir/QC_and_others/multiqc/multiqc_log_out.txt" &
		_post_pids+=("$!")
	fi
	if [ -f "$CURRENT_DIR_SCRIPTS/build_act_viewer.py" ]; then
		python3 "$CURRENT_DIR_SCRIPTS/build_act_viewer.py" --outdir "$dir" --name "$name" --reference "${reference:-}" --gff "${gff_file:-}" 2> "$dir/QC_and_others/act_viewer_log_out.txt" &
		_post_pids+=("$!")
	fi
	if [ -f "$CURRENT_DIR_SCRIPTS/build_igv_session.py" ]; then
		python3 "$CURRENT_DIR_SCRIPTS/build_igv_session.py" --outdir "$dir" --name "$name" --reference "${reference:-}" --gff "${gff_file:-}" 2> "$dir/QC_and_others/igv_viewer_log_out.txt" &
		_post_pids+=("$!")
	fi
	write_provenance &
	_post_pids+=("$!")
	[ "${#_post_pids[@]}" -gt 0 ] && wait "${_post_pids[@]}" || true
fi

if [[ "$quality_step" == "yes" ]] && [ -x "$CURRENT_DIR_SCRIPTS/sphinx_report.sh" ]; then
	"$CURRENT_DIR_SCRIPTS/sphinx_report.sh" "$dir" "$name" "$tidy_report_files" &> "$dir/QC_and_others/sphinx_report_log_out.txt" || true
fi

if [ -n "${LLM_ENDPOINT:-}" ]; then
	python3 -c 'import os,sys; sys.path.insert(0,sys.argv[1]); import llm_common; llm_common.redact_outputs(sys.argv[2], os.environ.get("LLM_ENDPOINT"), os.environ.get("LLM_API_KEY"))' "$CURRENT_DIR_SCRIPTS" "$dir" || true
fi

#### Tidying Alignment & Temporary Files (BAM -> CRAM, pigz FASTAs at -$compression_level, Relink Report)
if [ "$tidy_tmp_files" == "yes" ]; then
	echo -e "\nTidying output storage (BAM -> CRAM, pigz level -$compression_level on intermediate FASTA/FASTQ/VCF files)..."
	_cram_pids=()
	if [[ -d "$dir/4.pilon" ]]; then
		for i in $(seq 1 1 "$number_iterations_icorn"); do
			if [ -f "$dir/4.pilon/ill_reads$i.bam" ] && [ -f "$dir/3.ABACAS2/03b.assembly.fa" ]; then
				(
					samtools view -@ "$cores" -T "$dir/3.ABACAS2/03b.assembly.fa" -C -o "$dir/4.pilon/ill_reads$i.bam.cram" "$dir/4.pilon/ill_reads$i.bam" && \
						samtools quickcheck "$dir/4.pilon/ill_reads$i.bam.cram" && rm -f "$dir/4.pilon/ill_reads$i.bam" "$dir/4.pilon/ill_reads$i.bam.bai" || true
				) &
				_cram_pids+=("$!")
			fi
		done
	fi
	step4_fa_tidy=$(find "$dir" -maxdepth 2 -name "04.assembly.fa" | head -1)
	if [ -f "$dir/5.Circlator/Mapped.corrected.04.bam" ] && [ -n "$step4_fa_tidy" ]; then
		(
			samtools view -@ "$cores" -T "$step4_fa_tidy" -C -o "$dir/5.Circlator/Mapped.corrected.04.bam.cram" "$dir/5.Circlator/Mapped.corrected.04.bam" && \
				samtools quickcheck "$dir/5.Circlator/Mapped.corrected.04.bam.cram" && rm -f "$dir/5.Circlator/Mapped.corrected.04.bam" || true
		) &
		_cram_pids+=("$!")
	fi
	if [ -f "$dir/5.Circlator/Out.Circ/01.mapreads.bam" ] && [ -f "$dir/5.Circlator/ForCirc.Ref_2.fasta" ]; then
		(
			samtools view -@ "$cores" -T "$dir/5.Circlator/ForCirc.Ref_2.fasta" -C -o "$dir/5.Circlator/Out.Circ/01.mapreads.bam.cram" "$dir/5.Circlator/Out.Circ/01.mapreads.bam" && \
				samtools quickcheck "$dir/5.Circlator/Out.Circ/01.mapreads.bam.cram" && rm -f "$dir/5.Circlator/Out.Circ/01.mapreads.bam" || true
		) &
		_cram_pids+=("$!")
	fi
	[ "${#_cram_pids[@]}" -gt 0 ] && wait "${_cram_pids[@]}" || true
	rm -f "$dir/input_assembly.fasta" "$dir/0.Read_QC"/subsampled_illumina_*.fastq.gz "$dir/0.Read_QC"/subsampled_long_reads.*.gz "$dir/0.Read_QC"/host_depleted_illumina_*.fastq.gz "$dir/0.Read_QC"/host_depleted_long_reads.*.gz 2>/dev/null || true
	# Batch-gzip intermediate FASTAs, FASTQs, VCFs, and plots inside step folders (sparing root <name>.ILRA.fasta, sphinx_report, and symlinks)
	find "$dir" -mindepth 2 -maxdepth 7 -type f \
		! -path "$dir/sphinx_report/*" ! -path "$dir/QC_and_others/*" ! -path "$dir/data/*" ! -path "*/busco_results*/*" \
		\( -name "*.fa" -o -name "*.fasta" -o -name "*.fna" -o -name "*.fq" -o -name "*.fastq" -o -name "*.plot" -o -name "*.vcf" -o -name "*.blast" -o -name "ICORN2.03b.assembly.fa.*" \) \
		! -name "*.gz" -print0 | xargs -0 -r pigz -f -"$compression_level" -p "$cores" 2>/dev/null || true
	find "$dir" -maxdepth 7 -type f \( -name "*.bam" -o -name "*.sam" -o -name "*.nhr" -o -name "*.nin" -o -name "*.nsq" -o -name "*.ndb" -o -name "*.not" -o -name "*.ntf" -o -name "*.nto" -o -name "*.fai" -o -name "*.bai" -o -name "*.dict" \) -delete 2>/dev/null || true
	if [ -f "$CURRENT_DIR_SCRIPTS/relink_archived_report.py" ]; then
		python3 "$CURRENT_DIR_SCRIPTS/relink_archived_report.py" "$dir" || true
	fi
fi
rm -f "$dir/input_assembly.fasta"
_ilra_cleanup_trap

mkdir -p "$dir/all_logs"
cd "$dir" || exit 1
for lf in $(find . -maxdepth 3 -type f -name "*log_out*"); do
	cp -f "$lf" "$dir/all_logs/$(echo "$lf" | sed -e 's,^\./,,; s,/,_,g')" 2>/dev/null || true
done
ls -Rslh "$dir" &> "$dir/all_output_files_log_out.txt"

end=$(date +%s); runtime=$((end - start))
echo -e "\n========================================================================"
echo -e "ILRA v${ILRA_VERSION} COMPLETED ($(date))"
echo -e "  Original assembly:  $orig_assembly_input"
echo -e "  Improved assembly:  $dir/$name.ILRA.fasta"
echo -e "  Excluded contigs:   $dir/Excluded.contigs.fofn"
[ -f "$dir/final_report.html" ] && echo -e "  Interactive report: $dir/final_report.html"
echo -e "  Provenance folder:  $dir/provenance/run_parameters_latest.yaml"
echo -e "  Total runtime:      $runtime secs ($((runtime / 60)) min)"
echo -e "========================================================================\n"
