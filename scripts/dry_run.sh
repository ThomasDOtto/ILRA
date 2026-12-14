#!/bin/bash
dry_errors=0; dry_warnings=0
dry_err()  { echo -e "  \033[1;31mERROR:\033[0m $1"; dry_errors=$((dry_errors + 1)); }
dry_warn() { echo -e "  \033[1;33mWARNING:\033[0m $1"; dry_warnings=$((dry_warnings + 1)); }
dry_ok()   { echo "  ok: $1"; }
dry_file() {
	local label="$1" f="$2"
	[ -z "$f" ] && return 0
	if [ -f "$f" ]; then dry_ok "$label: $f"; else dry_err "$label does not exist: $f"; fi
}
dry_tool() {
	local t
	for t in "$@"; do
		if command -v "$t" >/dev/null 2>&1; then dry_ok "$t ($(command -v "$t"))"; else dry_err "$t is not in PATH"; fi
	done
}
dry_tool_opt() {
	local t
	for t in "$@"; do
		if command -v "$t" >/dev/null 2>&1; then dry_ok "$t ($(command -v "$t"))"; else dry_warn "optional tool $t is not in PATH (report/QC step will degrade gracefully)"; fi
	done
}

echo -e "\n========================================================================"
echo "DRY RUN: validating ILRA v${ILRA_VERSION} configuration (nothing written to $dir)"
echo -e "========================================================================\n"

echo "Inputs & References:"
dry_file "input assembly (-a)" "$assembly"
if [ "$correction_illumina_reads" == "yes" ] || [ -n "$illumina_reads" ]; then
	if [ "${illumina_reads_is_acc:-0}" -eq 1 ]; then
		if ! python3 "$CURRENT_DIR_SCRIPTS/ena_download.py" --accession "$illumina_reads" --mode paired --preview; then
			dry_err "Could not resolve Illumina ENA/SRA accession '$illumina_reads'"
		fi
	else
		dry_file "Illumina R1 (-I)" "${illumina_reads}_1.fastq.gz"
		dry_file "Illumina R2 (-I)" "${illumina_reads}_2.fastq.gz"
	fi
else
	dry_warn "Illumina reads not provided (-C no): Step 2b overlap coverage check and Step 4 short-read polishing will be skipped"
fi

if [ -n "$corrected_reads" ]; then
	if [ "${corrected_reads_is_acc:-0}" -eq 1 ]; then
		if ! python3 "$CURRENT_DIR_SCRIPTS/ena_download.py" --accession "$corrected_reads" --mode long --preview; then
			dry_err "Could not resolve corrected long-read ENA/SRA accession '$corrected_reads'"
		fi
	else
		dry_file "corrected long reads (-c)" "$corrected_reads"
	fi
else
	dry_warn "corrected_reads (-c) not provided: Step 5 Circlator and Step 7 Tapestry will be skipped"
fi

if [ -n "$raw_long_reads" ]; then
	if [ "${raw_long_reads_is_acc:-0}" -eq 1 ]; then
		if ! python3 "$CURRENT_DIR_SCRIPTS/ena_download.py" --accession "$raw_long_reads" --mode long --preview; then
			dry_err "Could not resolve raw long-read ENA/SRA accession '$raw_long_reads'"
		fi
	else
		dry_file "raw long reads (-rlr)" "$raw_long_reads"
	fi
fi

if [ -n "$reference" ]; then
	dry_file "reference genome (-r)" "$reference"
else
	dry_warn "reference (-r) not provided: Step 3 ABACAS2 and reference-guided Step 7 Synteny/QUAST comparisons will be skipped"
fi
[ -n "$gff_file" ] && dry_file "reference annotation (-g)" "$gff_file"
[ -n "$ref_proteome" ] && dry_file "reference proteome (-faa)" "$ref_proteome"
[ -n "$host_reference" ] && dry_file "host reference genome (-Hr)" "$host_reference"

echo -e "\nDatabases (mode=$mode):"
if [[ "$mode" == "taxon" || "$mode" == "both" ]]; then
	dry_file "NCBI taxdump names.dmp" "$databases/taxdump/names.dmp"
	dry_file "NCBI taxdump nodes.dmp" "$databases/taxdump/nodes.dmp"
	_kdb="$databases/$kraken2_databases"
	[[ "$kraken2_databases" == /* ]] && _kdb="$kraken2_databases"
	if [ ! -f "$_kdb/hash.k2d" ] && [ "$kraken2_databases" == "k2_pluspfp" ]; then
		for _alt_kdb in k2_pluspfp_16gb k2_pluspf k2_eupathdb48 k2_core_nt standard_eupathdb_48_kraken2_db; do
			if [ -f "$databases/$_alt_kdb/hash.k2d" ]; then
				_kdb="$databases/$_alt_kdb"
				break
			fi
		done
	fi
	dry_file "Kraken2 hash.k2d" "$_kdb/hash.k2d"
fi
if [[ "$mode" == "blast" || "$mode" == "both" ]]; then
	for _dbf in contam_in_euks.fa contam_in_prok.fa adaptors_for_screening_euks.fa adaptors_for_screening_proks.fa mito.ndb taxdb.btd rrna; do
		dry_file "NCBI FCS $_dbf" "$databases/$_dbf"
	done
fi
[ "$mode" == "light" ] && dry_ok "light mode: Step 6 Kraken2/BLAST decontamination skipped"

echo -e "\nOutput Directory:"
if [ -d "$dir" ]; then
	dry_warn "$dir already exists (resume from a step with -d / debug_step, or allow rerun)"
fi
_probe="$dir"
while [ ! -d "$_probe" ] && [ "$_probe" != "/" ]; do _probe=$(dirname "$_probe"); done
if [ -w "$_probe" ]; then dry_ok "$dir is writable (via $_probe)"; else dry_err "$dir cannot be created or written ($_probe is not writable)"; fi

echo -e "\nRequired & Optional Tools:"
dry_tool ILRA.removesmalls.pl ILRA.findoverlaps_ver3.pl assembly-stats parallel samtools bedtools pigz seqkit Rscript python3 perl
[ "$step2a_engine" == "minimap2" ] && dry_tool minimap2
[ "$step2a_engine" == "blast" ] && dry_tool makeblastdb blastn
if [ "$step2a_engine" == "auto" ]; then
	dry_tool makeblastdb blastn
	dry_tool_opt minimap2
fi
[ -n "$host_reference" ] && dry_tool minimap2 seqtk
[ -n "$ref_proteome" ] && dry_tool miniprot
if [ "$correction_illumina_reads" == "yes" ]; then
	dry_tool bowtie2 java
	if command -v bwa-mem3 >/dev/null 2>&1; then
		dry_ok "Step 2b aligner: bwa-mem3 ($(command -v bwa-mem3))"
	elif command -v bwa-mem2 >/dev/null 2>&1; then
		dry_ok "Step 2b aligner fallback: bwa-mem2 ($(command -v bwa-mem2))"
	elif command -v bwa >/dev/null 2>&1; then
		dry_ok "Step 2b aligner fallback: bwa ($(command -v bwa))"
	elif command -v bowtie2 >/dev/null 2>&1; then
		dry_ok "Step 2b aligner fallback: bowtie2 ($(command -v bowtie2))"
	else
		dry_err "No Step 2b aligner (bwa-mem3, bwa-mem2, bwa, or bowtie2) found in PATH"
	fi
fi
[ "$doAbacas2" -eq 1 ] && dry_tool abacas2.nonparallel.sh nucmer delta-filter show-coords fastaq
if [ "$correction_illumina_reads" == "yes" ]; then
	if [ "$polisher_engine" == "polypolish" ]; then
		dry_tool polypolish
	elif [ "$polisher_engine" == "pilon" ] || [ "$pilon" == "yes" ]; then
		dry_tool pilon
	else
		dry_tool icorn2.serial_bowtie2.sh findknownsnps
		[ "$polisher_caller" == "bcftools" ] && dry_tool bcftools
	fi
fi
if [ -n "$corrected_reads" ]; then
	dry_tool meryl winnowmap circlator
	[ "$step5_bait_organelles" == "yes" ] && dry_tool seqtk
fi
if [ "${max_depth_illumina:-0}" -gt 0 ] || [ "${max_depth_long:-0}" -gt 0 ] || [ "${step7_max_depth:-50}" -gt 0 ]; then
	dry_tool seqtk
fi
if [[ "$mode" == "taxon" || "$mode" == "both" ]]; then
	if command -v k2 >/dev/null 2>&1; then
		dry_ok "k2 ($(command -v k2))"
	else
		dry_tool kraken2
	fi
	dry_tool rcf taxonkit extract_kraken_reads.py
fi
[[ "$mode" == "blast" || "$mode" == "both" ]] && dry_tool blastn blastdbcmd makeblastdb vecscreen VSlistTo1HitPerLine.sh
if [ "$quality_assessment" == "yes" ]; then
	dry_tool gtool.py quast.py busco
	[ -n "$illumina_reads" ] && dry_tool fastqc
	[ -n "$reference" ] && dry_tool syri plotsr
	[ -n "$corrected_reads" ] && dry_tool_opt weave
	[ "$step7_read_concordance" == "yes" ] && dry_tool_opt bcftools minimap2
	[ "$step7_kmer_qv" == "yes" ] && dry_tool_opt meryl
	dry_tool_opt fastp multiqc sphinx-build blobtools taxonkit create_report act
fi

echo -e "\nExecution Plan Summary:"
echo "  project name:     $name -> $dir/$name.ILRA.fasta"
echo "  steps range:      $debug_step -> ${end_step}"
echo "  step 0 read QC:   $qc_reads (read-QC-only; Illumina=${illumina_reads:-none}, long_reads=${corrected_reads:-none}, host_ref=${host_reference:-none}, max_depth_illumina=${max_depth_illumina}x, max_depth_long=${max_depth_long}x)"
echo "  step 1 filter:    contigs >= $filter_contig_size bp"
echo "  step 2 overlaps:  Step 2a engine=$step2a_engine (auto_mb=${step2a_auto_mb}Mbp; BLAST+ W=$megablast_word_size, e=$megablast_evalue, dust=$megablast_dust; len>=$overlap_length, id>=$overlap_identity%, contained>=$overlap_fraction%)"
echo "                    Step 2b aligner=$step2b_aligner (R=$range_insert_size) + streaming findoverlaps (Cd=$contained_end_deviation, Od=$overlap_end_deviation, Mc=$merging_coverage_threshold+$merging_coverage_deviation, two_sided=$merging_two_sided, filter_uncov=$filter_using_illumina@$notcovered_ratio_threshold)"
echo "  step 3 ABACAS2:   $( [ "$doAbacas2" -eq 1 ] && echo "enabled ($abacas_comparison, len>=$abacas_min_length, id>=$abacas_min_identity%, check_overlap=$abacas_check_overlap, max_end=$abacas_max_contig_end, gap=$abacas_gap_size)" || echo "skipped (no reference)" )"
echo "  step 4 polishing: $( [ "$correction_illumina_reads" == "yes" ] && echo "engine=$polisher_engine (guard=$polishing_guard)$( [ "$polisher_engine" == "pilon" ] && echo " (--fix $pilon_fix)" || { [ "$polisher_engine" == "polypolish" ] && echo " (all-alignments repeat-aware)" || echo " (caller=$polisher_caller, aligner=$step4_aligner, reorder=$step4_reorder, parts=$parts_icorn2_split, whole_snpomatic=$icorn2_whole_snpomatic, zero_var_skip=$icorn2_zero_var_skip, skip_converged=$icorn2_skip_converged, early_stop=$icorn2_early_stop)"; } ), $iterations_polishing iteration(s)" || echo "skipped (-C no)" )"
echo "  step 5 circlator: regex '$seq_circularize' (trim_overlaps=$step5_trim_overlaps, rotate_origin=$step5_rotate_origin$( [ -n "$corrected_reads" ] && echo ", Circlator bait=$step5_bait_organelles, max_depth=${step5_max_depth}x" || echo ", direct overlap/concatemer mode" ))"
echo "  step 6 decontam:  mode=$mode$( [[ "$mode" == "taxon" || "$mode" == "both" ]] && echo " (Kraken2 k2 daemon=$kraken2_use_daemon, db=$kraken2_databases, conf=$kraken2_confidence, keep_unclassified=$kraken2_keep_unclassified, protect_evidence=$kraken2_protect_evidence)" )"
echo "  step 7 final QC:  $quality_assessment (reuse_bams=$step7_reuse_bams, max_depth=${step7_max_depth}x, parallel=$step7_parallel, concordance=$step7_read_concordance, kmer_qv=$step7_kmer_qv, ref_proteome=${ref_proteome:-none}, BUSCO db=${busco_db:-auto}, predictor=$busco_predictor)"
echo "  storage & tidy:   tidy_tmp_files=$tidy_tmp_files, tidy_report_files=$tidy_report_files, compression_level=$compression_level (no uncompressed .sam)"
echo "  AI insights:      $( [ -n "$LLM_ENDPOINT" ] && echo "enabled (model=${LLM_MODEL:-default}, tasks=$ai_insights, ai_qc_pdf=$ai_qc_pdf; endpoint & key redacted)" || echo "disabled (no llm_endpoint)" )"
echo "  resources:        $threads threads, block_size=$block_size, java_memory=$java_memory, low_memory=$low_memory, low_space=$low_space"

echo ""
if [ "$dry_errors" -gt 0 ]; then
	echo -e "\033[1;31mDry run finished with $dry_errors error(s) and $dry_warnings warning(s). Fix the errors above before running.\033[0m\n"
	exit 1
fi
echo -e "\033[1;32mDry run passed with 0 errors and $dry_warnings warning(s). Set dry_run: \"no\" (or omit -dry) to execute.\033[0m\n"
exit 0
