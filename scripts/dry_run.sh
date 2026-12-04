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
if [ "$correction_illumina_reads" == "yes" ]; then
	dry_file "Illumina R1 (-I)" "${illumina_reads}_1.fastq.gz"
	dry_file "Illumina R2 (-I)" "${illumina_reads}_2.fastq.gz"
elif [ -n "$illumina_reads" ]; then
	dry_file "Illumina R1 (-I, QC only)" "${illumina_reads}_1.fastq.gz"
	dry_file "Illumina R2 (-I, QC only)" "${illumina_reads}_2.fastq.gz"
else
	dry_warn "Illumina reads not provided (-C no): Step 2b overlap coverage check and Step 4 short-read polishing will be skipped"
fi

if [ -n "$corrected_reads" ]; then
	dry_file "corrected long reads (-c)" "$corrected_reads"
else
	dry_warn "corrected_reads (-c) not provided: Step 5 Circlator and Step 7 Tapestry will be skipped"
fi
[ -n "$raw_long_reads" ] && dry_file "raw long reads (-rlr)" "$raw_long_reads"

if [ -n "$reference" ]; then
	dry_file "reference genome (-r)" "$reference"
else
	dry_warn "reference (-r) not provided: Step 3 ABACAS2 and reference-guided Step 7 Synteny/QUAST comparisons will be skipped"
fi
[ -n "$gff_file" ] && dry_file "reference annotation (-g)" "$gff_file"

echo -e "\nDatabases (mode=$mode):"
if [[ "$mode" == "taxon" || "$mode" == "both" ]]; then
	dry_file "NCBI taxdump names.dmp" "$databases/taxdump/names.dmp"
	dry_file "NCBI taxdump nodes.dmp" "$databases/taxdump/nodes.dmp"
	_kdb="$databases/$kraken2_databases"
	[[ "$kraken2_databases" == /* ]] && _kdb="$kraken2_databases"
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
dry_tool ILRA.removesmalls.pl ILRA.findoverlaps_ver3.pl assembly-stats formatdb megablast parallel samtools bedtools pigz seqkit Rscript python3 perl
[ "$correction_illumina_reads" == "yes" ] && dry_tool smalt bowtie2 java
[ "$doAbacas2" -eq 1 ] && dry_tool abacas2.nonparallel.sh nucmer delta-filter show-coords fastaq
if [ "$correction_illumina_reads" == "yes" ]; then
	if [ "$pilon" == "yes" ]; then
		dry_tool pilon
	else
		dry_tool icorn2.serial_bowtie2.sh findknownsnps
	fi
fi
[ -n "$corrected_reads" ] && dry_tool meryl winnowmap circlator
[[ "$mode" == "taxon" || "$mode" == "both" ]] && dry_tool kraken2 rcf taxonkit extract_kraken_reads.py
[[ "$mode" == "blast" || "$mode" == "both" ]] && dry_tool blastn blastdbcmd vecscreen VSlistTo1HitPerLine.sh
if [ "$quality_assessment" == "yes" ]; then
	dry_tool gtool.py quast.py busco
	[ -n "$illumina_reads" ] && dry_tool fastqc
	[ -n "$reference" ] && dry_tool syri plotsr
	[ -n "$corrected_reads" ] && dry_tool_opt weave
	dry_tool_opt fastp multiqc sphinx-build blobtools taxonkit
fi

echo -e "\nExecution Plan Summary:"
echo "  project name:     $name -> $dir/$name.ILRA.fasta"
echo "  steps range:      $debug_step -> ${end_step}"
echo "  step 0 read QC:   $qc_reads (read-QC-only; Illumina=${illumina_reads:-none}, long_reads=${corrected_reads:-none})"
echo "  step 1 filter:    contigs >= $filter_contig_size bp"
echo "  step 2 overlaps:  MegaBLAST (W=$megablast_word_size, e=$megablast_evalue, dust=$megablast_dust, len>=$overlap_length, id>=$overlap_identity%, contained>=$overlap_fraction%)"
echo "                    Step 2b SMALT (k=$smalt_kmer, s=$smalt_step, R=$range_insert_size) + streaming findoverlaps (Cd=$contained_end_deviation, Od=$overlap_end_deviation, Mc=$merging_coverage_threshold+$merging_coverage_deviation, two_sided=$merging_two_sided, filter_uncov=$filter_using_illumina@$notcovered_ratio_threshold)"
echo "  step 3 ABACAS2:   $( [ "$doAbacas2" -eq 1 ] && echo "enabled ($abacas_comparison, len>=$abacas_min_length, id>=$abacas_min_identity%, check_overlap=$abacas_check_overlap, max_end=$abacas_max_contig_end, gap=$abacas_gap_size)" || echo "skipped (no reference)" )"
echo "  step 4 polishing: $( [ "$correction_illumina_reads" == "yes" ] && echo "$( [ "$pilon" == "yes" ] && echo "Pilon (--fix $pilon_fix)" || echo "iCORN2 (frag=$icorn2_fragment_size, minQual=$icorn2_min_qual, maxContig=$icorn2_max_contig_size)" ), $iterations_polishing iteration(s), Bowtie2 -X $bowtie2_maxins" || echo "skipped (-C no)" )"
echo "  step 5 circlator: $( [ -n "$corrected_reads" ] && echo "regex '$seq_circularize' (Winnowmap k=$winnowmap_kmer, Circlator min_id=$circlator_min_id, min_len=$circlator_min_len)" || echo "skipped (no -c)" )"
echo "  step 6 decontam:  mode=$mode$( [[ "$mode" == "taxon" || "$mode" == "both" ]] && echo " (Kraken2 db=$kraken2_databases, conf=$kraken2_confidence, keep_unclassified=$kraken2_keep_unclassified)" )"
echo "  step 7 final QC:  $quality_assessment (BUSCO db=${busco_db:-auto}, predictor=$busco_predictor, telomere_window=${telomere_window}bp, MultiQC + Sphinx final_report.html)"
echo "  AI insights:      $( [ -n "$LLM_ENDPOINT" ] && echo "enabled (model=${LLM_MODEL:-default}, tasks=$ai_insights; endpoint & key redacted)" || echo "disabled (no llm_endpoint)" )"
echo "  resources:        $threads threads, block_size=$block_size, java_memory=$java_memory, low_memory=$low_memory, low_space=$low_space"

echo ""
if [ "$dry_errors" -gt 0 ]; then
	echo -e "\033[1;31mDry run finished with $dry_errors error(s) and $dry_warnings warning(s). Fix the errors above before running.\033[0m\n"
	exit 1
fi
echo -e "\033[1;32mDry run passed with 0 errors and $dry_warnings warning(s). Set dry_run: \"no\" (or omit -dry) to execute.\033[0m\n"
exit 0
