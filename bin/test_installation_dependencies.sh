#!/bin/bash
# Check step-specific software dependencies in PATH

case "${1:-$debug}" in
	step1)
		for _t in ILRA.removesmalls.pl assembly-stats formatdb Rscript; do
			command -v "$_t" >/dev/null 2>&1 || { echo >&2 "Error: '$_t' required for Step 1 is not in PATH. Aborting..."; exit 1; }
		done ;;
	step2|step2a|step2b)
		for _t in formatdb megablast parallel samtools bedtools; do
			command -v "$_t" >/dev/null 2>&1 || { echo >&2 "Error: '$_t' required for Step 2 is not in PATH. Aborting..."; exit 1; }
		done
		if [ "${perform_correction:-yes}" == "yes" ]; then
			command -v smalt >/dev/null 2>&1 || { echo >&2 "Error: 'smalt' required for Step 2b is not in PATH. Aborting..."; exit 1; }
		fi ;;
	step3)
		if [ "${doAbacas2:-0}" -eq 1 ]; then
			for _t in abacas2.nonparallel.sh nucmer delta-filter show-coords fastaq; do
				command -v "$_t" >/dev/null 2>&1 || { echo >&2 "Error: '$_t' required for Step 3 ABACAS2 is not in PATH. Aborting..."; exit 1; }
			done
		fi ;;
	step4|step4i)
		if [ "${perform_correction:-yes}" == "yes" ]; then
			for _t in bowtie2 samtools java; do
				command -v "$_t" >/dev/null 2>&1 || { echo >&2 "Error: '$_t' required for Step 4 is not in PATH. Aborting..."; exit 1; }
			done
			if [ "${pilon:-no}" == "yes" ]; then
				command -v pilon >/dev/null 2>&1 || { echo >&2 "Error: 'pilon' required for Step 4 (-p yes) is not in PATH. Aborting..."; exit 1; }
			else
				command -v icorn2.serial_bowtie2.sh >/dev/null 2>&1 || { echo >&2 "Error: 'icorn2.serial_bowtie2.sh' is not in PATH. Aborting..."; exit 1; }
			fi
		fi ;;
	step5)
		if [ -n "${correctedReads:-}" ]; then
			for _t in winnowmap meryl circlator samtools; do
				command -v "$_t" >/dev/null 2>&1 || { echo >&2 "Error: '$_t' required for Step 5 Circlator is not in PATH. Aborting..."; exit 1; }
			done
		fi ;;
	step6)
		if [[ "${mode:-light}" == "taxon" || "${mode:-light}" == "both" ]]; then
			for _t in kraken2 rcf taxonkit extract_kraken_reads.py; do
				command -v "$_t" >/dev/null 2>&1 || { echo >&2 "Error: '$_t' required for Step 6 Kraken2 mode is not in PATH. Aborting..."; exit 1; }
			done
		fi
		if [[ "${mode:-light}" == "blast" || "${mode:-light}" == "both" ]]; then
			for _t in blastn blastdbcmd vecscreen VSlistTo1HitPerLine.sh bedtools; do
				command -v "$_t" >/dev/null 2>&1 || { echo >&2 "Error: '$_t' required for Step 6 BLAST FCS mode is not in PATH. Aborting..."; exit 1; }
			done
		fi ;;
	step7)
		for _t in assembly-stats gtool.py pigz quast.py busco asm2stats.pl asm2stats.minmaxgc.pl; do
			command -v "$_t" >/dev/null 2>&1 || { echo >&2 "Error: '$_t' required for Step 7 is not in PATH. Aborting..."; exit 1; }
		done ;;
esac
