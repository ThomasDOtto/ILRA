#!/bin/bash
# Check step-specific software dependencies in PATH (ILRA v2.0 — modern BLAST+, bwa-mem3/bowtie2, k2/kraken2)

case "${1:-$debug}" in
	step1)
		for _t in ILRA.removesmalls.pl assembly-stats makeblastdb Rscript; do
			command -v "$_t" >/dev/null 2>&1 || { echo >&2 "Error: '$_t' required for Step 1 is not in PATH. Aborting..."; exit 1; }
		done ;;
	step2|step2a)
		if [ "${step2a_engine:-auto}" == "minimap2" ]; then
			command -v minimap2 >/dev/null 2>&1 || { echo >&2 "Error: 'minimap2' required for Step 2a (-S2e minimap2) is not in PATH. Aborting..."; exit 1; }
		else
			for _t in makeblastdb blastn; do
				command -v "$_t" >/dev/null 2>&1 || { echo >&2 "Error: '$_t' required for Step 2a is not in PATH. Aborting..."; exit 1; }
			done
		fi ;;
	step2b)
		for _t in samtools bedtools; do
			command -v "$_t" >/dev/null 2>&1 || { echo >&2 "Error: '$_t' required for Step 2b is not in PATH. Aborting..."; exit 1; }
		done
		if [ "${perform_correction:-yes}" == "yes" ]; then
			if ! command -v bwa-mem3 >/dev/null 2>&1 && ! command -v bwa-mem2 >/dev/null 2>&1 && ! command -v bwa >/dev/null 2>&1 && ! command -v bowtie2 >/dev/null 2>&1; then
				echo >&2 "Error: no Step 2b short-read aligner ('bwa-mem3', 'bwa-mem2', 'bwa', or 'bowtie2') found in PATH. Aborting..."
				exit 1
			fi
		fi ;;
	step3)
		if [ "${doAbacas2:-0}" -eq 1 ]; then
			for _t in abacas2.nonparallel.sh nucmer delta-filter show-coords fastaq; do
				command -v "$_t" >/dev/null 2>&1 || { echo >&2 "Error: '$_t' required for Step 3 ABACAS2 is not in PATH. Aborting..."; exit 1; }
			done
			if [ "${abacas2_blast:-1}" -eq 1 ]; then
				for _t in makeblastdb blastn; do
					command -v "$_t" >/dev/null 2>&1 || { echo >&2 "Error: '$_t' required for Step 3 ABACAS2 BLAST mode (-Ab 1) is not in PATH. Aborting..."; exit 1; }
				done
			fi
		fi ;;
	step4|step4i)
		if [ "${perform_correction:-yes}" == "yes" ]; then
			command -v samtools >/dev/null 2>&1 || { echo >&2 "Error: 'samtools' required for Step 4 is not in PATH. Aborting..."; exit 1; }
			if [ "${polisher_engine:-icorn2}" == "polypolish" ]; then
				command -v polypolish >/dev/null 2>&1 || { echo >&2 "Error: 'polypolish' required for Step 4 (-Pe polypolish) is not in PATH. Aborting..."; exit 1; }
			elif [ "${polisher_engine:-icorn2}" == "pilon" ] || [ "${pilon:-no}" == "yes" ]; then
				command -v bowtie2 >/dev/null 2>&1 || { echo >&2 "Error: 'bowtie2' required for Step 4 (-p yes) is not in PATH. Aborting..."; exit 1; }
				command -v java >/dev/null 2>&1 || { echo >&2 "Error: 'java' required for Step 4 (-p yes) is not in PATH. Aborting..."; exit 1; }
				command -v pilon >/dev/null 2>&1 || { echo >&2 "Error: 'pilon' required for Step 4 (-p yes) is not in PATH. Aborting..."; exit 1; }
			else
				command -v icorn2.serial_bowtie2.sh >/dev/null 2>&1 || { echo >&2 "Error: 'icorn2.serial_bowtie2.sh' is not in PATH. Aborting..."; exit 1; }
				if [ "${POLISHER_CALLER:-gatk}" == "bcftools" ]; then
					command -v bcftools >/dev/null 2>&1 || { echo >&2 "Error: 'bcftools' required for Step 4 (-Pc bcftools) is not in PATH. Aborting..."; exit 1; }
				else
					command -v java >/dev/null 2>&1 || { echo >&2 "Error: 'java' required for Step 4 (-Pc gatk) is not in PATH. Aborting..."; exit 1; }
				fi
			fi
		fi ;;
	step5)
		if [ -n "${correctedReads:-}" ]; then
			for _t in winnowmap meryl circlator samtools; do
				command -v "$_t" >/dev/null 2>&1 || { echo >&2 "Error: '$_t' required for Step 5 Circlator is not in PATH. Aborting..."; exit 1; }
			done
			if [ "${step5_bait_organelles:-yes}" == "yes" ]; then
				for _t in seqtk pigz; do
					command -v "$_t" >/dev/null 2>&1 || { echo >&2 "Error: '$_t' required for Step 5 (-S5b yes) is not in PATH. Aborting..."; exit 1; }
				done
			fi
		fi ;;
	step6)
		if [[ "${mode:-light}" == "taxon" || "${mode:-light}" == "both" ]]; then
			if ! command -v k2 >/dev/null 2>&1 && ! command -v kraken2 >/dev/null 2>&1; then
				echo >&2 "Error: neither 'k2' nor 'kraken2' required for Step 6 taxonomic decontamination is in PATH. Aborting..."
				exit 1
			fi
			for _t in rcf taxonkit extract_kraken_reads.py; do
				command -v "$_t" >/dev/null 2>&1 || { echo >&2 "Error: '$_t' required for Step 6 Kraken2 mode is not in PATH. Aborting..."; exit 1; }
			done
		fi
		if [[ "${mode:-light}" == "blast" || "${mode:-light}" == "both" ]]; then
			for _t in blastn blastdbcmd makeblastdb vecscreen VSlistTo1HitPerLine.sh bedtools; do
				command -v "$_t" >/dev/null 2>&1 || { echo >&2 "Error: '$_t' required for Step 6 BLAST FCS mode is not in PATH. Aborting..."; exit 1; }
			done
		fi ;;
	step7)
		for _t in assembly-stats gtool.py pigz quast.py busco asm2stats.pl asm2stats.minmaxgc.pl; do
			command -v "$_t" >/dev/null 2>&1 || { echo >&2 "Error: '$_t' required for Step 7 is not in PATH. Aborting..."; exit 1; }
		done ;;
esac
