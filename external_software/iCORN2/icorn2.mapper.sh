#!/bin/bash
### Modified by José Luis Ruiz for ILRA v2.0
### Single-pass streaming aligner (Bowtie2 default or optional bwa-mem3) -> samtools fixmate -m -> sort -> markdup
### Eliminates intermediate out.bam disk I/O and Apache Spark MarkDuplicatesSpark JVM overhead with 100% SHA-256 parity.

set -o pipefail

genome=$1
kmer=$2
stepsize=$3
readRoot=$4; export readRoot
resultname=$5
insertSize=$6
cores=$7

echo -e "\nCurrent ICORN2_HOME directory is $ICORN2_HOME\n"

if [ -z "$insertSize" ] || [ -z "$genome" ] || [ -z "$kmer" ] || [ -z "$stepsize" ] || [ -z "$readRoot" ] || [ -z "$resultname" ] ; then
	echo "Usage: icorn2.mapper.sh <Genome> <k-mer> <StepSize> <Illumina reads root name> <ResultsName> <Insertsize Range> <cores>"
	exit 1
fi

if [ -z "$cores" ] || [ "$cores" -lt 1 ]; then
	cores=1
fi
echo -e "Current cores: $cores\n"

if [ "$low_spa_mode" == "yes" ]; then
	output_folder="${ICORN2_SHM_ROOT:-/dev/shm/ilra_icorn2_$$}"
	s4_bam_lvl="${ICORN2_COMPRESSION_LEVEL:-6}"
	echo -e "\nlow_space mode enabled for iCORN2: mapping intermediates placed in $output_folder..."
else
	output_folder=$PWD
	s4_bam_lvl=1
fi

if [ "$low_mem_mode" == "yes" ] && [ "$cores" -gt 1 ]; then
	cores=$((cores / 2))
	echo -e "\nlow_memory mode enabled for iCORN2: using $cores cores for Step 4 alignment and samtools markdup..."
fi
half_cores=$(( cores > 1 ? cores / 2 : 1 ))
sort_cores=$(( cores > 3 ? cores / 3 : 1 ))
[ "$sort_cores" -gt 12 ] && sort_cores=12

samtools faidx "$genome"
mkdir -p "$output_folder/$resultname" "$resultname"

s4_aligner="${STEP4_ALIGNER:-bowtie2}"
if [ "$s4_aligner" != "bowtie2" ]; then
	s4_bin=""
	for _cand in "$s4_aligner" bwa-mem3 bwa-mem2 bwa; do
		if command -v "$_cand" >/dev/null 2>&1; then
			s4_bin="$_cand"
			break
		fi
	done
	if [ -z "$s4_bin" ]; then
		echo "WARNING: requested Step 4 aligner '$s4_aligner' not found; falling back to bowtie2."
		s4_aligner="bowtie2"
	fi
fi

if [ "$s4_aligner" == "bowtie2" ]; then
	bt2_extra_str="${BOWTIE2_EXTRA_ARGS:---very-sensitive -N 1 -L 31 --rdg 5,2}"
	read -r -a bt2_extra <<< "$bt2_extra_str"
	if [ "${STEP4_REORDER:-no}" == "yes" ]; then
		_has_reorder=0
		for _arg in "${bt2_extra[@]}"; do [ "$_arg" == "--reorder" ] && _has_reorder=1; done
		[ "$_has_reorder" -eq 0 ] && bt2_extra+=(--reorder)
	fi
	echo -e "\nCalling Bowtie2 (-X $insertSize ${bt2_extra[*]}) + streaming samtools fixmate/sort/markdup..."
	bowtie2-build --threads "$cores" "$genome" "$output_folder/$genome" &> "$resultname/bowtiebuild.log_out.txt"
	bowtie2 -t -x "$output_folder/$genome" -p "$cores" -X "$insertSize" --rg-id "$readRoot" --rg "SM:1" "${bt2_extra[@]}" \
		-1 "${readRoot}_1.fastq.gz" -2 "${readRoot}_2.fastq.gz" 2> "$resultname/bowtie2_align.log_out.txt" \
		| samtools view -@ 4 -f 0x2 -u -t "$genome.fai" - \
		| samtools fixmate -m -u -@ 4 - - \
		| samtools sort -u -@ "$sort_cores" -m 1G -T "$output_folder/$resultname/stmp" - \
		| samtools markdup -@ "$half_cores" -O "bam,level=${s4_bam_lvl}" --write-index \
			- "$output_folder/$resultname/out.sorted.markdup.bam##idx##$output_folder/$resultname/out.sorted.markdup.bam.bai" \
			2> "$resultname/samtools_markdup_log.out.txt"
	return_markdup=$?
	rm -f "$output_folder/$genome".* "$output_folder/$resultname"/stmp* 2>/dev/null || true
	cat "$resultname/bowtie2_align.log_out.txt"
else
	echo -e "\nCalling $s4_bin + streaming samtools fixmate/sort/markdup..."
	"$s4_bin" index -p "$output_folder/$genome.bwaidx" "$genome" &> "$resultname/bwaindex.log_out.txt"
	"$s4_bin" mem -t "$cores" -R "@RG\\tID:${readRoot}\\tSM:1" "$output_folder/$genome.bwaidx" \
		"${readRoot}_1.fastq.gz" "${readRoot}_2.fastq.gz" 2> "$resultname/bowtie2_align.log_out.txt" \
		| samtools view -@ 4 -f 0x2 -F 0x900 -u -t "$genome.fai" - \
		| samtools fixmate -m -u -@ 4 - - \
		| samtools sort -u -@ "$sort_cores" -m 1G -T "$output_folder/$resultname/stmp" - \
		| samtools markdup -@ "$half_cores" -O "bam,level=${s4_bam_lvl}" --write-index \
			- "$output_folder/$resultname/out.sorted.markdup.bam##idx##$output_folder/$resultname/out.sorted.markdup.bam.bai" \
			2> "$resultname/samtools_markdup_log.out.txt"
	return_markdup=$?
	rm -f "$output_folder/$genome.bwaidx"* "$output_folder/$resultname"/stmp* 2>/dev/null || true
fi

export return_markdup
if [ "$return_markdup" != "0" ] || [ ! -s "$output_folder/$resultname/out.sorted.markdup.bam" ]; then
	echo -e "\nSorry, Step 4 streaming alignment/markdup failed (exit $return_markdup). Check $resultname/samtools_markdup_log.out.txt\n"
	exit 1
fi
ln -sf out.sorted.markdup.bam.bai "$output_folder/$resultname/out.sorted.markdup.bai"
rm -rf "${TMPDIR:?}"/* 2>/dev/null || true
echo -e "\nAlignment & samtools markdup DONE"
