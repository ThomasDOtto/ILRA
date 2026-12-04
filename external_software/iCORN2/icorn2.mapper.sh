#!/bin/bash
### Modified by José Luis Ruiz for ILRA v2.0

genome=$1
kmer=$2
stepsize=$3
readRoot=$4; export readRoot
resultname=$5
insertSize=$6
cores=$7
tmp=$$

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
	output_folder=/dev/shm
	echo -e "\nlow_space mode enabled for iCORN2: mapping intermediates placed in /dev/shm..."
else
	output_folder=$PWD
fi

if [ "$low_mem_mode" == "yes" ] && [ "$cores" -gt 1 ]; then
	cores=$((cores / 2))
	echo -e "\nlow_memory mode enabled for iCORN2: using $cores cores for Bowtie2 and MarkDuplicatesSpark..."
fi
half_cores=$(( cores > 1 ? cores / 2 : 1 ))

samtools faidx "$genome"
mkdir -p "$output_folder/$resultname" "$resultname"

### Executing Bowtie2
bt2_extra_str="${BOWTIE2_EXTRA_ARGS:---very-sensitive -N 1 -L 31 --rdg 5,2}"
read -r -a bt2_extra <<< "$bt2_extra_str"
echo -e "\nCalling Bowtie2 (-X $insertSize ${bt2_extra[*]})..."
bowtie2-build --threads "$cores" "$genome" "$output_folder/$genome" &> "$resultname/bowtiebuild.log_out.txt"
bowtie2 -t -x "$output_folder/$genome" -p "$cores" -X "$insertSize" --rg-id "$readRoot" --rg "SM:1" "${bt2_extra[@]}" \
	-1 "${readRoot}_1.fastq.gz" -2 "${readRoot}_2.fastq.gz" 2> "$resultname/bowtie2_align.log_out.txt" \
	| samtools view -@ "$cores" -f 0x2 -u -t "$genome.fai" - \
	| samtools sort -@ "$half_cores" -n -l "${ICORN2_COMPRESSION_LEVEL:-6}" -m 4G -o "$output_folder/$resultname/out.bam" -
rm -f "$output_folder/$genome".*
cat "$resultname/bowtie2_align.log_out.txt"
echo -e "\nBowtie2 DONE"

### Executing MarkDuplicatesSpark (GATK <=4.3 requires OpenJDK 8; GATK >=4.4 uses Java 17 from conda)
echo -e "\nCalling MarkDuplicatesSpark (GATK)..."
if [ -x "$ICORN2_HOME/gatk" ]; then
	GATK_BIN="$ICORN2_HOME/gatk"
else
	GATK_BIN="gatk"
fi
_need_java8=0
if [[ "${GATK_LOCAL_JAR:-}" == *gatk-package-4.[0-3]* ]] || [[ "$(readlink -f "$(command -v "$GATK_BIN" 2>/dev/null || true)" 2>/dev/null)" == *gatk4-4.[0-3]* ]]; then
	_need_java8=1
fi
if [ "$_need_java8" -eq 1 ]; then
	for j8 in "${ICORN2_JAVA8_HOME:-}" "$ICORN2_HOME/jdk8u302-b08" "/opt/jdk8"; do
		if [ -n "$j8" ] && [ -x "$j8/bin/java" ]; then
			PATH="$j8/bin:$PATH"
			export JAVA_HOME="$j8"
			break
		fi
	done
fi
"$GATK_BIN" MarkDuplicatesSpark -I "$output_folder/$resultname/out.bam" -O "$output_folder/$resultname/out.sorted.markdup.bam" \
	-VS SILENT -OBI true --create-output-bam-splitting-index false --tmp-dir "$TMPDIR" \
	--spark-master "local[$half_cores]" &> "$resultname/MarkDuplicatesSpark_log.out.txt"

return_markdup=$?
export return_markdup
if [ "$return_markdup" != "0" ] ; then
	echo -e "\nSorry, MarkDuplicatesSpark failed (exit $return_markdup). Check $resultname/MarkDuplicatesSpark_log.out.txt\n"
	exit 1
else
	if [ -f "$output_folder/$resultname/out.sorted.markdup.bai" ] && [ ! -f "$output_folder/$resultname/out.sorted.markdup.bam.bai" ]; then
		ln -sf out.sorted.markdup.bai "$output_folder/$resultname/out.sorted.markdup.bam.bai"
	elif [ ! -f "$output_folder/$resultname/out.sorted.markdup.bam.bai" ]; then
		samtools index -@ "$cores" "$output_folder/$resultname/out.sorted.markdup.bam"
	fi
	rm -f "$output_folder/$resultname/out.bam"
	rm -rf "${TMPDIR:?}"/*
fi
echo -e "\nMarkDuplicates DONE"
