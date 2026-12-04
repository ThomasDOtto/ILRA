#!/bin/bash
### Modified by José Luis Ruiz for ILRA v2.0

genome=$1
cores=$2
readRoot=$3
fragmentSize=$4
outname=$5
iternum=$6

if [ "$low_spa_mode" == "yes" ]; then
	output_folder=/dev/shm/ICORN2_$iternum
else
	output_folder=$PWD
fi

[ -z "$cores" ] || [ "$cores" -lt 1 ] && cores=1
java_memory_num=${java_memory%[gGmM]}
[ -z "$java_memory_num" ] && java_memory_num=16

if [ -n "$length_arr" ] && [ "$length_arr" -gt 0 ]; then
	denom=$length_arr
	[ -n "$parallel_block_size" ] && [ "$parallel_block_size" -lt "$denom" ] && denom=$parallel_block_size
	xmx_part=$(echo "scale=0; $java_memory_num / ($denom * 5 / 4)" | bc 2>/dev/null || echo 4)
else
	echo "Sequences not found, exiting... please check manually"
	exit 1
fi
[ -z "$xmx_part" ] || [ "$xmx_part" -lt 1 ] && xmx_part=1
xms_part=$(( xmx_part < 5 ? 1 : 5 ))
java_memory_reorder_sam="${xmx_part}g"

echo -e "\nReadjusting java memory options for ReorderSam: -Xms${xms_part}g -Xmx$java_memory_reorder_sam\n"
export _JAVA_OPTIONS="-Xms${xms_part}g -Xmx$java_memory_reorder_sam"

if [ -f "$ICORN2_HOME/picard.jar" ]; then
	java -XX:-UseParallelGC -XX:ParallelGCThreads="$cores" -Djava.io.tmpdir="$TMPDIR" -jar "$ICORN2_HOME/picard.jar" \
		ReorderSam -INPUT "$output_folder/out.sorted.markdup.bam" -OUTPUT "$output_folder/$genome.bam" \
		-SEQUENCE_DICTIONARY "${genome%.*}.dict" -REFERENCE_SEQUENCE "$genome" -S true -VERBOSITY WARNING \
		-COMPRESSION_LEVEL "${ICORN2_COMPRESSION_LEVEL:-6}" -CREATE_INDEX true -TMP_DIR "$TMPDIR"
elif [ -n "${PICARD_JAR:-}" ] && [ -f "$PICARD_JAR" ]; then
	java -XX:-UseParallelGC -XX:ParallelGCThreads="$cores" -Djava.io.tmpdir="$TMPDIR" -jar "$PICARD_JAR" \
		ReorderSam -INPUT "$output_folder/out.sorted.markdup.bam" -OUTPUT "$output_folder/$genome.bam" \
		-SEQUENCE_DICTIONARY "${genome%.*}.dict" -REFERENCE_SEQUENCE "$genome" -S true -VERBOSITY WARNING \
		-COMPRESSION_LEVEL "${ICORN2_COMPRESSION_LEVEL:-6}" -CREATE_INDEX true -TMP_DIR "$TMPDIR"
else
	picard -XX:-UseParallelGC -XX:ParallelGCThreads="$cores" -Djava.io.tmpdir="$TMPDIR" \
		ReorderSam -INPUT "$output_folder/out.sorted.markdup.bam" -OUTPUT "$output_folder/$genome.bam" \
		-SEQUENCE_DICTIONARY "${genome%.*}.dict" -REFERENCE_SEQUENCE "$genome" -S true -VERBOSITY WARNING \
		-COMPRESSION_LEVEL "${ICORN2_COMPRESSION_LEVEL:-6}" -CREATE_INDEX true -TMP_DIR "$TMPDIR"
fi

xms_full=$(( java_memory_num < 5 ? 1 : 5 ))
export _JAVA_OPTIONS="-Xms${xms_full}g -Xmx$java_memory"

aln="$output_folder/$genome.bam"
cores=$((cores * 2))
genome_size=$(stat --printf="%s" "$genome")
maxsize=${maxsize:-${ICORN2_MAX_CONTIG_SIZE:-60000000}}

JAVA7_BIN=""
for j7 in "${ICORN2_JAVA7:-}" "$ICORN2_HOME/jdk1.7.0_80/bin/java" "/opt/jdk7/bin/java"; do
	if [ -n "$j7" ] && [ -x "$j7" ]; then
		JAVA7_BIN="$j7"
		break
	fi
done
[ -z "$JAVA7_BIN" ] && JAVA7_BIN="java"

if (( genome_size <= maxsize )); then
	echo -e "\n\nCorrecting $genome with iCORN2...\n\n"
	mkdir -p "$genome.out"
	echo -e "\nCalling the SNP caller... $genome\n"
	"$JAVA7_BIN" -XX:-UseParallelGC -XX:ParallelGCThreads="$cores" -Djava.io.tmpdir="$TMPDIR" -jar "$ICORN2_HOME/GenomeAnalysisTK.jar" -T RealignerTargetCreator -I "$aln" -o "$genome.out/gatk_variants.realign.${genome%.*}.intervals" -R "$genome" -nt "$cores" &> "$genome.out/gatk.1.${genome%.*}.log_out.txt"
	"$JAVA7_BIN" -XX:-UseParallelGC -XX:ParallelGCThreads="$cores" -Djava.io.tmpdir="$TMPDIR" -jar "$ICORN2_HOME/GenomeAnalysisTK.jar" -T IndelRealigner -I "$aln" -o "$output_folder/$genome.out/gatk.realigned.${genome%.*}.bam" -targetIntervals "$genome.out/gatk_variants.realign.${genome%.*}.intervals" -R "$genome" &> "$genome.out/gatk.2.${genome%.*}.log_out.txt"
	"$JAVA7_BIN" -XX:-UseParallelGC -XX:ParallelGCThreads="$cores" -Djava.io.tmpdir="$TMPDIR" -jar "$ICORN2_HOME/GenomeAnalysisTK.jar" -T UnifiedGenotyper -I "$output_folder/$genome.out/gatk.realigned.${genome%.*}.bam" -pnrm POOL -o "$genome.out/gatk_variants.variants.${genome%.*}.vcf" -ploidy 1 -glm POOLBOTH -R "$genome" -nt "$cores" &> "$genome.out/gatk.3.${genome%.*}.log_out.txt"
	rm -f "$output_folder/$genome.out/gatk.realigned.${genome%.*}.bam" "$output_folder/$genome.out/gatk.realigned.${genome%.*}.bai" "$aln" "${aln%.*}.bai"
	echo -e "\nSNP caller DONE... $genome\n"

	echo -e "\nCalling icorn2.correct.sh... $genome\n"
	"$ICORN2_HOME/icorn2.correct.sh" "$genome" "$genome.out" "$readRoot" "$fragmentSize" "$outname" "${ICORN2_MIN_QUAL:-60}" &> "../out.ICORN2.CORRECT.${genome%.*}.$iternum.o"
	return=$?
	echo -e "\nicorn2.correct.sh DONE... $genome\n"
	if [ "$return" != "0" ] ; then
		echo "See errors of the iCORN2 correction script $ICORN2_HOME/icorn2.correct.sh"
		exit 1
	fi
else
	echo -e "\n\nCorrecting $genome with Pilon (exceeds maxsize=$maxsize)...\n\n"
	if [ -n "$length_arr" ] && [ "$length_arr" -gt 0 ]; then
		xmx_pil=$(( java_memory_num / length_arr ))
		[ "$xmx_pil" -lt 1 ] && xmx_pil=1
		xms_pil=$(( xmx_pil < 5 ? 1 : 5 ))
		export _JAVA_OPTIONS="-Xms${xms_pil}g -Xmx${xmx_pil}g"
	fi
	pilon --genome "$genome" --frags "$aln" --threads "$cores" --output "${genome}_pilon.fa.$(( iternum + 1 )).tmp" --fix "${PILON_FIX:-bases}" --outdir "$PWD" &>> "${genome}_pilon_log_out.txt"
	rm -f "$aln" "${aln%.*}.bai"
fi
export _JAVA_OPTIONS="-Xms${xms_full}g -Xmx$java_memory"

echo -e "\nITERATION $iternum - FRAGMENT $genome: DONE"
