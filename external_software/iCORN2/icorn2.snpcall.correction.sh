#!/bin/bash
### Modified by José Luis Ruiz for ILRA v2.0

genome=$1
cores=$2
readRoot=$3
fragmentSize=$4
outname=$5
iternum=$6

if [ "$low_spa_mode" == "yes" ]; then
	output_folder="${ICORN2_SHM_ROOT:-/dev/shm/ilra_icorn2_$$}/ICORN2_$iternum"
	chunk_bam_lvl="${ICORN2_COMPRESSION_LEVEL:-6}"
else
	output_folder=$PWD
	chunk_bam_lvl=1
fi

[ -z "$cores" ] || [ "$cores" -lt 1 ] && cores=1
java_memory_num=${java_memory%[gGmM]}
java_memory_unit=${java_memory: -1}
[ -z "$java_memory_num" ] && java_memory_num=16 && java_memory_unit="g"
if [[ "$java_memory_unit" == "m" || "$java_memory_unit" == "M" ]]; then
	java_memory_mb=$java_memory_num
else
	java_memory_mb=$(( java_memory_num * 1024 ))
fi
[ "$java_memory_mb" -lt 256 ] && java_memory_mb=256 && java_memory="256m"

if [ -n "$length_arr" ] && [ "$length_arr" -gt 0 ]; then
	denom=$length_arr
	active_blocks=${eff_blocks:-${parallel_block_size:-1}}
	[ -n "$active_blocks" ] && [ "$active_blocks" -lt "$denom" ] && denom=$active_blocks
	[ "$denom" -lt 1 ] && denom=1
	xmx_part_mb=$(( java_memory_mb * 4 / (denom * 5) ))
else
	echo "Sequences not found, exiting... please check manually"
	exit 1
fi
[ -z "$xmx_part_mb" ] || [ "$xmx_part_mb" -lt 512 ] && xmx_part_mb=512
[ "$xmx_part_mb" -gt "$java_memory_mb" ] && xmx_part_mb=$java_memory_mb
xms_part_mb=$(( xmx_part_mb / 4 ))
[ "$xms_part_mb" -gt 2048 ] && xms_part_mb=2048
[ "$xms_part_mb" -lt 128 ] && xms_part_mb=128
[ "$xms_part_mb" -gt "$xmx_part_mb" ] && xms_part_mb=$xmx_part_mb
java_memory_reorder_sam="${xmx_part_mb}m"

echo -e "\nExtracting indexed BAM slice for $genome via multithreaded samtools (replaces full-BAM Picard ReorderSam scan)...\n"
mapfile -t _target_ctgs < <(cut -f1 "$genome.fai")
{
	samtools view -H "$output_folder/out.sorted.markdup.bam" | awk -v fai="$genome.fai" '
		BEGIN {
			while ((getline line < fai) > 0) {
				split(line, f, "\t")
				if (f[1] != "") keep[f[1]] = 1
			}
			close(fai)
		}
		/^@SQ/ {
			for (i = 2; i <= NF; i++) {
				if ($i ~ /^SN:/) {
					sn = substr($i, 4)
					if (sn in keep) print $0
					break
				}
			}
			next
		}
		{ print $0 }
	'
	samtools view -@ "$cores" "$output_folder/out.sorted.markdup.bam" "${_target_ctgs[@]}"
} | samtools view -@ "$cores" -O "bam,level=${chunk_bam_lvl}" --write-index \
	-o "$output_folder/$genome.bam##idx##$output_folder/$genome.bam.bai" -
ln -sf "$genome.bam.bai" "$output_folder/${genome%.*}.bai"
ln -sf "$genome.bam.bai" "$output_folder/${genome}.bai"

# Cap per-worker JVM heap so $parallel_block_size concurrent GATK/Pilon JVMs stay within $java_memory and Xms <= Xmx always holds
export _JAVA_OPTIONS="-Xms${xms_part_mb}m -Xmx${xmx_part_mb}m"

aln="$output_folder/$genome.bam"
# Avoid CPU oversubscription when eff_blocks already saturates cores/2 (keep >=2 threads for GATK -nt when cores allow)
if [ "${eff_blocks:-1}" -le "${parallel_block_size:-5}" ]; then
	cores=$((cores * 2))
elif [ "$cores" -lt 2 ]; then
	cores=2
fi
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

polisher_caller=${POLISHER_CALLER:-gatk}

if (( genome_size <= maxsize )); then
	echo -e "\n\nCorrecting $genome with iCORN2 (caller=$polisher_caller)...\n\n"
	mkdir -p "$genome.out" "$output_folder/$genome.out"
	if [ "$polisher_caller" == "bcftools" ]; then
		echo -e "\nCalling C/htslib haploid variant caller (bcftools --ploidy 1)... $genome\n"
		bcftools mpileup --threads "$cores" -d 250 -q 20 -Q 20 -Ou -f "$genome" "$aln" 2> "$genome.out/bcftools.1.${genome%.*}.log_out.txt" \
			| bcftools call --threads "$cores" --ploidy 1 -mv -Ou 2> "$genome.out/bcftools.2.${genome%.*}.log_out.txt" \
			| bcftools norm --threads "$cores" -f "$genome" -m -any -Ov 2> "$genome.out/bcftools.3.${genome%.*}.log_out.txt" \
			> "$genome.out/gatk_variants.variants.${genome%.*}.vcf"
		rm -f "$aln" "$aln.bai" "${aln%.*}.bai"
		[ "$output_folder" != "$PWD" ] && rmdir "$output_folder/$genome.out" 2>/dev/null || true
		echo -e "\nbcftools haploid caller DONE... $genome\n"
	else
		echo -e "\nCalling the SNP caller (GATK)... $genome\n"
		gatk_jar_use="${ICORN2_GATK_JAR:-$ICORN2_HOME/GenomeAnalysisTK.jar}"
		[ ! -f "$gatk_jar_use" ] && gatk_jar_use="$ICORN2_HOME/GenomeAnalysisTK.jar"
		gc_thr=$(( cores > 8 ? 8 : (cores < 2 ? 2 : cores) ))
		gatk_jvm_flags=(
			-XX:+UseParallelGC -XX:ParallelGCThreads="$gc_thr" -XX:+TieredCompilation
			-Djava.io.tmpdir="$TMPDIR"
			-Dhttp.proxyHost=127.0.0.1 -Dhttp.proxyPort=1
			-Dhttps.proxyHost=127.0.0.1 -Dhttps.proxyPort=1
		)
		"$JAVA7_BIN" "${gatk_jvm_flags[@]}" -XX:TieredStopAtLevel=1 -jar "$gatk_jar_use" -T RealignerTargetCreator -I "$aln" -o "$genome.out/gatk_variants.realign.${genome%.*}.intervals" -R "$genome" -nt "$cores" &> "$genome.out/gatk.1.${genome%.*}.log_out.txt"
		"$JAVA7_BIN" "${gatk_jvm_flags[@]}" -jar "$gatk_jar_use" -T IndelRealigner --bam_compression 1 -I "$aln" -o "$output_folder/$genome.out/gatk.realigned.${genome%.*}.bam" -targetIntervals "$genome.out/gatk_variants.realign.${genome%.*}.intervals" -R "$genome" &> "$genome.out/gatk.2.${genome%.*}.log_out.txt"
		"$JAVA7_BIN" "${gatk_jvm_flags[@]}" -jar "$gatk_jar_use" -T UnifiedGenotyper -I "$output_folder/$genome.out/gatk.realigned.${genome%.*}.bam" -pnrm POOL -o "$genome.out/gatk_variants.variants.${genome%.*}.vcf" -ploidy 1 -glm POOLBOTH -R "$genome" -nt "$cores" &> "$genome.out/gatk.3.${genome%.*}.log_out.txt"
		rm -f "$output_folder/$genome.out/gatk.realigned.${genome%.*}.bam" "$output_folder/$genome.out/gatk.realigned.${genome%.*}.bai" "$aln" "$aln.bai" "${aln%.*}.bai"
		[ "$output_folder" != "$PWD" ] && rmdir "$output_folder/$genome.out" 2>/dev/null || true
		echo -e "\nSNP caller DONE... $genome\n"
	fi

	if [ "${ICORN2_CALL_ONLY:-0}" == "1" ]; then
		echo -e "\nVariant calling completed for $genome (deferred to whole-assembly SNP-o-matic pass).\n"
	else
		echo -e "\nCalling icorn2.correct.sh... $genome\n"
		SNPOMATIC_TOTAL_THREADS="$cores" "$ICORN2_HOME/icorn2.correct.sh" "$genome" "$genome.out" "$readRoot" "$fragmentSize" "$outname" "${ICORN2_MIN_QUAL:-60}" &> "../out.ICORN2.CORRECT.${genome%.*}.$iternum.o"
		return=$?
		echo -e "\nicorn2.correct.sh DONE... $genome\n"
		if [ "$return" != "0" ] ; then
			echo "See errors of the iCORN2 correction script $ICORN2_HOME/icorn2.correct.sh"
			exit 1
		fi
	fi
else
	echo -e "\n\nCorrecting $genome with Pilon (exceeds maxsize=$maxsize)...\n\n"
	xmx_pil_mb=$(( java_memory_mb / denom ))
	[ "$xmx_pil_mb" -lt 512 ] && xmx_pil_mb=512
	[ "$xmx_pil_mb" -gt "$java_memory_mb" ] && xmx_pil_mb=$java_memory_mb
	xms_pil_mb=$(( xmx_pil_mb / 4 ))
	[ "$xms_pil_mb" -gt 2048 ] && xms_pil_mb=2048
	[ "$xms_pil_mb" -lt 128 ] && xms_pil_mb=128
	export _JAVA_OPTIONS="-Xms${xms_pil_mb}m -Xmx${xmx_pil_mb}m"
	pilon --genome "$genome" --frags "$aln" --threads "$cores" --output "${genome}_pilon.fa.$(( iternum + 1 )).tmp" --fix "${PILON_FIX:-bases}" --outdir "$PWD" &>> "${genome}_pilon_log_out.txt"
	rm -f "$aln" "$aln.bai" "${aln%.*}.bai"
fi
xms_full_mb=$(( java_memory_mb / 4 ))
[ "$xms_full_mb" -gt 4096 ] && xms_full_mb=4096
[ "$xms_full_mb" -lt 128 ] && xms_full_mb=128
export _JAVA_OPTIONS="-Xms${xms_full_mb}m -Xmx$java_memory"

echo -e "\nITERATION $iternum - FRAGMENT $genome: DONE"
