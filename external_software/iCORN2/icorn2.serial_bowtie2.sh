#!/bin/bash
### Modified by José Luis Ruiz for ILRA v2.0 (native .fastq.gz snp-o-matic, 64-bit support, exposed thresholds)

readRoot=$1
fragmentSize=$2
referenceORG=$3
start=$4
end=$5
parallel_block_size=$6; export parallel_block_size
cores=$7
java_memory=$8; export java_memory
seq_parts=$9
low_mem_mode=${10}
low_spa_mode=${11}

[ -z "$cores" ] || [ "$cores" -lt 1 ] && cores=1
[ -z "$low_mem_mode" ] && low_mem_mode="no"
[ -z "$low_spa_mode" ] && low_spa_mode="no"
[ -z "$java_memory" ] && java_memory="100g"
[ -z "$seq_parts" ] && seq_parts="auto"
export seq_parts

java_memory_num=${java_memory%[gGmM]}
java_memory_unit=${java_memory: -1}
[ -z "$java_memory_num" ] && java_memory_num=16 && java_memory_unit="g"
if [[ "$java_memory_unit" == "m" || "$java_memory_unit" == "M" ]]; then
	java_memory_mb=$java_memory_num
else
	java_memory_mb=$(( java_memory_num * 1024 ))
fi
[ "$java_memory_mb" -lt 256 ] && java_memory_mb=256 && java_memory="256m"
xms_init_mb=$(( java_memory_mb / 4 ))
[ "$xms_init_mb" -gt 4096 ] && xms_init_mb=4096
[ "$xms_init_mb" -lt 128 ] && xms_init_mb=128
[ "$xms_init_mb" -gt "$java_memory_mb" ] && xms_init_mb=$java_memory_mb
export _JAVA_OPTIONS="-Xms${xms_init_mb}m -Xmx$java_memory"

echo -e "We are automatically setting ICORN2_HOME to:"
ICORN2_HOME=$( cd "$( dirname "${BASH_SOURCE[0]}" )" &> /dev/null && pwd ); export ICORN2_HOME
echo "$ICORN2_HOME"

if [ -z "$readRoot" ] || [ -z "$fragmentSize" ] || [ -z "$referenceORG" ] || [ -z "$start" ] || [ -z "$end" ] || [ -z "$parallel_block_size" ] || [ ! -f "$referenceORG" ] ; then
	echo "Usage: icorn2.serial_bowtie2.sh <Illumina reads root name> <Illumina reads fragment size> <Reference genome> <Start iter> <Stop iter> <Parallel blocks> <Cores> <Java memory> <Seq parts> <Low mem> <Low space>"
	exit 1
fi

echo -e "Current cores: $cores cores\n"

n_contigs=$(grep -c ">" "$referenceORG")
if [ "$seq_parts" == "auto" ]; then
	if [ "$n_contigs" -le 20 ]; then
		seq_parts=0
	else
		seq_parts=$(( parallel_block_size * 2 ))
		[ "$seq_parts" -lt 16 ] && seq_parts=16
		[ "$seq_parts" -gt 32 ] && seq_parts=32
		[ "$seq_parts" -gt "$n_contigs" ] && seq_parts=$n_contigs
	fi
	echo -e "Auto-tuned iCORN2 sequence batching (-P auto): n_contigs=$n_contigs -> seq_parts=$seq_parts"
	export seq_parts
fi
if [ "$parallel_block_size" -gt "$n_contigs" ]; then
	parallel_block_size=$n_contigs
fi
if [ "$seq_parts" -gt 0 ] && [ "$parallel_block_size" -gt "$seq_parts" ]; then
	parallel_block_size=$seq_parts
fi
[ "$parallel_block_size" -lt 1 ] && parallel_block_size=1

cores_split=$((cores / parallel_block_size))
if [ "$cores_split" -eq 0 ]; then
	low_mem_mode="yes"
	cores_split=1
fi

export low_mem_mode low_spa_mode

ICORN2_GATK_JAR=""
if [ -f "$ICORN2_HOME/GenomeAnalysisTK.jar" ] && [ "${POLISHER_CALLER:-gatk}" != "bcftools" ]; then
	if [ -d /dev/shm ] && [ -w /dev/shm ]; then
		ICORN2_GATK_JAR="/dev/shm/ilra_gatk_$$.jar"
		cp -f "$ICORN2_HOME/GenomeAnalysisTK.jar" "$ICORN2_GATK_JAR" 2>/dev/null || ICORN2_GATK_JAR=""
	fi
fi
if [ "$low_spa_mode" == "no" ]; then
	unset ICORN2_SHM_ROOT
	tmp_dir="$PWD/tmp_dir"
	trap 'rm -rf "$tmp_dir" ${ICORN2_GATK_JAR:+"$ICORN2_GATK_JAR"} 2>/dev/null || true' EXIT INT TERM
else
	ICORN2_SHM_ROOT="/dev/shm/ilra_icorn2_$$"
	export ICORN2_SHM_ROOT
	tmp_dir="$ICORN2_SHM_ROOT/tmp_dir"
	trap 'rm -rf "$tmp_dir" "$ICORN2_SHM_ROOT" ${ICORN2_GATK_JAR:+"$ICORN2_GATK_JAR"} 2>/dev/null || true' EXIT INT TERM
fi
export ICORN2_GATK_JAR
mkdir -p "$tmp_dir"; export TMPDIR="$tmp_dir"

if [ -x "$ICORN2_HOME/fasta-splitter" ]; then
	FASTA_SPLITTER="$ICORN2_HOME/fasta-splitter"
else
	FASTA_SPLITTER="fasta-splitter"
fi

run_picard_dict() {
	local ref_prefix=$1
	if samtools dict -o "${ref_prefix}.dict" "${ref_prefix}.fa" 2>/dev/null; then
		return 0
	elif [ -f "$ICORN2_HOME/picard.jar" ]; then
		java -XX:+UseParallelGC -XX:ParallelGCThreads=2 -jar "$ICORN2_HOME/picard.jar" CreateSequenceDictionary -R "${ref_prefix}.fa" -O "${ref_prefix}.dict" -TMP_DIR "$TMPDIR"
	elif [ -n "${PICARD_JAR:-}" ] && [ -f "$PICARD_JAR" ]; then
		java -XX:+UseParallelGC -XX:ParallelGCThreads=2 -jar "$PICARD_JAR" CreateSequenceDictionary -R "${ref_prefix}.fa" -O "${ref_prefix}.dict" -TMP_DIR "$TMPDIR"
	else
		picard CreateSequenceDictionary -R "${ref_prefix}.fa" -O "${ref_prefix}.dict" -TMP_DIR "$TMPDIR"
	fi
}
export -f run_picard_dict

refRoot=$(basename "$referenceORG")
if [ ! -f "ICORN2.$refRoot.$start" ]; then
	perl -e 'while(<STDIN>) {if (/>(\S+)/){ chomp; s/\|/_/g; s/\./_/g; print "$_\n";} else {print}}' < "$referenceORG" \
		| awk '{if(NR==1) {print $0} else {if($0 ~ /^>/) {print "\n"$0} else {printf $0}}}' > "ICORN2.$refRoot.$start"
fi

bt2_maxins=${BOWTIE2_MAXINS:-1200}
maxsize=${ICORN2_MAX_CONTIG_SIZE:-60000000}; export maxsize

readRootOriginal=$readRoot
for ((i=start; i<=end; i++)); do
	readRoot=$readRootOriginal
	echo -e "\n\n\n#### ITERATION ++++ $i"
	if [ -f "ICORN2.$refRoot.$((i+1))" ]; then
		echo "Skipping iteration $i, which apparently was already done"
		continue
	fi
	time1=$(date +%s)

	# Whole-assembly convergence fast-path (-Icf whole|yes): if round i-1 accepted 0 edits across all contigs,
	# ICORN2.$refRoot.$i is byte-identical to ICORN2.$refRoot.$((i-1)), so deterministic remapping cannot change any base.
	if [ "$i" -gt "$start" ] && [[ "${ICORN2_SKIP_CONVERGED:-whole}" == "whole" || "${ICORN2_SKIP_CONVERGED:-whole}" == "yes" || "${ICORN2_SKIP_CONVERGED:-whole}" == "chunk" ]] \
		&& [ -s "ICORN2.$refRoot.$((i-1))" ] && [ -s "ICORN2.$refRoot.$i" ] \
		&& cmp -s "ICORN2.$refRoot.$((i-1))" "ICORN2.$refRoot.$i"; then
		mkdir -p "ICORN2_$i"
		cp -f "ICORN2.$refRoot.$i" "ICORN2.$refRoot.$((i+1))"
		mapfile -t _all_ctgs < <(grep "^>" "ICORN2.$refRoot.$i" | sed 's/^>//; s/[[:space:]].*//' | sort)
		{
			for _cat in SNP INS DEL HETERO Rej.SNP Rej.INS Rej.DEL; do
				echo "$_cat"
				for _c in "${_all_ctgs[@]}"; do printf '%s\t0\n' "$_c"; done
			done
		} > "ICORN2_$i/iter.$i.General.stats"
		printf '0 reads scanned; 0 perfect (0.00%%)\n0 reads scanned; 0 perfect (0.00%%)\n' > "out.ICORN2.CORRECT.converged.$i.o"
		echo "Current corrections:"; perl "$ICORN2_HOME/icorn2.collectResults.pl" .
		time2=$(date +%s)
		echo -e "\nIteration $i DONE (whole-assembly converged in round $((i-1)); skipped redundant remapping & variant calling)"
		echo -e "Elapsed time (secs): $((time2-time1))"; echo -e "Elapsed time (hours): 0"
		if [[ "${ICORN2_EARLY_STOP:--1}" =~ ^[0-9]+$ ]] && [ "$i" -lt "$end" ]; then
			cp -f "ICORN2.$refRoot.$((i+1))" "ICORN2.$refRoot.$((end+1))"
			break
		fi
		continue
	fi

	echo -e "\nCalling the mapper (aligner=${STEP4_ALIGNER:-bowtie2}, maxins=$bt2_maxins)...\n"
	echo -e "\n\n\n#### ITERATION ++++ $i" &>> icorn2.mapper_log_out.txt
	"$ICORN2_HOME/icorn2.mapper.sh" "ICORN2.$refRoot.$i" 13 3 "$readRoot" "ICORN2_$i" "$bt2_maxins" "$cores" &>> icorn2.mapper_log_out.txt
	return_markdup=$?
	if [ "$return_markdup" != "0" ] ; then
		echo -e "\nSorry, icorn2.mapper.sh failed... Please check logs and try again\n"
		exit 1
	else
		echo -e "\nMapper DONE\n"
	fi

	cd "ICORN2_$i" || exit 1
	ln -sf "../ICORN2.$refRoot.$i" ref.fa
	echo -e "\nSeparating the sequences and analyzing them in parallel (maxsize=$maxsize)...\n"

	if [ "$seq_parts" -eq 0 ]; then
		awk '{ if (substr($0, 1, 1)==">") {filename=(substr($0,2) "_splitter-part.fa")} print $0 > filename }' ref.fa
		for f in *splitter-part.fa; do
			clean_f=$(echo "$f" | sed -E 's/[, ]+/_/g')
			[ "$f" != "$clean_f" ] && mv "$f" "$clean_f"
		done
	else
		"$FASTA_SPLITTER" --n-parts "$seq_parts" --nopad --measure seq --line-length 0 --out-dir "$PWD" --part-num-prefix .splitter-part- ref.fa
	fi

	for part_file in *splitter-part*.fa; do
		[ -f "$part_file" ] || continue
		fsize=$(stat -c%s "$part_file")
		if (( fsize > maxsize )); then
			echo "$fsize" >> larger_contigs.txt
			echo "$part_file"
			grep ">" "$part_file"
		fi
	done
	if [ -s larger_contigs.txt ]; then
		rm -f ./*splitter-part*.fa && "$FASTA_SPLITTER" --part-size "$maxsize" --nopad --measure seq --line-length 0 --out-dir "$PWD" --part-num-prefix .splitter-part- ref.fa
	fi

	for part_file in *splitter-part*.fa; do
		[ -f "$part_file" ] || continue
		fsize=$(stat -c%s "$part_file")
		if (( fsize > maxsize )); then
			echo "$part_file" >> larger_contigs2.txt
		fi
	done
	if [ -s larger_contigs2.txt ]; then
		echo -e "\nSequences above maxsize=$maxsize detected; falling back to Pilon for those contigs:"
		cat larger_contigs2.txt
		rm -f ./*splitter-part*.fa
		if [ "$seq_parts" -eq 0 ]; then
			awk '{ if (substr($0, 1, 1)==">") {filename=(substr($0,2) "_splitter-part.fa")} print $0 > filename }' ref.fa
			for f in *splitter-part.fa; do
				clean_f=$(echo "$f" | sed -E 's/[, ]+/_/g')
				[ "$f" != "$clean_f" ] && mv "$f" "$clean_f"
			done
		else
			"$FASTA_SPLITTER" --n-parts "$seq_parts" --nopad --measure seq --line-length 0 --out-dir "$PWD" --part-num-prefix .splitter-part- ref.fa
		fi
		for part_file in *splitter-part*.fa; do
			[ -f "$part_file" ] || continue
			fsize=$(stat -c%s "$part_file")
			if (( fsize > maxsize )); then
				echo "$fsize" >> larger_contigs3.txt
			fi
		done
	fi

	arr=($(ls -1S ./*splitter-part*.fa 2>/dev/null | sed 's,^\./,,'))
	total_chunks=${#arr[@]}
	ref_total_bytes=$(stat -c%s "../ICORN2.$refRoot.$i")
	use_whole_snpomatic=0
	if [[ "${ICORN2_WHOLE_SNPOMATIC:-yes}" == "yes" ]] && [ "$total_chunks" -gt 1 ] && (( ref_total_bytes <= maxsize )) && [ ! -s larger_contigs3.txt ]; then
		use_whole_snpomatic=1
	fi

	# Per-chunk converged carry-forward (-Icf yes|chunk): skip GATK + SNP-o-matic on chunks whose contigs all had 0 accepted edits in round i-1
	if [ "$i" -gt "$start" ] && [[ "${ICORN2_SKIP_CONVERGED:-whole}" == "yes" || "${ICORN2_SKIP_CONVERGED:-whole}" == "chunk" ]] && [ -s "../ICORN2_$((i-1))/iter.$((i-1)).General.stats" ]; then
		awk '
			/^(SNP|INS|DEL|HETERO|Rej\.SNP|Rej\.INS|Rej\.DEL)$/ {cat=$1; next}
			NF>=2 {
				seen[$1]=1
				if (cat=="SNP" || cat=="INS" || cat=="DEL") edits[$1] += $2
			}
			END {
				for (c in seen) if (edits[c]+0 == 0) print c
			}
		' "../ICORN2_$((i-1))/iter.$((i-1)).General.stats" | sort -u > .converged_prev_contigs.txt

		if [ -s .converged_prev_contigs.txt ]; then
			active_arr=()
			skipped_chunks=0
			for part_file in "${arr[@]}"; do
				pf_size=$(stat -c%s "$part_file")
				all_conv=$(awk 'NR==FNR {ok[$1]=1; next} /^>/ {id=substr($1,2); total++; if (!(id in ok)) bad=1} END {print (total>0 && !bad) ? 1 : 0}' .converged_prev_contigs.txt "$part_file")
				if (( pf_size <= maxsize )) && [ "$all_conv" -eq 1 ]; then
					if [ "$use_whole_snpomatic" -eq 0 ]; then
						cp -f "$part_file" "${part_file}.$((i+1))"
						mapfile -t _p_ctgs < <(grep "^>" "$part_file" | sed 's/^>//; s/[[:space:]].*//' | sort)
						{
							for _cat in SNP INS DEL HETERO Rej.SNP Rej.INS Rej.DEL; do
								echo "$_cat"
								for _c in "${_p_ctgs[@]}"; do printf '%s\t0\n' "$_c"; done
							done
						} > "${part_file}.$((i+1)).General.stats"
						printf '0 reads scanned; 0 perfect (0.00%%)\n0 reads scanned; 0 perfect (0.00%%)\n' > "../out.ICORN2.CORRECT.${part_file%.*}.$i.o"
					fi
					skipped_chunks=$((skipped_chunks + 1))
				else
					active_arr+=("$part_file")
				fi
			done
			if [ "$skipped_chunks" -gt 0 ]; then
				echo -e "Converged-chunk carry-forward (-Icf yes): skipped $skipped_chunks / ${#arr[@]} unchanged chunk(s) in iteration $i."
				arr=("${active_arr[@]}")
			fi
		fi
		rm -f .converged_prev_contigs.txt
	fi

	length_arr=${#arr[@]}; export length_arr

	# Native .fastq.gz reading via zlib-patched OpenMP findknownsnps (0 GB temporary FASTQ/pileup disk!)
	echo -e "Using native .fastq.gz OpenMP streaming in SNP-o-matic (whole_snpomatic=$use_whole_snpomatic, no disk FASTQ decompression required)."

	if [ "$use_whole_snpomatic" -eq 1 ]; then
		export ICORN2_CALL_ONLY=1
	else
		unset ICORN2_CALL_ONLY
	fi

	if [ "$length_arr" -gt 0 ]; then
		parallel --verbose --joblog processing_split_parts_faidx_log_out_2.txt -j "$cores" samtools faidx {} ::: "${arr[@]}" &> processing_split_parts_faidx_log_out.txt
		awk -F"\t" 'NR==1; NR > 1{OFS="\t"; $3=strftime("%Y-%m-%d %H:%M:%S", $3); print $0}' processing_split_parts_faidx_log_out_2.txt > tmp && mv tmp processing_split_parts_faidx_log_out_2.txt

		if [ "${POLISHER_CALLER:-gatk}" != "bcftools" ] || [ -s larger_contigs3.txt ]; then
			parallel --verbose --joblog processing_split_parts_createseqdictionary_log_out_2.txt -j "$cores" run_picard_dict {} ::: $(printf '%s\n' "${arr[@]}" | sed 's,\.fa$,,g') &> processing_split_parts_createseqdictionary_log_out.txt
			awk -F"\t" 'NR==1; NR > 1{OFS="\t"; $3=strftime("%Y-%m-%d %H:%M:%S", $3); print $0}' processing_split_parts_createseqdictionary_log_out_2.txt > tmp && mv tmp processing_split_parts_createseqdictionary_log_out_2.txt
		fi

		if [ "$low_mem_mode" == "no" ]; then
			eff_blocks=$parallel_block_size
			# Scale chunk concurrency gently up to min(8, length_arr, cores/4, java_memory_mb/1024)
			# so 16 chunks run in 2 balanced 8+8 waves (eliminating the 5+5+5+1 straggler wave without 16-JVM I/O contention).
			auto_blocks=$(( cores / 4 ))
			[ "$auto_blocks" -gt 8 ] && auto_blocks=8
			[ "$auto_blocks" -lt 1 ] && auto_blocks=1
			max_mem_blocks=$(( java_memory_mb / 1024 ))
			[ "$max_mem_blocks" -lt 1 ] && max_mem_blocks=1
			[ "$auto_blocks" -gt "$max_mem_blocks" ] && auto_blocks=$max_mem_blocks
			[ "$auto_blocks" -gt "$eff_blocks" ] && eff_blocks=$auto_blocks
			[ "$eff_blocks" -gt "$length_arr" ] && eff_blocks=$length_arr
			[ "$eff_blocks" -lt 1 ] && eff_blocks=1
			export eff_blocks
			eff_cores_split=$(( cores / eff_blocks ))
			[ "$eff_cores_split" -lt 1 ] && eff_cores_split=1
			echo -e "Cores per active split sequence: $eff_cores_split (parallel blocks: $eff_blocks, active chunks: $length_arr)"
			parallel --verbose --joblog processing_split_parts_correction_icorn2_log_out_2.txt -j "$eff_blocks" \
				"$ICORN2_HOME/icorn2.snpcall.correction.sh" {} "$eff_cores_split" "$readRoot" "$fragmentSize" "{}.$((i+1))" "$i" "&>" "{}.snpcall.correction.log" ::: "${arr[@]}" &> processing_split_parts_correction_icorn2_log_out.txt
			awk -F"\t" 'NR==1; NR > 1{OFS="\t"; $3=strftime("%Y-%m-%d %H:%M:%S", $3); print $0}' processing_split_parts_correction_icorn2_log_out_2.txt > tmp && mv tmp processing_split_parts_correction_icorn2_log_out_2.txt

			if [ "$(awk 'NR>1 && $9 == 9 {c++} END{print c+0}' processing_split_parts_correction_icorn2_log_out_2.txt)" -gt 0 ]; then
				echo -e "\nRerunning OOM-killed split sequences with more resources:"
				arr=($(awk 'NR>1 && $9 == 9 {print $11}' processing_split_parts_correction_icorn2_log_out_2.txt))
				length_arr=${#arr[@]}; export length_arr
				cores_split=$(( cores / (length_arr > 0 ? length_arr : 1) ))
				[ "$cores_split" -lt 1 ] && cores_split=1
				parallel --verbose --joblog processing_split_parts_correction_icorn2_log_out_2_2.txt -j "$eff_blocks" \
					"$ICORN2_HOME/icorn2.snpcall.correction.sh" {} "$cores_split" "$readRoot" "$fragmentSize" "{}.$((i+1))" "$i" "&>" "{}.snpcall.correction.log" ::: "${arr[@]}" &> processing_split_parts_correction_icorn2_log_out2.txt
				awk -F"\t" 'NR==1; NR > 1{OFS="\t"; $3=strftime("%Y-%m-%d %H:%M:%S", $3); print $0}' processing_split_parts_correction_icorn2_log_out_2_2.txt > tmp && mv tmp processing_split_parts_correction_icorn2_log_out_2_2.txt
			fi
		else
			seq_cores=$(( cores > 1 ? cores / 2 : 1 ))
			echo -e "Low memory mode: sequential processing with $seq_cores cores"
			length_arr=1; export length_arr
			for part in "${arr[@]}"; do
				"$ICORN2_HOME/icorn2.snpcall.correction.sh" "$part" "$seq_cores" "$readRoot" "$fragmentSize" "$part.$((i+1))" "$i" &> "$part.snpcall.correction.log"
			done
		fi
	fi

	if [ "$use_whole_snpomatic" -eq 1 ]; then
		unset ICORN2_CALL_ONLY
		mkdir -p whole_merged.out
		: > whole_merged.out/gatk_variants.variants.ref.vcf
		for _vf in ./*.out/gatk_variants.variants.*.vcf; do
			[ -f "$_vf" ] || continue
			grep -v '^#' "$_vf" >> whole_merged.out/gatk_variants.variants.ref.vcf || true
		done
		whole_omp_cores=$cores
		[ "$low_mem_mode" == "yes" ] && [ "$whole_omp_cores" -gt 2 ] && whole_omp_cores=$(( whole_omp_cores / 2 ))
		echo -e "\nExecuting single whole-assembly SNP-o-matic validation pass ($whole_omp_cores threads across $total_chunks chunks; $(wc -l < whole_merged.out/gatk_variants.variants.ref.vcf) candidate variant lines)...\n"
		SNPOMATIC_TOTAL_THREADS="$whole_omp_cores" "$ICORN2_HOME/icorn2.correct.sh" "ref.fa" "whole_merged.out" "$readRoot" "$fragmentSize" "whole_merged.fa.$((i+1))" "${ICORN2_MIN_QUAL:-60}" &> "../out.ICORN2.CORRECT.whole_merged.$i.o"
		rc_whole=$?
		if [ "$rc_whole" != "0" ] || [ ! -s "whole_merged.out/whole_merged.fa.$((i+1))" ]; then
			echo -e "\nERROR: Whole-assembly icorn2.correct.sh failed (rc=$rc_whole); see ../out.ICORN2.CORRECT.whole_merged.$i.o\n" >&2
			exit 1
		fi
	fi
	cd ../ || exit 1

	# Merge split parts safely (never invoke 'cat' or 'awk' with zero file arguments, which would hang reading stdin!)
	mapfile -t _merged_parts < <(find "$PWD/ICORN2_$i" \( -name "*.fa.$((i+1))" -o -name "*_pilon.fa.$((i+1)).tmp" \) | sort)
	if [ "${#_merged_parts[@]}" -eq 0 ]; then
		echo -e "\nERROR: Iteration $i produced 0 corrected contig files inside $PWD/ICORN2_$i (check $PWD/ICORN2_$i/*.snpcall.correction.log)." >&2
		exit 1
	fi
	cat "${_merged_parts[@]}" \
		| awk '{if(NR==1) {print $0} else {if($0 ~ /^>/) {print "\n"$0} else {printf $0}}}' > "ICORN2.$refRoot.$((i+1))"
	find "$PWD/ICORN2_$i" -name "*.fa.$((i+1)).tmp*" -delete 2>/dev/null || true

	mapfile -t _stat_files < <(find "$PWD/ICORN2_$i" -name "*General.stats" | grep -v iter | sort)
	if [ "$(find "$PWD/ICORN2_$i" -name "*pilon.fa*" | wc -l)" -eq 0 ]; then
		if [ "${#_stat_files[@]}" -gt 0 ]; then
			echo "SNP" > "ICORN2_$i/iter.$i.General.stats"; awk '/^SNP$/,/^INS$/' "${_stat_files[@]}" | sed "/SNP/d;/INS/d" | sort >> "ICORN2_$i/iter.$i.General.stats"
			echo "INS" >> "ICORN2_$i/iter.$i.General.stats"; awk '/^INS$/,/^DEL$/' "${_stat_files[@]}" | sed "/INS/d;/DEL/d" | sort >> "ICORN2_$i/iter.$i.General.stats"
			echo "DEL" >> "ICORN2_$i/iter.$i.General.stats"; awk '/^DEL$/,/^HETERO$/' "${_stat_files[@]}" | sed "/DEL/d;/HETERO/d" | sort >> "ICORN2_$i/iter.$i.General.stats"
			echo "HETERO" >> "ICORN2_$i/iter.$i.General.stats"; awk '/^HETERO$/,/^Rej.SNP$/' "${_stat_files[@]}" | sed "/HETERO/d;/Rej.SNP/d" | sort >> "ICORN2_$i/iter.$i.General.stats"
			echo "Rej.SNP" >> "ICORN2_$i/iter.$i.General.stats"; awk '/^Rej.SNP$/,/^Rej.INS$/' "${_stat_files[@]}" | sed "/Rej.SNP/d;/Rej.INS/d" | sort >> "ICORN2_$i/iter.$i.General.stats"
			echo "Rej.INS" >> "ICORN2_$i/iter.$i.General.stats"; awk '/^Rej.INS$/,/^Rej.DEL$/' "${_stat_files[@]}" | sed "/Rej.INS/d;/Rej.DEL/d" | sort >> "ICORN2_$i/iter.$i.General.stats"
			echo "Rej.DEL" >> "ICORN2_$i/iter.$i.General.stats"; awk -v RS='(^|\n)Rej.DEL\n' 'END{printf "%s", $0}' "${_stat_files[@]}" | sort >> "ICORN2_$i/iter.$i.General.stats"
			echo "Current corrections:"; perl "$ICORN2_HOME/icorn2.collectResults.pl" .
		fi
	else
		echo -e "\nSome sequences were corrected with Pilon instead of snp-o-matic, global summary:"
		for f in $(find "$PWD/ICORN2_$i" -name "*General.stats" | grep -v iter); do awk '/SNP|INS|DEL|HETERO|Rej.DEL|Rej.INS|Rej.SNP/ {category=$1; next} {sum[category]+=$2} END {for (k in sum) {print k, sum[k]}}' "$f"; done | awk '{sum[$1] += $2} END {for (k in sum) print "Corrected SNP-o-matic - " k, sum[k]}' | sort -k6
		input=$(find "$PWD/ICORN2_$i" -name "*_pilon_log_out.txt" -exec grep -E "Corrected" {} + 2>/dev/null | sed 's,.*:,,g')
		snps=$(echo "$input" | awk '{snps+=$2} END{print snps+0}' FS='[ ;]+' RS='\n')
		ambiguous_bases=$(echo "$input" | awk '{amb+=$4} END{print amb+0}' FS='[ ;]+' RS='\n')
		small_insertions=$(echo "$input" | awk '{ins+=$8} END{print ins+0}' FS='[ ;]+' RS='\n')
		small_deletions=$(echo "$input" | awk '{del+=$14} END{print del+0}' FS='[ ;]+' RS='\n')
		echo -e "Corrected Pilon - SNPs: $snps\nCorrected Pilon - Ambiguous bases: $ambiguous_bases\nCorrected Pilon - Small insertions: $small_insertions\nCorrected Pilon - Small deletions: $small_deletions\n"
	fi
	time2=$(date +%s)
	echo -e "\nIteration $i DONE"
	echo -e "Elapsed time (secs): $((time2-time1))"; echo -e "Elapsed time (hours): $(echo "scale=2; $((time2-time1))/3600" | bc -l)"

	rm -rf "${TMPDIR:?}"/*
	if [ "$low_spa_mode" == "yes" ]; then
		rm -rf "${ICORN2_SHM_ROOT:-/dev/shm/ilra_icorn2_$$}/ICORN2_$i"
		find . -name "*.dict" -delete
	fi

	early_stop_thresh=${ICORN2_EARLY_STOP:--1}
	if [[ "$early_stop_thresh" =~ ^[0-9]+$ ]] && [ "$i" -lt "$end" ]; then
		iter_edits=0
		if [ -f "ICORN2_$i/iter.$i.General.stats" ]; then
			iter_edits=$(awk '
				/^(SNP|INS|DEL|HETERO|Rej\.SNP|Rej\.INS|Rej\.DEL)$/ {cat=$1; next}
				NF>=2 && (cat=="SNP" || cat=="INS" || cat=="DEL") {sum += $2}
				END {print sum+0}
			' "ICORN2_$i/iter.$i.General.stats")
		fi
		pilon_iter_in=$(find "$PWD/ICORN2_$i" -name "*_pilon_log_out.txt" -exec grep -E "Corrected" {} + 2>/dev/null | sed 's,.*:,,g' || true)
		if [ -n "$pilon_iter_in" ]; then
			p_edits=$(echo "$pilon_iter_in" | awk '{s += $2 + $8 + $14} END{print s+0}' FS='[ ;]+' RS='\n')
			iter_edits=$(( iter_edits + p_edits ))
		fi
		if [ "$iter_edits" -le "$early_stop_thresh" ]; then
			echo -e "\nEarly stopping triggered at iteration $i: accepted edits ($iter_edits) <= threshold ($early_stop_thresh)."
			cp -f "ICORN2.$refRoot.$((i+1))" "ICORN2.$refRoot.$((end+1))"
			break
		fi
	fi
done
rm -rf "$tmp_dir" ${ICORN2_SHM_ROOT:+"$ICORN2_SHM_ROOT"} ${ICORN2_GATK_JAR:+"$ICORN2_GATK_JAR"}
echo -e "\nDONE. Global summary of corrections:"
for f in $(find "$PWD" -name "*General.stats" | grep -v iter); do awk '/SNP|INS|DEL|HETERO|Rej.DEL|Rej.INS|Rej.SNP/ {category=$1; next} {sum[category]+=$2} END {for (k in sum) {print k, sum[k]}}' "$f"; done | awk '{sum[$1] += $2} END {for (k in sum) print "Corrected SNP-o-matic - " k, sum[k]}' | sort -k6
echo -e "\nTo inspect a correction in Artemis, open ICORN2.<assembly>.<iter> and load its GFF file."
