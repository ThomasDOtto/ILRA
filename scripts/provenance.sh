#!/bin/bash

ilra_option_keys() {
	sed -n 's/^[[:space:]]*-[^)]*)[[:space:]]*\([a-zA-Z_][a-zA-Z0-9_]*\)=\${arguments\[index\]}.*/\1/p' "$CURRENT_DIR_SCRIPTS/parse_options.sh" \
		| grep -v '^options_file$' | sort -u
}

ilra_pipeline_commit() {
	local root="$ILRA_ROOT" c
	if [ -s "$root/COMMIT" ]; then cat "$root/COMMIT"; return 0; fi
	if command -v git >/dev/null 2>&1 && c=$(git -C "$root" rev-parse HEAD 2>/dev/null); then
		[ -n "$(git -C "$root" status --porcelain --untracked-files=no 2>/dev/null)" ] && c="$c (with uncommitted changes)"
		echo "$c"; return 0
	fi
	echo "unknown"
}

ilra_container() { echo "${APPTAINER_CONTAINER:-${SINGULARITY_CONTAINER:-none}}"; }

record_run_parameters() {
	local pdir="$dir/provenance" stamp key val
	mkdir -p "$pdir" 2>/dev/null || return 0
	stamp=$(date +%Y%m%d_%H%M%S)
	{
		echo "# ILRA v${ILRA_VERSION}, commit $(ilra_pipeline_commit)"
		echo "# Effective options for the run started on $(date '+%Y-%m-%d %H:%M:%S'): CLI, YAML, and defaults merged."
		echo "# Rerun with 'ILRA.sh -options <this file>' (set debug_step to 'all' for a clean full run). llm_endpoint and llm_api_key are redacted."
		for key in $(ilra_option_keys); do
			case "$key" in
				llm_endpoint|llm_api_key) echo "$key: \"\""; continue ;;
			esac
			val="${!key}"
			val=${val//\\/\\\\}
			val=${val//\"/\\\"}
			echo "$key: \"$val\""
		done
	} > "$pdir/run_parameters_$stamp.yaml"
	cp "$pdir/run_parameters_$stamp.yaml" "$pdir/run_parameters_latest.yaml"
	[ -n "$options_file" ] && [ -f "$options_file" ] && copy_options_file_redacted "$options_file" "$pdir" "input_$(basename "$options_file")"
	[ -s "$pdir/run_history.tsv" ] || printf 'Started\tVersion\tCommit\tFrom_step\tEnd_step\tHost\tContainer\tParameters\n' > "$pdir/run_history.tsv"
	printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
		"$(date '+%Y-%m-%d %H:%M:%S')" "$ILRA_VERSION" "$(ilra_pipeline_commit)" \
		"$debug_step" "$end_step" "$(hostname)" "$(ilra_container)" "run_parameters_$stamp.yaml" >> "$pdir/run_history.tsv"
	if [ "$debug_step" == "all" ] || [ ! -s "$pdir/step_times.tsv" ]; then
		printf 'Step\tLabel\tStart_Epoch\tEnd_Epoch\tDuration_Sec\tStatus\n' > "$pdir/step_times.tsv"
	fi
}

record_step_time() {
	local step_id="$1" step_label="$2" t_start="$3" t_end="$4" status="${5:-completed}"
	local pdir="$dir/provenance"
	mkdir -p "$pdir" 2>/dev/null || return 0
	[ -s "$pdir/step_times.tsv" ] || printf 'Step\tLabel\tStart_Epoch\tEnd_Epoch\tDuration_Sec\tStatus\n' > "$pdir/step_times.tsv"
	printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$step_id" "$step_label" "$t_start" "$t_end" "$((t_end - t_start))" "$status" >> "$pdir/step_times.tsv"
}

write_provenance() {
	local pdir="$dir/provenance"
	mkdir -p "$pdir" 2>/dev/null || return 0
	local _in_container=0
	if [ -n "${APPTAINER_CONTAINER:-${SINGULARITY_CONTAINER:-}}" ] && [ -s "$ILRA_ROOT/.cached_tool_versions.txt" ]; then
		_in_container=1
	fi

	# 1. Tool versions, R packages, and Python packages (instant container cache or parallel bare-metal probes)
	if [ "$_in_container" -eq 1 ]; then
		{
			echo "ILRA v${ILRA_VERSION}"
			echo "Commit: $(ilra_pipeline_commit)"
			[ -s "$ILRA_ROOT/BUILD_REF" ] && echo "Image built from: $(cat "$ILRA_ROOT/BUILD_REF")"
			echo "Container: $(ilra_container)"
			echo "Host: $(hostname), $(uname -sr)"
			echo "Report built: $(date '+%Y-%m-%d %H:%M:%S')"
			echo ""
			cat "$ILRA_ROOT/.cached_tool_versions.txt"
		} > "$pdir/tool_versions.txt"
		[ -s "$ILRA_ROOT/.cached_R_packages.txt" ] && cp -f "$ILRA_ROOT/.cached_R_packages.txt" "$pdir/R_packages.txt" || true
		[ -s "$ILRA_ROOT/.cached_python_packages.txt" ] && cp -f "$ILRA_ROOT/.cached_python_packages.txt" "$pdir/python_packages.txt" || true
	else
		local _pv_tmp
		_pv_tmp=$(mktemp -d "${TMPDIR:-/tmp}/ilra_prov.XXXXXX")
		local _idx=0 entry label cmd
		for entry in \
			"blastn|blastn -version" "makeblastdb|makeblastdb -version" \
			"bwa-mem3|bwa-mem3 version" "bwa-mem2|bwa-mem2 version" "bwa|bwa" \
			"bowtie2|bowtie2 --version" "samtools|samtools --version" "bcftools|bcftools --version" "bedtools|bedtools --version" \
			"minimap2|minimap2 --version" "winnowmap|winnowmap --version" "meryl|meryl --version" \
			"nucmer|nucmer --version" "circlator|circlator version" "SPAdes|spades.py --version" "canu|canu -version" "pilon|pilon --version" "polypolish|polypolish --version" \
			"miniprot|miniprot --version" "prodigal|prodigal -v" \
			"k2|k2 --version" "kraken2|kraken2 --version" "Recentrifuge|rcf --version" "taxonkit|taxonkit version" \
			"seqkit|seqkit version" "seqtk|seqtk" "fastq-dl|fastq-dl --version" \
			"fastp|fastp --version" "FastQC|fastqc --version" "MultiQC|multiqc --version" \
			"QUAST|quast.py --version" "BUSCO|busco --version" "SyRI|syri --version" \
			"plotsr|plotsr --version" "Tapestry|weave -v" "BlobTools|blobtools --version" \
			"igv-reports|create_report --version" "ACT|act -h" \
			"R|Rscript --version" "Python|python3 --version" "Perl|perl -v" \
			"Sphinx|sphinx-build --version" "GNU parallel|parallel --version"; do
			_idx=$((_idx + 1))
			label=${entry%%|*}; cmd=${entry#*|}
			command -v "${cmd%% *}" >/dev/null 2>&1 || continue
			(
				v=$(PYTHONWARNINGS=ignore timeout 15 bash -c "$cmd" 2>&1 | grep -vE '^[[:space:]]*$|UserWarning:|from pkg_resources' | head -1)
				printf '%-16s %s\n' "$label" "$v" > "$_pv_tmp/$(printf '%03d' "$_idx").txt"
			) &
		done
		Rscript -e 'p <- c("ggplot2","cogeqc","reshape2","scales"); cat(R.version.string, "\n"); for (x in p) { v <- tryCatch(as.character(packageVersion(x)), error = function(e) "not installed"); cat(sprintf("%-18s %s\n", x, v)) }' > "$pdir/R_packages.txt" 2>/dev/null &
		python3 -m pip list --format=freeze > "$pdir/python_packages.txt" 2>/dev/null &
		wait
		{
			echo "ILRA v${ILRA_VERSION}"
			echo "Commit: $(ilra_pipeline_commit)"
			[ -s "$ILRA_ROOT/BUILD_REF" ] && echo "Image built from: $(cat "$ILRA_ROOT/BUILD_REF")"
			echo "Container: $(ilra_container)"
			echo "Host: $(hostname), $(uname -sr)"
			echo "Report built: $(date '+%Y-%m-%d %H:%M:%S')"
			echo ""
			cat "$_pv_tmp"/*.txt 2>/dev/null || true
		} > "$pdir/tool_versions.txt"
		rm -rf "$_pv_tmp" 2>/dev/null || true
	fi

	# 2. Input checksums in parallel across distinct input files
	local _cs_tmp _cidx=0 f
	_cs_tmp=$(mktemp -d "${TMPDIR:-/tmp}/ilra_cs.XXXXXX")
	for f in "$assembly" "$reference" "$gff_file" "${ref_proteome:-}" "${host_reference:-}" "$corrected_reads" "$raw_long_reads" \
		"${illumina_reads:+${illumina_reads}_1.fastq.gz}" "${illumina_reads:+${illumina_reads}_2.fastq.gz}"; do
		[ -n "$f" ] && [ -f "$f" ] || continue
		_cidx=$((_cidx + 1))
		(
			local sz md
			sz=$(stat -L -c %s "$f" 2>/dev/null || echo 0)
			if [ "$sz" -le 536870912 ]; then
				md=$(md5sum "$f" | cut -d' ' -f1)
			else
				md="skipped (>512 MB; size+mtime recorded)"
			fi
			printf '%s\t%s\t%s\n' "$md" "$sz" "$f" > "$_cs_tmp/$(printf '%03d' "$_cidx").tsv"
		) &
	done
	wait
	{
		printf 'md5\tbytes\tfile\n'
		cat "$_cs_tmp"/*.tsv 2>/dev/null || true
		local kdb_path="$databases/$kraken2_databases"
		[[ "$kraken2_databases" == /* ]] && kdb_path="$kraken2_databases"
		if [ -f "$kdb_path/hash.k2d" ]; then
			printf 'not computed (Kraken2 DB)\t%s\t%s (%s)\n' "$(stat -L -c %s "$kdb_path/hash.k2d")" "$kdb_path/hash.k2d" "$(date -r "$kdb_path/hash.k2d" '+%Y-%m-%d')"
		fi
	} > "$pdir/reference_checksums.tsv"
	rm -rf "$_cs_tmp" 2>/dev/null || true
}
