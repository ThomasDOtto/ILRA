#!/bin/bash
CURRENT_DIR_SCRIPTS=$( cd "$( dirname "${BASH_SOURCE[0]}" )" &> /dev/null && pwd )
ILRA_ROOT=$(dirname "$CURRENT_DIR_SCRIPTS")
export ILRA_ROOT CURRENT_DIR_SCRIPTS
export PYTHONNOUSERSITE=1
export PATH="$ILRA_ROOT:$ILRA_ROOT/bin:$CURRENT_DIR_SCRIPTS:$ILRA_ROOT/external_software:$ILRA_ROOT/external_software/ABACAS2:$ILRA_ROOT/external_software/iCORN2:$PATH"
export PERL5LIB="$ILRA_ROOT/external_software/ABACAS2:$ILRA_ROOT/external_software/iCORN2:${PERL5LIB:-}"
ILRA_VERSION=$(cat "$ILRA_ROOT/VERSION" 2>/dev/null || echo "2.1.0")
export ILRA_VERSION

##### Parse CLI arguments (exact flag matching; CLI overrides YAML)
_arg_pos=0
while [ "$_arg_pos" -lt "${#arguments[@]}" ]; do
	argument="${arguments[_arg_pos]}"
	index=$((_arg_pos + 1))
	_arg_next=$((_arg_pos + 2))

	case "$argument" in
		-h | -help | --help)
			cat <<EOF
ILRA v${ILRA_VERSION} — Improvement of Long Reads Assemblies
Usage: ILRA.sh [-options config.yaml] [options]

  -h   | -help                          Show this help message and exit
  -options <file.yaml>                  Load parameters from a YAML configuration file (see scripts/config_template.yaml).
                                        CLI flags always override values in the YAML file.
  -dry | -dry_run <yes|no>              Validate inputs, databases, and tools in PATH and exit without writing ('no' default)
  -y   | -non_interactive <yes|no>      Skip 30-second resume/overwrite countdowns ('no' default; auto-'yes' without TTY)

  #### Input / Output & Mode:
  -a   | -assembly <path>               Draft long-read assembly FASTA (.fa/.fasta, optionally .gz) [required]
  -o   | -output <dir>                  Output directory [required]
  -n   | -name <prefix>                 Output assembly prefix (<name>.ILRA.fasta; defaults to assembly basename)
  -I   | -illumina_reads <prefix|acc>   Paired-end Illumina root (<prefix>_1.fastq.gz & _2.fastq.gz) OR ENA/SRA accession (e.g. ERR204288)
  -C   | -correction_illumina_reads <yes|no>
                                        Perform Illumina-guided overlap filtering & polishing ('yes' default)
  -c   | -corrected_reads <path|acc>    Corrected long reads (.fa/.fq[.gz] or ENA/SRA accession) for Step 5 Circlator & Step 7 QC
  -rlr | -raw_long_reads <path|acc>     Optional raw long reads (.fa/.fq[.gz] or ENA/SRA accession) for standalone read-QC metrics only
  -L   | -long_reads_technology <pb|ont>
                                        Long-read platform: 'pb' (PacBio, default) or 'ont' (Oxford Nanopore)
  -r   | -reference <path>              Reference genome FASTA (optional; skips Step 3 ABACAS2 if omitted)
  -g   | -gff_file <path>               Reference annotation GFF/BED for Step 7 QUAST (optional)
  -faa | -ref_proteome <path>           Optional reference protein FASTA (.faa[.gz]) for Step 7 miniprot ORF/frameshift audit
  -Hr  | -host_reference <path>         Optional host genome FASTA (.fa[.gz]) to deplete host reads after Step 0 Read QC
  -Haf | -host_min_aligned_frac <float> Minimum read length fraction aligned to -Hr to remove as host DNA (default: 0.25)
  -T   | -taxon_id <id>                 NCBI Taxon ID or scientific name (default: '5820', Plasmodium)
  -m   | -mode <light|taxon|blast|both> Step 6 decontamination mode ('light' default)
  -D   | -databases <dir>               Folder containing Kraken2 and NCBI FCS BLAST databases
  -d   | -debug_step <step>             Start/resume step ('step0','step1','step2a','step2b','step3','step4','step4i','step5','step6','step7','all')
  -Es  | -end_step <step>               Stop pipeline after completing this step ('step0'..'step7', or 'none' default)

  #### Step 0 & Step 1 — Read QC & Contig Size Filtering:
  -qr  | -qc_reads <yes|no>             Run standalone read-QC-only stats on Illumina & long reads ('yes' default)
  -f   | -filter_contig_size <bp>       Minimum contig length retained in Step 1 (default: 5000)

  #### Step 2a & 2b — Self-Alignment Containment & Overlap Merging:
  -S2e | -step2a_engine <auto|blast|minimap2>
                                        Step 2a engine: 'auto' (BLAST+ < -S2t Mbp, minimap2 -x asm5 >= -S2t Mbp), 'blast', or 'minimap2'
  -S2t | -step2a_auto_mb <int>          Assembly size threshold (Mbp) where -S2e auto switches to minimap2 (default: 100; 0 = always blast)
  -MbW | -megablast_word_size <int>     BLAST+ megablast word size -word_size (default: 40)
  -Mbe | -megablast_evalue <val>        BLAST+ megablast E-value threshold -evalue (default: 1e-80)
  -MbF | -megablast_dust <yes|no>       BLAST+ megablast DUST low-complexity filter ('no' default)
  -Mbb | -blast_batch_size <bp>         BLAST+ -mt_mode 1 query batch size in bp (default: 500000)
  -Ol  | -overlap_length <bp>           Minimum alignment length for containment/overlaps (default: 2000)
  -Oi  | -overlap_identity <pct>        Minimum % identity for containment/overlaps (default: 99)
  -Of  | -overlap_fraction <pct>        Minimum % of smaller contig aligned to mark contained in Step 2a (default: 90)
  -Cd  | -contained_end_deviation <bp>  Max unaligned overhang (bp) for contained contigs in Step 2b (default: 50)
  -Od  | -overlap_end_deviation <bp>    Max unaligned overhang (bp) at contig ends for overlap merging in Step 2b (default: 50)
  -Sa  | -step2b_aligner <aligner>      Step 2b short-read aligner: 'bwa-mem3' (default, auto-fallback), 'bwa-mem2', 'bwa', or 'bowtie2'
  -R   | -range_insert_size <bp>        Max Illumina insert-size range for Step 2b mapping when using bowtie2 (default: 800)
  -F   | -filter_using_illumina <yes|no>
                                        Filter out contigs lacking short-read coverage ('yes' default)
  -Ncr | -notcovered_ratio_threshold <float>
                                        Contig mean-depth / genome-mean-depth cutoff for uncovered contigs (default: 0.10)
  -Mc  | -merging_coverage_threshold <float>
                                        Target overlap-depth / genome-mean-depth ratio for merging (default: 0.50)
  -Md  | -merging_coverage_deviation <float>
                                        Positive deviation added to -Mc (default: 0.10 -> accepts <= 0.60)
  -Mts | -merging_two_sided <yes|no>    Enforce two-sided window [Mc-Md, Mc+Md] instead of <= Mc+Md ('no' default)

  #### Step 3 — ABACAS2 Reference Ordering:
  -As  | -abacas2_split <int>           Parallel TilingGraph blocks (default: block_size)
  -Ab  | -abacas2_blast <0|1>           Run BLAST+ megablast for ACT comparison files (default: 1)
  -Aco | -abacas_check_overlap <0|1>    Enable ABACAS2 reference-guided overlap fusing (default: 0)
  -Ace | -abacas_max_contig_end <bp>    Max contig-end overhang (bp) in TilingGraph.pm when -Aco 1 (default: 500)
  -Aml | -abacas_min_length <bp>        Minimum MUMmer alignment length in ABACAS2 (default: 1000)
  -Ami | -abacas_min_identity <pct>     Minimum MUMmer % identity in ABACAS2, <= 99 (default: 98)
  -Acmp| -abacas_comparison <nucmer|promer>
                                        MUMmer4 comparison engine (default: nucmer)
  -Aws | -abacas_word_size <int>        MUMmer4 word length -l (default: 20)
  -Asc | -abacas_split_contigs <0|1>    Split chimeric contigs in ABACAS2 (default: 0)
  -Ags | -abacas_gap_size <bp>          Number of N's inserted at scaffold joins in TilingGraph.pm (default: 100)

  #### Step 4 — Iterative Short-Read Polishing (iCORN2 / Pilon / Polypolish):
  -p   | -pilon <yes|no>                Use Pilon instead of iCORN2 ('no' default -> uses iCORN2; or set -Pe)
  -Pe  | -polisher_engine <icorn2|pilon|polypolish>
                                        Polisher engine override: 'icorn2' (default), 'pilon', or 'polypolish' (repeat-aware all-alignments)
  -S4g | -polishing_guard <warn|abort|off>
                                        Pre-Step-4 read-vs-assembly divergence/sample-swap guard ('warn' default)
  -Pc  | -polisher_caller <gatk|bcftools>
                                        iCORN2 haploid variant caller: 'gatk' (default) or 'bcftools' (fast C/htslib --ploidy 1)
  -S4a | -step4_aligner <bowtie2|bwa-mem3>
                                        Step 4 short-read aligner: 'bowtie2' (default, exact iCORN2 sensitivity) or 'bwa-mem3' (fast SIMD)
  -S4r | -step4_reorder <yes|no>        Pass --reorder to Bowtie2 for strict thread-count-invariant BAM record order ('no' default)
  -i   | -iterations_polishing <int>    Number of polishing iterations (default: 3)
  -P   | -parts_icorn2_split <auto|int> Split contigs into N parts for iCORN2 ('auto' default: 0 if <=20 contigs, >=16 if >20)
  -Iwa | -icorn2_whole_snpomatic <yes|no>
                                        Merge per-chunk VCFs into 1 whole-assembly multi-threaded SNP-o-matic pass when <=maxsize ('yes' default)
  -Izs | -icorn2_zero_var_skip <yes|no> Skip redundant SNP-o-matic FASTQ scans on chunks with 0 passing variants ('yes' default)
  -Icf | -icorn2_skip_converged <whole|yes|no>
                                        Skip converged rounds/chunks in rounds 2..N ('whole' default = lossless whole-assembly skip; 'yes' = per-chunk)
  -Ies | -icorn2_early_stop <int>       Stop iterating early once accepted edits <= threshold (-1 default = disabled)
  -Ifs | -icorn2_fragment_size <bp>     Expected Illumina fragment size for SNP-o-matic (default: 500)
  -Imq | -icorn2_min_qual <int>         Minimum GATK/bcftools variant quality for iCORN2 (default: 60)
  -Ims | -icorn2_max_contig_size <bp>   Max contig size before Pilon fallback (default: 60000000)
  -BtX | -bowtie2_maxins <bp>           Bowtie2 -X max fragment length in Step 4 (default: 1200)
  -Bta | -bowtie2_extra_args <str>      Bowtie2 extra alignment flags (default: '--very-sensitive -N 1 -L 31 --rdg 5,2')
  -Pfx | -pilon_fix <str>               Pilon --fix target list (default: 'all')

  #### Step 5 — Organelle / Replicon Circularization & Origin Rotation:
  -s   | -seq_circularize <regex>       Contig name regex to circularize (default: 'MT|M76611|API')
  -S5t | -step5_trim_overlaps <yes|all|no>
                                        Trim terminal self-overlaps (500 bp-200 kb) & tandem concatemers ('yes' default = target fallback; 'all' = all contigs)
  -S5o | -step5_rotate_origin <no|reference|dnaa|auto>
                                        Rotate circularized contigs to canonical start ('no' default)
  -S5b | -step5_bait_organelles <yes|no>
                                        Pre-bait organelle candidate long reads via Winnowmap -W -x before competitive Winnowmap ('yes' default)
  -S5d | -step5_max_depth <int>         Max organelle read coverage (x) passed to Circlator, keeping longest reads (250 default; 0 = uncapped)
  -Wmk | -winnowmap_kmer <int>          Meryl k-mer size in Step 5 (default: 15)
  -Wmd | -winnowmap_distinct <float>    Meryl repetitive k-mer distinct cutoff (default: 0.9998)
  -Cdt | -circlator_data_type <str>     Circlator --data_type ('auto' default)
  -Cmi | -circlator_min_id <pct>        Circlator --merge_min_id (default: 95)
  -Cml | -circlator_min_len <bp>        Circlator --merge_min_length (default: 500)

  #### Step 6 — Decontamination (Kraken2 k2 Daemon / NCBI FCS):
  -k   | -kraken2_databases <name>      Kraken2 DB folder inside -D or absolute path (default: 'k2_pluspfp'; see scripts/download_databases.sh)
  -Kd  | -kraken2_use_daemon <yes|no>   Use Kraken2 >=2.17.1 'k2 classify --use-daemon' ('yes' default)
  -Kkd | -kraken2_keep_daemon <yes|no>  Leave k2 daemon resident in RAM after Step 6 for subsequent runs ('no' default)
  -Kcf | -kraken2_confidence <float>    Kraken2 --confidence threshold (default: 0.0)
  -Kku | -kraken2_keep_unclassified <yes|no>
                                        Retain Kraken2 unclassified contigs ('no' default)
  -Kpr | -kraken2_protect_evidence <warn|yes|no>
                                        Multi-evidence nuclear guard for Kraken2 exclusions ('warn' default; 'yes' rescues telomere/ref contigs)

  #### Step 7 — Assembly QC, Synteny, Storage Tidying & Final Report:
  -q   | -quality_assessment <yes|no>   Run Step 7 evaluation, MultiQC, QC PDF, IGV session, and Sphinx final_report.html ('yes' default)
  -Q   | -busco_db <dataset>            BUSCO lineage dataset (empty = auto-lineage)
  -Bp  | -busco_predictor <metaeuk|miniprot|augustus>
                                        BUSCO eukaryote predictor ('metaeuk' default)
  -Sv  | -structural_variants <yes|no>  Enable QUAST GRIDSS SV detection ('no' default)
  -e   | -ending_telomere_seq_1 <seq>   Left telomere motif (default: 'CCCTAAACCCTAAACCCTAAA')
  -E   | -ending_telomere_seq_2 <seq>   Right telomere motif (default: 'TTTAGGGTTTAGGGTTTAGGG')
  -Tw  | -telomere_window <bp>          Terminal scan window for telomere motifs (default: 1000)
  -Tap | -tapestry_extra_motifs <csv>   Extra motifs passed to Tapestry weave (default: 'TTAGGG,CTTATT')
  -Ngs | -ngenomesyn_min_len <bp>       NGenomeSyn minimum syntenic alignment length (default: 5000)
  -excel | -convert_tables_excel <yes|no>
                                        Export summary TSV tables as .xlsx alongside TSV downloads ('yes' default)
  -Ti  | -tidy | -tidy_tmp_files <yes|no>
                                        Convert retained BAMs to CRAM, pigz intermediate FASTAs, and relink report ('yes' default)
  -Tr  | -tidy_report_files <yes|no>    Hard-link deduplicate sphinx_report/html ('yes' default)
  -S7b | -step7_reuse_bams <yes|no>     Pre-align shared bwa-mem3 + minimap2 BAMs for QUAST (--bam/--ref-bam) with zero .sam ('yes' default)
  -S7d | -step7_max_depth <int>         Evaluation-only read depth cap (x) for Step 7 QUAST alignments (50 default, like Tapestry; 0 = uncapped)
  -S7p | -step7_parallel <yes|no>       Run independent Step 7 QC branches (QUAST+Tapestry || BUSCO+BlobTools || Synteny) concurrently ('yes' default)
  -S7c | -step7_read_concordance <yes|no>
                                        Audit short/long-read concordance (sr_errors, mixed het sites, lr_SV, spanned/unspanned breaks) ('yes' default)
  -S7k | -step7_kmer_qv <yes|no>        Compute reference-free meryl k=21 Merqury QV, completeness %, and k-mer genome size ('yes' default)
  -cG  | -compression_level <1..9>      Compression level (1=fastest .. 9=smallest) for BAMs and gzipped FASTQ/FASTA ('6' default)

  #### Performance & Resources:
  -t   | -threads <int>                 CPU threads (default: 40)
  -b   | -block_size <int>              Parallel contig block size (default: 5)
  -Mdc | -max_depth_illumina <int>      Optional deterministic Illumina depth cap (x genome size, seed 42; 0 default = off)
  -Mdl | -max_depth_long <int>          Optional deterministic long-read depth cap (x genome size, seed 42; 0 default = off)
  -Mj  | -java_memory <str>             Max Java heap size, e.g. '32g' or '240g' (default: '240g')
  -lm  | -low_memory <yes|no>           Low-memory mode for iCORN2 ('no' default)
  -ls  | -low_space <yes|no>            Use /dev/shm for iCORN2 temp files ('no' default)

  #### Optional AI Insights (OpenAI-Compatible Endpoint):
  -Lep | -llm_endpoint <url>            Chat completions URL (activates AI annotations; redacted from all outputs)
  -Lm  | -llm_model <name>              Model name served at -Lep
  -Lk  | -llm_api_key <key>             Bearer API key (redacted from all outputs)
  -Lcw | -llm_context_window <tokens>   Model context window in tokens (e.g. 128000)
  -Mqa | -multiqc_ai_args <str>         Flags for scripts/multiqc_ai.py (default: '--per-section --builtin')
  -aii | -ai_insights <csv|all|no>      Sphinx AI insight tasks (default: 'all')
  -aipdf | -ai_qc_pdf <yes|no>          Interleave AI commentary slides into <name>_ILRA_QC_commented.pdf ('yes' default)
EOF
			exit 0 ;;
		-options) options_file=${arguments[index]} ;;
		-dry | -dry_run) dry_run=${arguments[index]} ;;
		-y | -non_interactive) non_interactive=${arguments[index]} ;;
		-a | -assembly) assembly=${arguments[index]} ;;
		-o | -output) output=${arguments[index]} ;;
		-n | -name) name=${arguments[index]} ;;
		-I | -illumina_reads) illumina_reads=${arguments[index]} ;;
		-C | -correction_illumina_reads) correction_illumina_reads=${arguments[index]} ;;
		-c | -corrected_reads) corrected_reads=${arguments[index]} ;;
		-rlr | -raw_long_reads) raw_long_reads=${arguments[index]} ;;
		-L | -long_reads_technology) long_reads_technology=${arguments[index]} ;;
		-r | -reference) reference=${arguments[index]} ;;
		-g | -gff_file) gff_file=${arguments[index]} ;;
		-faa | -ref_proteome) ref_proteome=${arguments[index]} ;;
		-Hr | -host_reference) host_reference=${arguments[index]} ;;
		-Haf | -host_min_aligned_frac) host_min_aligned_frac=${arguments[index]} ;;
		-T | -taxon_id) taxon_id=${arguments[index]} ;;
		-m | -mode) mode=${arguments[index]} ;;
		-D | -databases) databases=${arguments[index]} ;;
		-d | -debug_step) debug_step=${arguments[index]} ;;
		-Es | -end_step) end_step=${arguments[index]} ;;
		-qr | -qc_reads) qc_reads=${arguments[index]} ;;
		-f | -filter_contig_size) filter_contig_size=${arguments[index]} ;;
		-S2e | -step2a_engine) step2a_engine=${arguments[index]} ;;
		-S2t | -step2a_auto_mb) step2a_auto_mb=${arguments[index]} ;;
		-MbW | -megablast_word_size) megablast_word_size=${arguments[index]} ;;
		-Mbe | -megablast_evalue) megablast_evalue=${arguments[index]} ;;
		-MbF | -megablast_dust) megablast_dust=${arguments[index]} ;;
		-Mbb | -blast_batch_size) blast_batch_size=${arguments[index]} ;;
		-Ol | -overlap_length) overlap_length=${arguments[index]} ;;
		-Oi | -overlap_identity) overlap_identity=${arguments[index]} ;;
		-Of | -overlap_fraction) overlap_fraction=${arguments[index]} ;;
		-Cd | -contained_end_deviation) contained_end_deviation=${arguments[index]} ;;
		-Od | -overlap_end_deviation) overlap_end_deviation=${arguments[index]} ;;
		-Sa | -step2b_aligner) step2b_aligner=${arguments[index]} ;;
		-R | -range_insert_size) range_insert_size=${arguments[index]} ;;
		-F | -filter_using_illumina) filter_using_illumina=${arguments[index]} ;;
		-Ncr | -notcovered_ratio_threshold) notcovered_ratio_threshold=${arguments[index]} ;;
		-Mc | -merging_coverage_threshold) merging_coverage_threshold=${arguments[index]} ;;
		-Md | -merging_coverage_deviation) merging_coverage_deviation=${arguments[index]} ;;
		-Mts | -merging_two_sided) merging_two_sided=${arguments[index]} ;;
		-As | -abacas2_split) abacas2_split=${arguments[index]} ;;
		-Ab | -abacas2_blast) abacas2_blast=${arguments[index]} ;;
		-Aco | -abacas_check_overlap) abacas_check_overlap=${arguments[index]} ;;
		-Ace | -abacas_max_contig_end) abacas_max_contig_end=${arguments[index]} ;;
		-Aml | -abacas_min_length) abacas_min_length=${arguments[index]} ;;
		-Ami | -abacas_min_identity) abacas_min_identity=${arguments[index]} ;;
		-Acmp | -abacas_comparison) abacas_comparison=${arguments[index]} ;;
		-Aws | -abacas_word_size) abacas_word_size=${arguments[index]} ;;
		-Asc | -abacas_split_contigs) abacas_split_contigs=${arguments[index]} ;;
		-Ags | -abacas_gap_size) abacas_gap_size=${arguments[index]} ;;
		-p | -pilon) pilon=${arguments[index]} ;;
		-Pe | -polisher_engine) polisher_engine=${arguments[index]} ;;
		-S4g | -polishing_guard) polishing_guard=${arguments[index]} ;;
		-Pc | -polisher_caller) polisher_caller=${arguments[index]} ;;
		-S4a | -step4_aligner) step4_aligner=${arguments[index]} ;;
		-S4r | -step4_reorder) step4_reorder=${arguments[index]} ;;
		-i | -iterations_polishing) iterations_polishing=${arguments[index]} ;;
		-P | -parts_icorn2_split) parts_icorn2_split=${arguments[index]} ;;
		-Iwa | -icorn2_whole_snpomatic) icorn2_whole_snpomatic=${arguments[index]} ;;
		-Izs | -icorn2_zero_var_skip) icorn2_zero_var_skip=${arguments[index]} ;;
		-Icf | -icorn2_skip_converged) icorn2_skip_converged=${arguments[index]} ;;
		-Ies | -icorn2_early_stop) icorn2_early_stop=${arguments[index]} ;;
		-Ifs | -icorn2_fragment_size) icorn2_fragment_size=${arguments[index]} ;;
		-Imq | -icorn2_min_qual) icorn2_min_qual=${arguments[index]} ;;
		-Ims | -icorn2_max_contig_size) icorn2_max_contig_size=${arguments[index]} ;;
		-BtX | -bowtie2_maxins) bowtie2_maxins=${arguments[index]} ;;
		-Bta | -bowtie2_extra_args) bowtie2_extra_args=${arguments[index]} ;;
		-Pfx | -pilon_fix) pilon_fix=${arguments[index]} ;;
		-s | -seq_circularize) seq_circularize=${arguments[index]} ;;
		-S5t | -step5_trim_overlaps) step5_trim_overlaps=${arguments[index]} ;;
		-S5o | -step5_rotate_origin) step5_rotate_origin=${arguments[index]} ;;
		-S5b | -step5_bait_organelles) step5_bait_organelles=${arguments[index]} ;;
		-S5d | -step5_max_depth) step5_max_depth=${arguments[index]} ;;
		-Wmk | -winnowmap_kmer) winnowmap_kmer=${arguments[index]} ;;
		-Wmd | -winnowmap_distinct) winnowmap_distinct=${arguments[index]} ;;
		-Cdt | -circlator_data_type) circlator_data_type=${arguments[index]} ;;
		-Cmi | -circlator_min_id) circlator_min_id=${arguments[index]} ;;
		-Cml | -circlator_min_len) circlator_min_len=${arguments[index]} ;;
		-k | -kraken2_databases) kraken2_databases=${arguments[index]} ;;
		-Kd | -kraken2_use_daemon) kraken2_use_daemon=${arguments[index]} ;;
		-Kkd | -kraken2_keep_daemon) kraken2_keep_daemon=${arguments[index]} ;;
		-Kcf | -kraken2_confidence) kraken2_confidence=${arguments[index]} ;;
		-Kku | -kraken2_keep_unclassified) kraken2_keep_unclassified=${arguments[index]} ;;
		-Kpr | -kraken2_protect_evidence) kraken2_protect_evidence=${arguments[index]} ;;
		-q | -quality_assessment) quality_assessment=${arguments[index]} ;;
		-Q | -busco_db) busco_db=${arguments[index]} ;;
		-Bp | -busco_predictor) busco_predictor=${arguments[index]} ;;
		-Sv | -structural_variants) structural_variants=${arguments[index]} ;;
		-e | -ending_telomere_seq_1) ending_telomere_seq_1=${arguments[index]} ;;
		-E | -ending_telomere_seq_2) ending_telomere_seq_2=${arguments[index]} ;;
		-Tw | -telomere_window) telomere_window=${arguments[index]} ;;
		-Tap | -tapestry_extra_motifs) tapestry_extra_motifs=${arguments[index]} ;;
		-Ngs | -ngenomesyn_min_len) ngenomesyn_min_len=${arguments[index]} ;;
		-excel | -convert_tables_excel) convert_tables_excel=${arguments[index]} ;;
		-Ti | -tidy | -tidy_tmp_files) tidy_tmp_files=${arguments[index]} ;;
		-Tr | -tidy_report_files) tidy_report_files=${arguments[index]} ;;
		-S7b | -step7_reuse_bams) step7_reuse_bams=${arguments[index]} ;;
		-S7d | -step7_max_depth) step7_max_depth=${arguments[index]} ;;
		-S7p | -step7_parallel) step7_parallel=${arguments[index]} ;;
		-S7c | -step7_read_concordance) step7_read_concordance=${arguments[index]} ;;
		-S7k | -step7_kmer_qv) step7_kmer_qv=${arguments[index]} ;;
		-cG | -compression_level) compression_level=${arguments[index]} ;;
		-t | -threads) threads=${arguments[index]} ;;
		-b | -block_size) block_size=${arguments[index]} ;;
		-Mdc | -max_depth_illumina) max_depth_illumina=${arguments[index]} ;;
		-Mdl | -max_depth_long) max_depth_long=${arguments[index]} ;;
		-Mj | -java_memory) java_memory=${arguments[index]} ;;
		-lm | -low_memory) low_memory=${arguments[index]} ;;
		-ls | -low_space) low_space=${arguments[index]} ;;
		-Lep | -llm_endpoint) llm_endpoint=${arguments[index]} ;;
		-Lm | -llm_model) llm_model=${arguments[index]} ;;
		-Lk | -llm_api_key) llm_api_key=${arguments[index]} ;;
		-Lcw | -llm_context_window) llm_context_window=${arguments[index]} ;;
		-Mqa | -multiqc_ai_args) multiqc_ai_args=${arguments[index]} ;;
		-aii | -ai_insights) ai_insights=${arguments[index]} ;;
		-aipdf | -ai_qc_pdf) ai_qc_pdf=${arguments[index]} ;;
		*)
			echo "Error: unknown option '$argument'. Run 'ILRA.sh -h' to list valid options."
			exit 1 ;;
	esac
	_arg_pos=$_arg_next
done

copy_options_file_redacted() {
	local src="$1" dest_dir="$2" dest_name="${3:-$(basename "$1")}"
	local dest="$dest_dir/$dest_name"
	mkdir -p "$dest_dir" 2>/dev/null || return 0
	[ "$(readlink -f "$src" 2>/dev/null)" == "$(readlink -f "$dest" 2>/dev/null)" ] && return 0
	sed -E 's/^([[:space:]]*(llm_endpoint|llm_api_key)[[:space:]]*:[[:space:]]*)("[^"]+"|\x27[^\x27]+\x27|[^"#\x27[:space:]][^#]*)(.*)$/\1"" # redacted, set again to rerun with AI/' "$src" > "$dest" 2>/dev/null || true
}

_ilra_read_yaml_kv() {
	local yfile="$1"
	if command -v yq >/dev/null 2>&1; then
		yq -r 'to_entries[] | select(.value != null) | "\(.key)=\(.value)"' "$yfile"
	elif command -v python3 >/dev/null 2>&1; then
		python3 - "$yfile" <<'PY'
import sys, yaml
with open(sys.argv[1], "r", encoding="utf-8") as fh:
    data = yaml.safe_load(fh) or {}
if not isinstance(data, dict):
    sys.exit("Error: YAML root must be a key: value mapping.")
for k, v in data.items():
    if v is None:
        continue
    if isinstance(v, bool):
        v = "yes" if v else "no"
    s = str(v).replace("\n", " ")
    print(f"{k}={s}")
PY
	else
		echo "Error: either 'yq' or 'python3' (with PyYAML) is required to parse -options '$yfile'." >&2
		return 1
	fi
}

##### Load YAML configuration file (lower priority than CLI flags)
if [ -n "$options_file" ]; then
	if [ ! -f "$options_file" ]; then
		echo "Error: YAML configuration file '$options_file' not found."
		exit 1
	fi
	echo -e "\nLoading configuration from YAML file: $options_file\n"
	allowed_yaml_keys=$(sed -n 's/^[[:space:]]*-[^)]*)[[:space:]]*\([a-zA-Z_][a-zA-Z0-9_]*\)=\${arguments\[index\]}.*/\1/p' "$CURRENT_DIR_SCRIPTS/parse_options.sh" | grep -v '^options_file$' | sort -u)
	while IFS='=' read -r key val; do
		[ -z "$key" ] && continue
		[ "$val" = "null" ] && continue
		if ! printf '%s\n' "$allowed_yaml_keys" | grep -qxF -- "$key"; then
			echo "WARNING: ignoring unknown YAML key '$key' in $options_file (see 'ILRA.sh -h' or scripts/config_template.yaml)."
			continue
		fi
		if [ -z "${!key}" ]; then
			printf -v "$key" '%s' "$val"
			export "$key"
		fi
	done < <(_ilra_read_yaml_kv "$options_file")
fi

##### Apply Built-in Defaults
: "${dry_run:=no}"
: "${non_interactive:=no}"
[ ! -t 0 ] && non_interactive="yes"
: "${correction_illumina_reads:=yes}"
: "${long_reads_technology:=pb}"
: "${taxon_id:=5820}"
: "${mode:=light}"
: "${databases:=$ILRA_ROOT/databases}"
: "${debug_step:=all}"
: "${end_step:=none}"
: "${qc_reads:=yes}"
: "${filter_contig_size:=5000}"
: "${host_reference:=}"
: "${host_min_aligned_frac:=0.25}"
: "${ref_proteome:=}"

: "${step2a_engine:=auto}"
: "${step2a_auto_mb:=100}"
: "${megablast_word_size:=40}"
: "${megablast_evalue:=1e-80}"
: "${megablast_dust:=no}"
: "${blast_batch_size:=500000}"
: "${overlap_length:=2000}"
: "${overlap_identity:=99}"
: "${overlap_fraction:=90}"
: "${contained_end_deviation:=50}"
: "${overlap_end_deviation:=50}"
: "${step2b_aligner:=bwa-mem3}"
: "${range_insert_size:=800}"
: "${filter_using_illumina:=yes}"
: "${notcovered_ratio_threshold:=0.10}"
: "${merging_coverage_threshold:=0.50}"
: "${merging_coverage_deviation:=0.10}"
: "${merging_two_sided:=no}"

: "${threads:=40}"
: "${block_size:=5}"
: "${max_depth_illumina:=0}"
: "${max_depth_long:=0}"
: "${java_memory:=240g}"
: "${low_memory:=no}"
: "${low_space:=no}"
: "${compression_level:=6}"

: "${abacas2_split:=0}"
: "${abacas2_blast:=1}"
: "${abacas_check_overlap:=0}"
: "${abacas_max_contig_end:=500}"
: "${abacas_min_length:=1000}"
: "${abacas_min_identity:=98}"
: "${abacas_comparison:=nucmer}"
: "${abacas_word_size:=20}"
: "${abacas_split_contigs:=0}"
: "${abacas_gap_size:=100}"

: "${pilon:=no}"
: "${polisher_engine:=}"
: "${polishing_guard:=warn}"
: "${polisher_caller:=gatk}"
: "${step4_aligner:=bowtie2}"
: "${step4_reorder:=no}"
: "${iterations_polishing:=3}"
: "${parts_icorn2_split:=auto}"
: "${icorn2_whole_snpomatic:=yes}"
: "${icorn2_zero_var_skip:=yes}"
: "${icorn2_skip_converged:=whole}"
: "${icorn2_early_stop:=-1}"
: "${icorn2_fragment_size:=500}"
: "${icorn2_min_qual:=60}"
: "${icorn2_max_contig_size:=60000000}"
: "${bowtie2_maxins:=1200}"
: "${bowtie2_extra_args:=--very-sensitive -N 1 -L 31 --rdg 5,2}"
: "${pilon_fix:=all}"

: "${seq_circularize:=MT|M76611|API}"
: "${step5_trim_overlaps:=yes}"
: "${step5_rotate_origin:=no}"
: "${step5_bait_organelles:=yes}"
: "${step5_max_depth:=250}"
: "${winnowmap_kmer:=15}"
: "${winnowmap_distinct:=0.9998}"
: "${circlator_data_type:=auto}"
: "${circlator_min_id:=95}"
: "${circlator_min_len:=500}"

: "${kraken2_databases:=k2_pluspfp}"
: "${kraken2_use_daemon:=yes}"
: "${kraken2_keep_daemon:=no}"
: "${kraken2_confidence:=0.0}"
: "${kraken2_keep_unclassified:=no}"
: "${kraken2_protect_evidence:=warn}"

: "${quality_assessment:=yes}"
: "${busco_db:=}"
: "${busco_predictor:=metaeuk}"
: "${structural_variants:=no}"
: "${ending_telomere_seq_1:=CCCTAAACCCTAAACCCTAAA}"
: "${ending_telomere_seq_2:=TTTAGGGTTTAGGGTTTAGGG}"
: "${telomere_window:=1000}"
: "${tapestry_extra_motifs:=TTAGGG,CTTATT}"
: "${ngenomesyn_min_len:=5000}"
: "${convert_tables_excel:=yes}"
: "${tidy_tmp_files:=yes}"
: "${tidy_report_files:=yes}"
: "${step7_reuse_bams:=yes}"
: "${step7_max_depth:=50}"
: "${step7_parallel:=yes}"
: "${step7_read_concordance:=yes}"
: "${step7_kmer_qv:=yes}"

: "${llm_endpoint:=}"
: "${llm_model:=}"
: "${llm_api_key:=}"
: "${llm_context_window:=}"
: "${multiqc_ai_args:=--per-section --builtin}"
: "${ai_insights:=all}"
: "${ai_qc_pdf:=yes}"

##### Strict Input Validation (Type, Enum, Shell-Safety & Path Resolution)
_require_yn() {
	local k="$1" v="${!1}"
	case "$v" in
		yes|no) : ;;
		*) echo "Error: '$k' must be 'yes' or 'no' (got '$v')."; exit 1 ;;
	esac
}
_require_uint() {
	local k="$1" v="${!1}"
	if ! [[ "$v" =~ ^[0-9]+$ ]]; then
		echo "Error: '$k' must be a non-negative integer (got '$v')."; exit 1
	fi
}
_require_float() {
	local k="$1" v="${!1}"
	if ! [[ "$v" =~ ^[0-9]+(\.[0-9]+)?([eE][-+]?[0-9]+)?$ ]]; then
		echo "Error: '$k' must be a numeric value (got '$v')."; exit 1
	fi
}
_reject_shell_meta() {
	local k="$1" v="${!1}"
	if [[ "$v" =~ [\;\|\&\`\$\<\>\(\)\\] ]] || [[ "$v" == *$'\n'* ]]; then
		echo "Error: '$k' contains unsafe shell metacharacters."; exit 1
	fi
}

for _yn_key in dry_run non_interactive correction_illumina_reads qc_reads megablast_dust \
	filter_using_illumina merging_two_sided pilon step4_reorder icorn2_whole_snpomatic icorn2_zero_var_skip step5_bait_organelles \
	kraken2_use_daemon kraken2_keep_daemon kraken2_keep_unclassified \
	quality_assessment structural_variants convert_tables_excel tidy_tmp_files tidy_report_files \
	step7_reuse_bams step7_parallel step7_read_concordance step7_kmer_qv low_memory low_space ai_qc_pdf; do
	_require_yn "$_yn_key"
done

if [ -z "$polisher_engine" ]; then
	if [ "$pilon" == "yes" ]; then
		polisher_engine="pilon"
	else
		polisher_engine="icorn2"
	fi
elif [ "$polisher_engine" == "pilon" ]; then
	pilon="yes"
fi

case "$polisher_engine" in
	icorn2|pilon|polypolish) : ;;
	*) echo "Error: 'polisher_engine' (-Pe) must be 'icorn2', 'pilon', or 'polypolish' (got '$polisher_engine')."; exit 1 ;;
esac
case "$polishing_guard" in
	warn|abort|off) : ;;
	*) echo "Error: 'polishing_guard' (-S4g) must be 'warn', 'abort', or 'off' (got '$polishing_guard')."; exit 1 ;;
esac
case "$step2a_engine" in
	auto|blast|minimap2) : ;;
	*) echo "Error: 'step2a_engine' (-S2e) must be 'auto', 'blast', or 'minimap2' (got '$step2a_engine')."; exit 1 ;;
esac
case "$step5_trim_overlaps" in
	yes|all|no) : ;;
	*) echo "Error: 'step5_trim_overlaps' (-S5t) must be 'yes', 'all', or 'no' (got '$step5_trim_overlaps')."; exit 1 ;;
esac
case "$step5_rotate_origin" in
	no|reference|dnaa|auto) : ;;
	*) echo "Error: 'step5_rotate_origin' (-S5o) must be 'no', 'reference', 'dnaa', or 'auto' (got '$step5_rotate_origin')."; exit 1 ;;
esac
case "$kraken2_protect_evidence" in
	warn|yes|no) : ;;
	*) echo "Error: 'kraken2_protect_evidence' (-Kpr) must be 'warn', 'yes', or 'no' (got '$kraken2_protect_evidence')."; exit 1 ;;
esac

case "$icorn2_skip_converged" in
	whole|yes|chunk|no) : ;;
	*) echo "Error: 'icorn2_skip_converged' (-Icf) must be 'whole', 'yes', 'chunk', or 'no' (got '$icorn2_skip_converged')."; exit 1 ;;
esac

for _int_key in filter_contig_size step2a_auto_mb megablast_word_size blast_batch_size overlap_length \
	contained_end_deviation overlap_end_deviation range_insert_size \
	abacas2_split abacas2_blast abacas_check_overlap abacas_max_contig_end abacas_min_length \
	abacas_min_identity abacas_word_size abacas_split_contigs abacas_gap_size \
	iterations_polishing icorn2_fragment_size icorn2_min_qual \
	icorn2_max_contig_size bowtie2_maxins step5_max_depth winnowmap_kmer circlator_min_id circlator_min_len \
	telomere_window ngenomesyn_min_len step7_max_depth threads block_size max_depth_illumina max_depth_long; do
	_require_uint "$_int_key"
done

if [[ "$parts_icorn2_split" != "auto" ]] && ! [[ "$parts_icorn2_split" =~ ^[0-9]+$ ]]; then
	echo "Error: 'parts_icorn2_split' (-P) must be 'auto' or a non-negative integer (got '$parts_icorn2_split')."; exit 1
fi
if [[ "$icorn2_early_stop" != "-1" ]] && ! [[ "$icorn2_early_stop" =~ ^[0-9]+$ ]]; then
	echo "Error: 'icorn2_early_stop' (-Ies) must be -1 (disabled) or a non-negative integer (got '$icorn2_early_stop')."; exit 1
fi
case "$polisher_caller" in
	gatk|bcftools) : ;;
	*) echo "Error: 'polisher_caller' (-Pc) must be 'gatk' or 'bcftools' (got '$polisher_caller')."; exit 1 ;;
esac
case "$step4_aligner" in
	bowtie2|bwa-mem3|bwa-mem2|bwa) : ;;
	*) echo "Error: 'step4_aligner' (-S4a) must be 'bowtie2', 'bwa-mem3', 'bwa-mem2', or 'bwa' (got '$step4_aligner')."; exit 1 ;;
esac

case "$compression_level" in
	[1-9]) : ;;
	*) echo "Error: -cG/-compression_level must be an integer from 1 to 9 (got '$compression_level')."; exit 1 ;;
esac

case "$step2b_aligner" in
	bwa-mem3|bwa-mem2|bwa|bowtie2|auto) : ;;
	*) echo "Error: -Sa/-step2b_aligner must be 'bwa-mem3', 'bwa-mem2', 'bwa', 'bowtie2', or 'auto' (got '$step2b_aligner')."; exit 1 ;;
esac

for _flt_key in host_min_aligned_frac megablast_evalue overlap_identity overlap_fraction notcovered_ratio_threshold \
	merging_coverage_threshold merging_coverage_deviation winnowmap_distinct kraken2_confidence; do
	_require_float "$_flt_key"
done

[ -n "$llm_context_window" ] && _require_uint llm_context_window
if ! [[ "$java_memory" =~ ^[0-9]+[gGmM]$ ]]; then
	echo "Error: 'java_memory' (-Mj) must look like '16g' or '240g' (got '$java_memory')."; exit 1
fi

case "$mode" in
	light|taxon|blast|both) : ;;
	*) echo "Error: 'mode' (-m) must be 'light', 'taxon', 'blast', or 'both' (got '$mode')."; exit 1 ;;
esac
case "$long_reads_technology" in
	pb|ont) : ;;
	*) echo "Error: 'long_reads_technology' (-L) must be 'pb' or 'ont' (got '$long_reads_technology')."; exit 1 ;;
esac
case "$abacas_comparison" in
	nucmer|promer) : ;;
	*) echo "Error: 'abacas_comparison' (-Acmp) must be 'nucmer' or 'promer' (got '$abacas_comparison')."; exit 1 ;;
esac
case "$abacas_check_overlap" in
	0|1) : ;;
	*) echo "Error: 'abacas_check_overlap' (-Aco) must be 0 or 1 (got '$abacas_check_overlap')."; exit 1 ;;
esac
case "$abacas2_blast" in
	0|1) : ;;
	*) echo "Error: 'abacas2_blast' (-Ab) must be 0 or 1 (got '$abacas2_blast')."; exit 1 ;;
esac
case "$abacas_split_contigs" in
	0|1) : ;;
	*) echo "Error: 'abacas_split_contigs' (-Asc) must be 0 or 1 (got '$abacas_split_contigs')."; exit 1 ;;
esac
if [ "$abacas_min_identity" -gt 99 ]; then
	echo "Error: 'abacas_min_identity' (-Ami) must be <= 99 (got '$abacas_min_identity')."; exit 1
fi
case "$busco_predictor" in
	metaeuk|miniprot|augustus) : ;;
	*) echo "Error: 'busco_predictor' (-Bp) must be 'metaeuk', 'miniprot', or 'augustus' (got '$busco_predictor')."; exit 1 ;;
esac
case "$circlator_data_type" in
	auto|pacbio-raw|pacbio-corrected|nanopore-raw|nanopore-corrected) : ;;
	*) echo "Error: 'circlator_data_type' (-Cdt) must be 'auto', 'pacbio-corrected', 'nanopore-corrected', 'pacbio-raw', or 'nanopore-raw'."; exit 1 ;;
esac

_step_rank() {
	case "$1" in
		all|step0) echo 0 ;;
		step1) echo 1 ;;
		step2a) echo 2 ;;
		step2b) echo 3 ;;
		step3) echo 4 ;;
		step4|step4i) echo 5 ;;
		step5) echo 6 ;;
		step6) echo 7 ;;
		step7) echo 8 ;;
		none) echo 99 ;;
		*) echo -1 ;;
	esac
}
if [ "$(_step_rank "$debug_step")" -lt 0 ]; then
	echo "Error: invalid 'debug_step' (-d): '$debug_step'."; exit 1
fi
if [ "$end_step" = "all" ] || [ "$(_step_rank "$end_step")" -lt 0 ]; then
	echo "Error: invalid 'end_step' (-Es): '$end_step'."; exit 1
fi
if [ "$end_step" != "none" ] && [ "$(_step_rank "$end_step")" -lt "$(_step_rank "$debug_step")" ]; then
	echo "Error: 'end_step' ($end_step) precedes 'debug_step' ($debug_step)."; exit 1
fi

for _safe_key in bowtie2_extra_args multiqc_ai_args pilon_fix ending_telomere_seq_1 ending_telomere_seq_2 tapestry_extra_motifs busco_db taxon_id; do
	_reject_shell_meta "$_safe_key"
done

##### Required Paths, ENA/SRA Accession Detection & Normalization
if [ -z "$assembly" ]; then
	echo "Error: input assembly (-a / assembly:) was not provided. Run 'ILRA.sh -h' for usage."
	exit 1
fi
if [ -z "$output" ]; then
	echo "Error: output directory (-o / output:) was not provided. Run 'ILRA.sh -h' for usage."
	exit 1
fi

_abs_path() {
	local p="$1"
	[ -z "$p" ] && return 0
	[[ "$p" == /* ]] && printf '%s' "$p" || printf '%s/%s' "$PWD" "$p"
}
_is_ena_sra_acc() {
	local s="$1"
	[[ "$s" =~ ^((SRR|ERR|DRR|SRS|ERS|DRS|SRX|ERX|DRX|SRP|ERP|DRP|SAMN|SAMEA|SAMD|PRJNA|PRJEB|PRJDB)[0-9]+)(,((SRR|ERR|DRR|SRS|ERS|DRS|SRX|ERX|DRX|SRP|ERP|DRP|SAMN|SAMEA|SAMD|PRJNA|PRJEB|PRJDB)[0-9]+))*$ ]]
}

assembly=$(_abs_path "$assembly")
output=$(_abs_path "$output")
output=$(printf '%s' "$output" | sed -E 's#/{2,}#/#g; s#([^/])/+$#\1#')

illumina_reads_is_acc=0
if [ -n "$illumina_reads" ]; then
	_cand_ill=$(_abs_path "$illumina_reads")
	if [ ! -f "${_cand_ill}_1.fastq.gz" ] && [ ! -f "${_cand_ill}_1.fq.gz" ] && _is_ena_sra_acc "$illumina_reads"; then
		illumina_reads_is_acc=1
	else
		illumina_reads="$_cand_ill"
	fi
fi

corrected_reads_is_acc=0
if [ -n "$corrected_reads" ]; then
	_cand_cor=$(_abs_path "$corrected_reads")
	if [ ! -f "$_cand_cor" ] && _is_ena_sra_acc "$corrected_reads"; then
		corrected_reads_is_acc=1
	else
		corrected_reads="$_cand_cor"
	fi
fi

raw_long_reads_is_acc=0
if [ -n "$raw_long_reads" ]; then
	_cand_raw=$(_abs_path "$raw_long_reads")
	if [ ! -f "$_cand_raw" ] && _is_ena_sra_acc "$raw_long_reads"; then
		raw_long_reads_is_acc=1
	else
		raw_long_reads="$_cand_raw"
	fi
fi

[ -n "$reference" ] && reference=$(_abs_path "$reference")
[ -n "$gff_file" ]  && gff_file=$(_abs_path "$gff_file")
[ -n "$ref_proteome" ] && ref_proteome=$(_abs_path "$ref_proteome")
[ -n "$host_reference" ] && host_reference=$(_abs_path "$host_reference")
[ -n "$databases" ] && databases=$(_abs_path "$databases")

if [ -z "$name" ]; then
	name=$(basename "$assembly" | sed -E 's/\.(fasta|fa|fna)(\.gz)?$//; s/\.gz$//; s/[^A-Za-z0-9_.-]/_/g')
fi
if ! [[ "$name" =~ ^[A-Za-z0-9_.-]+$ ]]; then
	echo "Error: 'name' (-n) may only contain letters, digits, '_', '.', and '-' (got '$name')."; exit 1
fi

if [ "$abacas2_split" -eq 0 ]; then
	abacas2_split=$block_size
fi

if [ "$correction_illumina_reads" == "yes" ] && [ -z "$illumina_reads" ]; then
	echo "Error: correction_illumina_reads is 'yes' but no illumina_reads (-I) were provided. Pass '-C no' to run without Illumina reads."
	exit 1
fi

##### Configure Optional LLM Environment Variables
if [ -n "$llm_endpoint" ]; then
	# Auto-normalize bare base URLs (e.g. http://host:port, http://host:port/, http://host:port/v1) to .../v1/chat/completions
	_lep_trim="${llm_endpoint%/}"
	if [[ "$_lep_trim" =~ ^https?://[^/]+$ ]]; then
		llm_endpoint="${_lep_trim}/v1/chat/completions"
	elif [[ "$_lep_trim" =~ ^https?://[^/]+(/api)?/v1$ ]]; then
		llm_endpoint="${_lep_trim}/chat/completions"
	else
		llm_endpoint="$_lep_trim"
	fi
	# TODO(security): Local/HPC inference servers (Ollama, vLLM, llama.cpp) commonly listen on plaintext HTTP over localhost or cluster-internal networks; warn when non-HTTPS non-loopback URLs are used.
	if [[ "$llm_endpoint" == http://* ]] && [[ ! "$llm_endpoint" =~ ^http://(localhost|127\.0\.0\.1)(:|/) ]]; then
		echo "WARNING: llm_endpoint uses plaintext HTTP over a non-loopback address; prefer HTTPS or an SSH tunnel when sending an API key."
	fi
	export LLM_ENDPOINT="$llm_endpoint"
	export LLM_MODEL="$llm_model"
	export LLM_API_KEY="${llm_api_key:-dummy}"
	[ -n "$llm_context_window" ] && export LLM_CONTEXT_WINDOW="$llm_context_window"
else
	unset LLM_ENDPOINT LLM_MODEL LLM_API_KEY LLM_CONTEXT_WINDOW
fi

##### Legacy Variable Aliases for Internal Compatibility
dir="$output"
cores="$threads"
correctedReads="$corrected_reads"
illuminaReads="$illumina_reads"
perform_correction="$correction_illumina_reads"
seqs_circl="$seq_circularize"
number_iterations_icorn="$iterations_polishing"
contigs_threshold_size="$filter_contig_size"
contigs_illumina_filter="$filter_using_illumina"
InsertsizeRange="$range_insert_size"
taxonid="$taxon_id"
telomere_seq_1="$ending_telomere_seq_1"
telomere_seq_2="$ending_telomere_seq_2"
seq_technology="$long_reads_technology"
low_mem="$low_memory"
low_spa="$low_space"
debug="$debug_step"
blocks_size="$block_size"
quality_step="$quality_assessment"
quality_step_busco_db="$busco_db"
quast_sv="$structural_variants"

if [ "$seq_technology" == "ont" ]; then
	long_reads_quast_mode="ont2d"
else
	long_reads_quast_mode="pacbio"
fi
if [ -z "$reference" ]; then
	doAbacas2=0
else
	doAbacas2=1
fi
if [ "$quast_sv" == "yes" ]; then
	quast_sv_flag=""
else
	quast_sv_flag="--no-sv"
fi

java_mem_num=${java_memory%[gGmM]}
java_mem_unit=${java_memory: -1}
if [[ "$java_mem_unit" == "m" || "$java_mem_unit" == "M" ]]; then
	java_mem_mb=$java_mem_num
else
	java_mem_mb=$(( java_mem_num * 1024 ))
fi
[ "$java_mem_mb" -lt 256 ] && java_mem_mb=256 && java_memory="256m"
java_xms_mb=$(( java_mem_mb / 4 ))
[ "$java_xms_mb" -gt 4096 ] && java_xms_mb=4096
[ "$java_xms_mb" -lt 128 ] && java_xms_mb=128
[ "$java_xms_mb" -gt "$java_mem_mb" ] && java_xms_mb=$java_mem_mb
export _JAVA_OPTIONS="-Xms${java_xms_mb}m -Xmx${java_memory}"
export POLISHER_CALLER="$polisher_caller"
export STEP4_ALIGNER="$step4_aligner"
export STEP4_REORDER="$step4_reorder"
export ICORN2_WHOLE_SNPOMATIC="$icorn2_whole_snpomatic"
export ICORN2_ZERO_VAR_SKIP="$icorn2_zero_var_skip"
export ICORN2_SKIP_CONVERGED="$icorn2_skip_converged"
export ICORN2_EARLY_STOP="$icorn2_early_stop"
export ICORN2_MIN_QUAL="$icorn2_min_qual"
export ICORN2_MAX_CONTIG_SIZE="$icorn2_max_contig_size"
export ICORN2_COMPRESSION_LEVEL="$compression_level"
export COMPRESSION_LEVEL="$compression_level"
export BOWTIE2_MAXINS="$bowtie2_maxins"
export BOWTIE2_EXTRA_ARGS="$bowtie2_extra_args"
export PILON_FIX="$pilon_fix"
export illumina_reads_is_acc corrected_reads_is_acc raw_long_reads_is_acc
export name telomere_seq_1 telomere_seq_2 debug quality_step compression_level step2b_aligner blast_batch_size
export polisher_engine polishing_guard polisher_caller step4_aligner step4_reorder parts_icorn2_split icorn2_whole_snpomatic icorn2_zero_var_skip icorn2_skip_converged icorn2_early_stop step2a_engine step2a_auto_mb step5_trim_overlaps step5_rotate_origin step5_bait_organelles step5_max_depth kraken2_protect_evidence step7_reuse_bams step7_max_depth step7_parallel step7_read_concordance step7_kmer_qv max_depth_illumina max_depth_long host_reference host_min_aligned_frac ref_proteome
