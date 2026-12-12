# ILRA v2.0 — Improvement of Long Read Assemblies

**ILRA** is an automated pipeline to curate, merge overlaps, order scaffolds, polish homopolymer/STR errors, circularize organelles, decontaminate, and evaluate long-read *de novo* genome assemblies (PacBio / Oxford Nanopore), originally developed and benchmarked across *Plasmodium falciparum*, *Trypanosoma brucei*, *Leptosphaeria* spp., and *Homo sapiens* up to 1 Gbp.

---

## Key Highlights in ILRA v2.0

1. **YAML Configuration + CLI Override + Dry-Run + ENA/SRA Auto-Download:**
   - Run entire workflows reproducibly from a heavily documented YAML file (`ILRA.sh -options your_config.yaml`), modeled on [`reanalyzerGSE`](https://github.com/BioinfoIPBLN/reanalyzerGSE).
   - Strict precedence (`CLI flags > YAML file > built-in defaults`), unknown-key validation, `-dry | -dry_run` pre-flight validation (including ENA metadata preview), and direct public ENA/SRA accession support (`-I ERR204288`, `-c SRR...`).
   - Full provenance (`provenance/run_parameters_latest.yaml`, `run_history.tsv`, `step_times.tsv`, `tool_versions.txt`, `R_packages.txt`, `reference_checksums.tsv`).
2. **Full Parameter Exposure Across All Steps:**
   - Every previously hardcoded threshold in Steps 1–7 is exposed on both the CLI and YAML (`contained_end_deviation`, `overlap_end_deviation`, `notcovered_ratio_threshold`, `merging_two_sided`, `abacas_check_overlap`, `abacas_max_contig_end`, `abacas_gap_size`, `icorn2_fragment_size`, `icorn2_min_qual`, `bowtie2_maxins`, `telomere_window`, `busco_predictor`, `-cG | -compression_level`, etc.).
3. **Benchmarked Tool Modernizations & Scalability Upgrades (`100%` Assembly Parity):**
   - **Modern `BLAST+` (`blastn -task megablast -mt_mode 1` + `BATCH_SIZE=500000`):** Replaces legacy 2011 `blast-legacy` (`megablast`/`formatdb`) without GNU `parallel` contig splitting—**`1.6×` faster** and **100% identical** overlap/containment detection.
   - **`bwa-mem3` in Step 2b:** Replaces legacy 2011 `SMALT`—**`6.3×` faster** (`39 s` vs. `246 s` on `12.1M` *P. falciparum* read pairs) with **100% header + single-base assembly parity** and automatic fallback (`bwa-mem2` / `bwa` / `bowtie2 --very-sensitive-local`).
   - **Streaming `ILRA.findoverlaps_ver3.pl`:** Cuts Step 2b peak RAM **23×** and runtime **1.7–3.3×**, with deterministic `sort keys` contig merging.
   - **Patched `zlib` + 64-bit OpenMP `snp-o-matic` (`findknownsnps`) + Adaptive Step 4 `iCORN2` (`-P auto`, `-Iwa yes`, `-Izs yes`, `-Icf whole`, `-Ies`, `-Pc gatk|bcftools`, `-S4a bowtie2|bwa-mem3`, `-S4r yes|no`):** Streams `.fastq.gz` natively with multi-threaded 70-bit lane bitmasks (`--pileup_v2 --threads`, **100% byte-identical pileups**, **`4.6×` faster**, **`3.4×` less RAM**, **0 GB temp FASTQ/pileup disk**), merges per-chunk VCFs into a single concurrent `Ref || Qry` whole-assembly `snp-o-matic` pass (`-Iwa yes`), replaces intermediate `out.bam` + Apache Spark `MarkDuplicatesSpark` + `Picard CreateSequenceDictionary` with single-pass streaming `samtools fixmate -m | sort | markdup` + `samtools dict` (**100% byte-identical output**, **`8.8×` less peak RAM**), eliminates 32-bit `uint` overflow on chromosomes `>61.36 Mbp`, auto-balances multi-contig assemblies (`-P auto`), short-circuits zero-variant chunks (`-Izs yes`) and converged trailing rounds (`-Icf whole`, or per-chunk `-Icf yes`), and optionally enables strict thread-count-invariant `Bowtie2 --reorder` (`-S4r yes`), `bcftools` haploid calling (`-Pc bcftools`), `bwa-mem3` mapping (`-S4a bwa-mem3`), or early convergence stopping (`-Ies 0`).
   - **Two-Stage Competitive Organelle Baiting (`-S5b yes`, `-S5d 250`) & Shared Step 7 `bwa-mem3` + `minimap2` BAMs + Parallel QC DAG (`-S7b yes`, `-S7d 50`, `-S7p yes`):** Baits organelle-candidate long reads via downweighted `Winnowmap -W -x` PAF mapping before competitive whole-assembly `Winnowmap -ax` (retaining longest organelle reads up to `-S5d` depth for `Circlator`), pre-aligns reads once via `bwa-mem3` + `minimap2` (with configurable evaluation depth cap `-S7d 50` matching `Tapestry` and `O(1)`-interval `QUAST` `.cov` binning) for `QUAST --bam/--ref-bam` with indexed SQLite `Tapestry`, runs independent Step 7 QC branches concurrently (`QUAST+Tapestry` || `BUSCO+BlobTools` || `SyRI/NGenomeSyn`), and supports optional post-Step-0 deterministic read-depth caps (`-Mdc`, `-Mdl`).
   - **Kraken2 `>=2.17.1` `k2` Daemon Mode:** Replaces manual `/dev/shm` copying with `k2 classify --use-daemon` and scoped daemon cleanup.
   - **Zero `.sam` Storage & Unified `-cG` Compression (`1`–`9`, default `6`):** Streams directly to BAM/CRAM across all steps, gzips intermediate FASTAs when `-Ti yes` (`tidy_tmp_files`), and relinks HTML report downloads (`relink_archived_report.py`).
4. **Standalone Read-QC-Only, Interactive Sphinx `final_report.html`, Multi-Page QC PDF, Self-Contained IGV & ACT:**
   - Evaluates paired Illumina reads and long reads **without ever trimming or modifying input reads**.
   - Generates a collapsible Sphinx (`sphinxdoc`) `final_report.html` with full-text search, General Index, diagnostic `.. warning::` / `.. note::` callouts, nested drawers, dual TSV + `.xlsx` downloads, `<name>_ILRA_QC_summary.pdf`, **self-contained offline `<name>_IGV_viewer.html`** (`igv-reports`, plus `<name>_igv_session.xml` and `igvShinyApp.R`), and **self-contained offline `<name>_ACT_viewer.html`** (plus `3.ABACAS2/launch_ACT.sh` for Sanger `artemis`/`act`).
5. **Optional OpenAI-Compatible AI Insights & Commented QC PDF:**
   - Supports any `/v1/chat/completions` server (Ollama, vLLM, llama.cpp, OpenAI) via `-Lep` and `-Lm`, injecting inline `🤖` Sphinx insights, MultiQC summaries, and landscape AI commentary slides (`<name>_ILRA_QC_commented.pdf`) while redacting endpoints and API keys from all outputs.
6. **Apptainer-First Deployment (+ Single-Env Conda Fallback):**
   - Build once from `external_software/installation/ILRA.def` (with pinned `/ILRA/COMMIT` & `/ILRA/BUILD_REF`) into `ILRA.sif`, or use the single-environment `external_software/ILRA/ILRA_env.yml` fallback.

---

## Installation

### Option A — Apptainer Container (Recommended)

```bash
export APPTAINER_MKSQUASHFS_ARGS='-comp xz -b 1M -Xbcj x86'
apptainer build ILRA.sif external_software/installation/ILRA.def 2>&1 | tee ILRA.sif.build.log
```

### Option B — Unified Single-Environment Conda Fallback

```bash
bash external_software/ILRA/ILRA_installation.sh
source external_software/ILRA/path_to_source
```

*(External Kraken2 and NCBI FCS BLAST databases for `-m taxon|blast|both` are staged directly from Ben Langmead's AWS `k2` index suite and NCBI FTP via `bash scripts/download_databases.sh -D /path/to/databases --preset pluspfp_16gb` and passed via `-D /path/to/databases`.)*

---

## Quick Start

### 1. Copy and edit the YAML configuration template
```bash
cp scripts/config_template.yaml my_run.yaml
```

### 2. Validate inputs (including ENA/SRA accessions), databases, and tools (`-dry`)
```bash
# Via Apptainer (recommended):
apptainer exec -B /path/to/data:/path/to/data ILRA.sif ILRA.sh -options my_run.yaml -dry yes

# Or directly with activated Conda fallback environment:
./ILRA.sh -options test_data/options_test.yaml -dry yes
```

### 3. Execute on bundled `test_data` (CLI flags override YAML values)
```bash
# Via Apptainer (recommended):
apptainer exec -B "$PWD":"$PWD" ILRA.sif ILRA.sh -options test_data/options_test.yaml -o "$PWD/ILRA_test_out" -t 8

# Or directly:
./ILRA.sh -options test_data/options_test.yaml -o /path/to/ILRA_test_out -t 8
```

### 4. Optional AI Insights & AI-Commented QC PDF
```bash
./ILRA.sh -options my_run.yaml \
  -Lep http://127.0.0.1:8000/v1/chat/completions \
  -Lm Qwen3-32B \
  -aii all -aipdf yes
```

Run `./ILRA.sh -h` or inspect `scripts/config_template.yaml` for full documentation of all parameters.

---

## Citation & License

Ruiz J.L., Reimering S., Escobar-Prieto J.D., Brancucci N.M.B., Echeverry D.F., Abdi A.I., Marti M., Gómez-Díaz E., & Otto T.D. (2023). *From contigs towards chromosomes: automatic improvement of long read assemblies (ILRA).* **Briefings in Bioinformatics**, 24(4), bbad248. https://doi.org/10.1093/bib/bbad248 — Licensed under GNU GPL v3.0.
