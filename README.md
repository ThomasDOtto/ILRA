# ILRA v2.0: Improvement of Long Read Assemblies

ILRA is an automated pipeline that curates, merges terminal overlaps, orders scaffolds, polishes homopolymer and STR errors, circularizes organelles, decontaminates sequences, and evaluates long-read *de novo* genome assemblies from PacBio or Oxford Nanopore reads. It was originally developed and benchmarked on *Plasmodium falciparum*, *Trypanosoma brucei*, *Leptosphaeria* spp., and *Homo sapiens* assemblies up to 1 Gbp.

## What changed in ILRA v2.0

### Configuration, dry-run checks, ENA/SRA input, and provenance

Entire runs can be configured from one documented YAML file (`ILRA.sh -options your_config.yaml`), following the layout of [`reanalyzerGSE`](https://github.com/BioinfoIPBLN/reanalyzerGSE). CLI flags override values in the YAML file, which override built-in defaults. Unknown CLI flags stop the run, unknown YAML keys print a warning, `-dry | -dry_run` checks inputs, databases, tools, and ENA metadata without writing to the output folder, and `-I`, `-c`, and `-rlr` accept public ENA or SRA accessions (`-I ERR204288`, `-c SRR...`) alongside local files.

Every run records `provenance/run_parameters_latest.yaml`, `run_history.tsv`, `step_times.tsv`, `tool_versions.txt`, `R_packages.txt`, `python_packages.txt`, and `reference_checksums.tsv`. Previously hardcoded thresholds across Steps 0 through 7 are exposed on both the CLI and YAML, including `contained_end_deviation`, `overlap_end_deviation`, `notcovered_ratio_threshold`, `merging_two_sided`, `abacas_check_overlap`, `abacas_max_contig_end`, `abacas_gap_size`, `icorn2_fragment_size`, `icorn2_min_qual`, `bowtie2_maxins`, `telomere_window`, `busco_predictor`, and `-cG | -compression_level`.

### Tool updates and performance (`100%` assembly parity)

On the bundled `test_data` run (16 threads, `-m light`), runtime drops from `828.0 s` in v1.5.3 to `178.9 s` (`4.63x` faster) with a byte-identical `test.ILRA.fasta`. On full *P. falciparum* `PfKE07` (32 threads, `-m both`, `23 Mbp`, `12.1M` Illumina pairs + PacBio RSII), runtime drops from `4.80 h` to `48.2 min` (`5.98x` faster) and peak RAM drops from `52.5 GB` (`72.1 GB` under Spark) to `8.29 GB`.

- Step 2a uses `BLAST+ 2.17.0+` (`blastn -task megablast -mt_mode 1` with `BATCH_SIZE=500000`) in place of 2011 `blast-legacy` (`megablast`/`formatdb`) and GNU `parallel` contig splitting (`1.6x` faster, `100%` identical overlap and containment calls).
- Step 2b uses `bwa-mem3` in place of 2011 `SMALT` (`6.3x` faster, `39 s` vs `246 s` on `12.1M` *P. falciparum* read pairs, `100%` header and single-base assembly parity), with automatic fallback to `bwa-mem2`, `bwa`, or `bowtie2 --very-sensitive-local`. `ILRA.findoverlaps_ver3.pl` streams `samtools depth`, cutting Step 2b peak RAM `23x` and runtime `1.7x` to `3.3x`, and sorts contig keys for deterministic merging.
- Step 4 patches `snp-o-matic` (`findknownsnps`) for native `zlib` `.fastq.gz` streaming, 64-bit coordinates (removing 32-bit `uint` overflow on chromosomes `>61.36 Mbp`), and OpenMP 70-bit lane-bitmask pileups (`--pileup_v2 --threads`, `100%` byte-identical pileups, `4.6x` faster, `3.4x` less RAM, `0 GB` temporary FASTQ or pileup disk). `iCORN2` merges chunk VCFs into one concurrent `Ref || Qry` whole-assembly `snp-o-matic` pass (`-Iwa yes`), replaces intermediate `out.bam`, Apache Spark `MarkDuplicatesSpark`, and `Picard CreateSequenceDictionary` with streaming `samtools fixmate -m | sort | markdup` and `samtools dict` (`100%` byte-identical output, `8.7x` less peak RAM), stages `GenomeAnalysisTK.jar` in `/dev/shm` with `-XX:+UseParallelGC` and `--bam_compression 1`, balances multi-contig waves (`-P auto`), skips zero-variant chunks (`-Izs yes`) and converged rounds (`-Icf whole`, or per-chunk `-Icf yes`), and supports optional `Bowtie2 --reorder` (`-S4r yes`), `bcftools` haploid calling (`-Pc bcftools`), `bwa-mem3` mapping (`-S4a bwa-mem3`), or early stopping (`-Ies 0`).
- Step 5 pre-baits organelle-candidate long reads via downweighted `Winnowmap -W -x` PAF mapping (`-S5b yes`) before competitive whole-assembly `Winnowmap -ax` mapping and keeps the longest organelle reads up to `-S5d` depth (`250` default) for `Circlator` (`SPAdes 4.3.0` / `Canu 2.3`).
- Step 6 runs `Kraken2 2.17.2` in `k2 classify --use-daemon` mode with scoped daemon cleanup (replacing `/dev/shm` database copies) and executes all six NCBI FCS `blastn` and `vecscreen` screens concurrently across the whole assembly (`13.1x` faster, byte-identical masking BED and mitochondrion hits).
- Step 7 pre-aligns reads once with `bwa-mem3` and `minimap2` (`-S7b yes`, `samtools`/`bcftools 1.25`, configurable evaluation depth cap `-S7d 50` matching `Tapestry`, and `O(1)`-interval `QUAST` `.cov` binning) for `QUAST --bam/--ref-bam`, pairs `Tapestry` with an indexed SQLite database, runs Step 7 branches concurrently (`-S7p yes`: `QUAST`, concurrent pre/post `BUSCO 6.1.0` + `BlobTools`, and `SyRI`/`plotsr`/`NGenomeSyn` + `Tapestry`), and pairs with optional post-Step-0 deterministic read-depth caps (`-Mdc`, `-Mdl`).
- All steps stream directly to BAM or CRAM with zero `.sam` files on disk. Unified compression `-cG` (`1` to `9`, default `6`) controls output compression; `-Ti yes` (`tidy_tmp_files`) batch-compresses intermediate FASTAs/VCFs with `pigz`, archives retained BAMs to CRAM, and updates HTML download links (`relink_archived_report.py`).

### Read-only input QC, offline reports, AI summaries, and container deployment

- Step 0 evaluates paired Illumina reads and long reads without trimming or modifying input reads, and can run on its own with `-Es step0`.
- Step 7 builds a collapsible Sphinx (`sphinxdoc`) `final_report.html` with full-text search, General Index, diagnostic `.. warning::` and `.. note::` callouts, nested drawers, TSV and `.xlsx` table downloads, `<name>_ILRA_QC_summary.pdf`, a self-contained offline `<name>_IGV_viewer.html` (`igv-reports`, `<name>_igv_session.xml`, and `igvShinyApp.R`), and a self-contained offline `<name>_ACT_viewer.html` (`3.ABACAS2/launch_ACT.sh` for Sanger `artemis`/`act`).
- Passing `-Lep` and `-Lm` connects ILRA to any OpenAI-compatible `/v1/chat/completions` server (Ollama, vLLM, llama.cpp, OpenAI) to add inline Sphinx notes, MultiQC section summaries with severity highlights, and A4 commentary cards in `<name>_ILRA_QC_commented.pdf`, stripping `<think>` reasoning traces and scrubbing endpoint URLs, hostnames, `host:port`, and API keys from all outputs and logs.
- `external_software/installation/ILRA.def` builds a self-contained `< 0.8 GiB` `ILRA.sif` image (with `/ILRA/COMMIT`, `/ILRA/BUILD_REF`, and pre-cached tool manifests), paired with the single-environment `external_software/ILRA/ILRA_env.yml` Conda fallback.

## Installation

### Option A: Apptainer container (recommended)

1. Download the ready-to-run `ILRA.sif` image (`~768 MiB`) from GitHub Releases:

```bash
wget -L https://github.com/ThomasDOtto/ILRA/releases/download/v2.0.0/ILRA.sif -O ILRA.sif
```

2. Or build `ILRA.sif` from `external_software/installation/ILRA.def` (pass `--build-arg ILRA_REF=v2.0.0` to pin a release tag instead of `main`):

```bash
export APPTAINER_MKSQUASHFS_ARGS='-comp xz -b 1M -Xbcj x86'
apptainer build --build-arg ILRA_REF=v2.0.0 ILRA.sif external_software/installation/ILRA.def 2>&1 | tee ILRA.sif.build.log
```

### Option B: single-environment Conda fallback

```bash
bash external_software/ILRA/ILRA_installation.sh
source external_software/ILRA/path_to_source
```

External Kraken2 and NCBI FCS BLAST databases for `-m taxon|blast|both` can be downloaded from Ben Langmead's AWS `k2` index suite and NCBI FTP with `bash scripts/download_databases.sh -D /path/to/databases --preset pluspfp_16gb` and passed via `-D /path/to/databases`.

## Quick start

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

### 4. Optional AI insights and AI-commented QC PDF
```bash
./ILRA.sh -options my_run.yaml \
  -Lep http://127.0.0.1:8000/v1/chat/completions \
  -Lm Qwen3-32B \
  -aii all -aipdf yes
```

Run `./ILRA.sh -h` or check `scripts/config_template.yaml` for the full parameter list.

## Citation and license

Ruiz J.L., Reimering S., Escobar-Prieto J.D., Brancucci N.M.B., Echeverry D.F., Abdi A.I., Marti M., Gómez-Díaz E., & Otto T.D. (2023). *From contigs towards chromosomes: automatic improvement of long read assemblies (ILRA).* Briefings in Bioinformatics, 24(4), bbad248. https://doi.org/10.1093/bib/bbad248. Licensed under GNU GPL v3.0.
