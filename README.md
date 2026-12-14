# ILRA

Improvement of Long Read Assemblies (ILRA) is an automated genome-finishing pipeline for *de novo* long-read assemblies generated from PacBio or Oxford Nanopore data. Starting from a draft assembly (and optionally paired-end Illumina reads, long reads, a reference genome, and an annotation), ILRA filters short and contained contigs, merges short-read-validated terminal overlaps, orders scaffolds against a reference, iteratively polishes homopolymer and short tandem repeat errors, circularizes organelle genomes, screens for taxonomic and foreign sequence contamination, and compiles interactive quality-control reports.

## Installation

ILRA is distributed as a self-contained Apptainer/Singularity container (`~769 MiB`), which is the recommended and supported way to install and run it. You can either:

1. Download the ready-to-use `.sif` image from GitHub Releases:

   ```bash
   wget -L https://github.com/ThomasDOtto/ILRA/releases/download/v2.1.0/ILRA.sif -O ILRA.sif
   ```

2. Build the `.sif` image from the definition file in the repository:

   ```bash
   git clone https://github.com/ThomasDOtto/ILRA
   export APPTAINER_MKSQUASHFS_ARGS='-comp xz -b 1M -Xbcj x86'
   apptainer build ILRA.sif ILRA/external_software/installation/ILRA.def 2>&1 | tee ILRA.sif.build.log
   ```

   By default, the build packs the `main` branch. To pack a specific release tag or commit hash (recommended for reproducible publications), pass `--build-arg ILRA_REF=v2.1.0`. The packed commit is stored in `/ILRA/COMMIT` and recorded automatically in `provenance/` on every run.

Alternatively, and much less recommended, you can install the software dependencies manually by following the tool list and build steps in [`external_software/installation/ILRA.def`](https://github.com/ThomasDOtto/ILRA/blob/main/external_software/installation/ILRA.def), ensuring that all scripts in the repository are executable (`chmod +x`) and available on `PATH`.

If you plan to run Step 6 decontamination (`-m taxon`, `-m blast`, or `-m both`; skipped under the default `-m light`), stage the Kraken2 index, NCBI `taxdump`, and NCBI Foreign Contamination Screen (FCS) BLAST databases once into a shared directory and pass it with `-D`:

```bash
apptainer exec -B /path/to/databases:/path/to/databases ILRA.sif \
  download_databases.sh -D /path/to/databases --preset pluspfp_16gb
```

## Quick start / Minimal examples

Copy the documented YAML template ([scripts/config_template.yaml](https://github.com/ThomasDOtto/ILRA/blob/main/scripts/config_template.yaml)) or run the bundled *Plasmodium falciparum* example in [`test_data/`](https://github.com/ThomasDOtto/ILRA/tree/main/test_data):

```bash
# 1. Validate inputs, ENA/SRA accessions, databases, and tools without writing files (-dry yes):
apptainer exec --pwd "$PWD" -B "$PWD":"$PWD" ILRA.sif \
  ILRA.sh -options test_data/options_test.yaml -o "$PWD/ILRA_test_out" -dry yes

# 2. Run the bundled test dataset (CLI flags override YAML settings):
apptainer exec --pwd "$PWD" -B "$PWD":"$PWD" ILRA.sif \
  ILRA.sh -options test_data/options_test.yaml -o "$PWD/ILRA_test_out" -t 8 | tee -a ILRA_test.log
```

## ILRA arguments and workflow

Parameters are not positional. They can be supplied inline on the command line (run `ILRA.sh -h` or see [`scripts/parse_options.sh`](https://github.com/ThomasDOtto/ILRA/blob/main/scripts/parse_options.sh)) or through a single YAML configuration file via `-options config.yaml` (see [`scripts/config_template.yaml`](https://github.com/ThomasDOtto/ILRA/blob/main/scripts/config_template.yaml)). Command-line flags override values in the YAML file, which override built-in defaults.

### Inputs, ENA/SRA accessions, dry-run validation, and step control

- `-a`/`assembly` (draft FASTA, plain or `.gz`) and `-o`/`output` (destination directory) are required; `-n`/`name` sets the output prefix (`<name>.ILRA.fasta`).
- `-I`/`illumina_reads` (paired-end root `<prefix>_1.fastq.gz` & `_2.fastq.gz`), `-c`/`corrected_reads` (long reads for circularization and evaluation), and `-rlr`/`raw_long_reads` (optional raw long reads for Step 0 read-QC metrics) accept either local paths or public ENA/SRA accessions (`ERR…`, `SRR…`, `SAMN…`, `PRJNA…`, comma-separated). Set `-L`/`long_reads_technology` to `pb` (PacBio, default) or `ont` (Oxford Nanopore), and `-C no` when running without Illumina short reads. Optional `-faa`/`ref_proteome` accepts a reference proteome FASTA (`.faa` or `.faa.gz`) for Step 7 ORF/frameshift evaluation, and `-Hr`/`host_reference` accepts a host genome FASTA for post-Step-0 host-read depletion (`-Haf`/`host_min_aligned_frac`, `0.25` default).
- `-dry`/`dry_run: "yes"` validates all local paths, ENA/SRA metadata, Step 6 databases, and required tools in `PATH`, prints the resolved execution plan, and exits without creating or modifying the output directory.
- `-d`/`debug_step` (`all`, `step0`, `step1`, `step2a`, `step2b`, `step3`, `step4`, `step4i`, `step5`, `step6`, `step7`) and `-Es`/`end_step` (`step0`..`step7`, or `none`) start or stop execution at any pipeline boundary. Incomplete runs in an existing output folder resume automatically (or skip the interactive countdown with `-y`/`non_interactive: "yes"`).

### Read QC, contig filtering, overlap merging, and reference ordering (Steps 0–3)

- **Step 0 (`-qr`/`qc_reads: "yes"`):** Profiles Illumina short reads (`seqkit`, `FastQC`, `fastp` in report-only mode) and long reads (length/N50/GC distributions) without trimming or modifying the reads passed to downstream assembly steps. Passing `-Es step0` runs ILRA as a standalone read-QC workflow. When `-Hr`/`host_reference` is supplied, ILRA depletes host-aligned reads (rescuing reads that align to `-r`/`reference` when both references are provided) before applying optional deterministic depth caps (`-Mdc`/`max_depth_illumina` and `-Mdl`/`max_depth_long`).
- **Step 1 (`-f`/`filter_contig_size`, `5000` bp default):** Removes short contigs, logs discarded sequences in `Excluded.contigs.fofn`, and aligns discarded contigs back to the retained set to assess redundancy.
- **Steps 2a & 2b:** Self-aligns the assembly (`-S2e`/`step2a_engine`: `auto` default, using `BLAST+` `megablast` below `-S2t`/`step2a_auto_mb` [`100` Mbp] and repeat-safe `minimap2 -x asm5` on `>= 100` Mbp genomes; or explicit `blast` / `minimap2`) to remove contained contigs (`-Ol`, `-Oi`, `-Of`), maps paired-end Illumina reads (`-Sa`/`step2b_aligner`: `bwa-mem3` default, `bwa-mem2`, `bwa`, or `bowtie2`), optionally excludes uncovered contigs (`-F`, `-Ncr`), and fuses terminal contig overlaps whose short-read depth matches the expected single-copy ratio (`-Mc`, `-Md`, `-Mts`, `-Od`, `-Cd`).
- **Step 3 (`-r`/`reference`):** When a reference FASTA is provided, `ABACAS2` and `MUMmer4` (`-Acmp nucmer|promer`, `-Aml`, `-Ami`, `-Aco`, `-Ags`, `-Ab`) order and orient contigs into pseudochromosomes while preserving unplaced contigs in `3.ABACAS2/unplaced_abacasBin.fna`. Omitting `-r` skips Step 3 cleanly.

### Iterative polishing, organelle circularization, and decontamination (Steps 4–6)

- **Step 4 (`-i`/`iterations_polishing`, `3` default):** Iteratively corrects SNPs and short indels using `-Pe`/`polisher_engine`: `icorn2` (default; `Bowtie2` or `-S4a bwa-mem3`, haploid `GATK` or `-Pc bcftools`, and OpenMP `snp-o-matic` physical read-pair validation directly on `.fastq.gz` files), `polypolish` (repeat-aware all-alignments short-read polishing), or `pilon` (`-p yes`, `-Pfx`). Before polishing starts, `-S4g`/`polishing_guard` (`warn` default, `abort`, or `off`) checks short-read mapping rate and high-quality (`Q >= 30`) substitution divergence to catch wrong-isolate or host-dominated read libraries. Tuning flags control contig batching (`-P`), convergence skipping (`-Icf`, `-Izs`, `-Ies`), thread-invariant Bowtie2 ordering (`-S4r`), Java heap (`-Mj`), low-memory mode (`-lm`), and `/dev/shm` scratch staging (`-ls`).
- **Step 5 (`-s`/`seq_circularize`, `'MT|M76611|API'` default):** When `-c` long reads are supplied and target contigs match `-s`, `Meryl`, `Winnowmap`, and `Circlator` (`SPAdes` / `Canu`) extract organelle reads (`-S5b`, `-S5d`) and circularize mitochondria, plastids, or plasmids. `-S5t`/`step5_trim_overlaps` (`yes` default on `-s` targets not yet circularized by Circlator, `all` across all circular replicons including bacterial chromosomes and plasmids, or `no`) trims direct terminal self-overlaps (`500 bp` to `200 kb`) and collapses multi-copy tandem concatemers to single monomers before optional canonical start rotation (`-S5o`/`step5_rotate_origin`: `no` default, `reference`, `dnaa`, or `auto`).
- **Step 6 (`-m`/`mode`):**
  - `light` (default): Formats final FASTA sequences and skips database decontamination.
  - `taxon`: Classifies contigs with `Kraken2` (`k2 classify --use-daemon`, `-Kd`, `-Kkd`, `-k`, `-Kcf`, `-Kku`), generates an interactive `Recentrifuge` chart, and retains contigs belonging to `-T`/`taxon_id` (NCBI Taxon ID or scientific name). `-Kpr`/`kraken2_protect_evidence` (`warn` default, `yes` to rescue, or `no`) audits Kraken2-excluded contigs for terminal telomere arrays or `>= 2 kb` syntenic alignment to `-r` so repeat-rich nuclear chromosomes are not silently lost.
  - `blast`: Screens contigs against NCBI FCS eukaryote/prokaryote contaminant, `VecScreen` adaptor, mitochondrion, and rRNA databases, masking foreign intervals for GenBank/ENA/DDBJ submission.
  - `both`: Runs taxonomic filtering followed by NCBI FCS screening.

### Quality assessment, synteny, storage tidying, and optional AI summaries (Step 7)

- **Step 7 (`-q`/`quality_assessment: "yes"`):** Evaluates pre-ILRA vs. post-ILRA assemblies side by side with `QUAST` (using `-r` and `-g` when available, `-S7b`, `-S7d`, `-Sv`), `BUSCO` (`-Q`/`busco_db`, `-Bp metaeuk|miniprot|augustus`), terminal telomere, depth-stoichiometry, and residual self-overlap auditing (`-e`, `-E`, `-Tw`), read-vs-assembly base/structural/clonality concordance (`-S7c`/`step7_read_concordance`), reference-free `Meryl` `k=21` Merqury consensus QV, completeness, and k-mer genome-size estimation (`-S7k`/`step7_kmer_qv`), `miniprot` reference-proteome (`-faa`) or `Prodigal` prokaryotic ORF/frameshift integrity checks, `Tapestry` (`-Tap`), `BlobToolKit`, `SyRI` + `plotsr` + `NGenomeSyn` (`-Ngs`), and `MultiQC`.
- **Storage tidying (`-Ti`/`tidy_tmp_files: "yes"`, `-cG`/`compression_level: 6`):** Archives retained alignment BAMs to reference-linked CRAM, compresses intermediate step FASTAs/VCFs with `pigz` (keeping `<output>/<name>.ILRA.fasta` uncompressed), and updates report links.
- **Optional AI summaries (`-Lep`/`llm_endpoint`, `-Lm`/`llm_model`):** Pointing `-Lep` at any OpenAI-compatible `/v1/chat/completions` server (local Ollama, vLLM, llama.cpp, or cloud API; `-Lm auto` queries `/v1/models`) adds cross-table anomaly diagnostics and per-stage tabular interpretations to the Sphinx report (`-aii`), MultiQC sections (`-Mqa`), and `<name>_ILRA_QC_commented.pdf` (`-aipdf`). Endpoint URLs, hostnames, ports, and API keys (`-Lk`) are scrubbed from all generated files and logs.

```bash
apptainer exec --pwd "$PWD" -B /data:/data ILRA.sif \
  ILRA.sh -options my_run.yaml \
  -Lep http://127.0.0.1:8000/v1/chat/completions -Lm auto -aii all -aipdf yes
```

## Output

All outputs are written inside the `-o`/`output` folder:

- **`<name>.ILRA.fasta` and `Excluded.contigs.fofn`** at the root of the output directory contain the finished assembly and the step-by-step audit of excluded contigs.
- **`final_report.html`** (together with `sphinx_report/`, which it links to via relative paths — move or archive the output directory intact when sharing) is the interactive entry point: collapsible sections cover assembly progression, input read QC, overlap merging and ABACAS2 placement, polishing iterations, decontamination, pre- vs. post-ILRA `BUSCO`/`QUAST`/telomere evaluations, diagnostic warnings, timing Gantt chart, and provenance.
- **`QC_and_others/`** collects structured TSV and Excel (`.xlsx`) summary tables in `tables/`, the unified `<name>_ILRA_QC_summary.pdf` (plus `<name>_ILRA_QC_commented.pdf` when AI is enabled), `multiqc/multiqc_report.html`, a self-contained offline genome browser (`<name>_IGV_viewer.html`, `<name>_igv_session.xml`, `igvShinyApp.R`), and a self-contained offline synteny/tiling viewer (`<name>_ACT_viewer.html`, plus `3.ABACAS2/launch_ACT.sh` for desktop Sanger ACT).
- **`provenance/`** records how the assembly was produced: `run_parameters_latest.yaml` (accepted directly back via `ILRA.sh -options`, with any LLM credentials redacted), `run_history.tsv`, `step_times.tsv`, `tool_versions.txt`, `R_packages.txt`, `python_packages.txt`, and `reference_checksums.tsv`.

## AI-assisted development

AI coding agents were used to assist with code refinement, performance optimization, testing, and documentation. The design and implementation of the software remain the responsibility of the authors, and all AI-assisted changes were reviewed and validated by the authors.

## Comments, citation, and support

The *Plasmodium* *de novo* assemblies generated in the ILRA study are available in [`PlasmodiumGenomes/`](https://github.com/ThomasDOtto/ILRA/tree/main/PlasmodiumGenomes), on Zenodo ([10.5281/zenodo.7516750](https://doi.org/10.5281/zenodo.7516750)), and at NCBI ([PRJNA714074](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA714074) / [PRJNA757237](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA757237)). ILRA is a continuation of the [IPA](https://github.com/ThomasDOtto/IPA) project, generalized across long-read sequencing platforms.

Please cite the following article (and [Zenodo](https://doi.org/10.5281/zenodo.7516750)) when using ILRA in publications:

> Ruiz, J. L., Reimering, S., Escobar-Prieto, J. D., Brancucci, N. M. B., Echeverry, D. F., Abdi, A. I., Marti, M., Gómez-Díaz, E., & Otto, T. D. (2023). From contigs towards chromosomes: automatic improvement of long read assemblies (ILRA). *Briefings in Bioinformatics*, 24(4), bbad248. https://doi.org/10.1093/bib/bbad248

```bibtex
@article{ruiz2023contigs,
  title={From contigs towards chromosomes: automatic improvement of long read assemblies (ILRA)},
  author={Ruiz, Jos{\'e} Luis and Reimering, Susanne and Escobar-Prieto, Juan David and Brancucci, Nicolas MB and Echeverry, Diego F and Abdi, Abdirahman I and Marti, Matthias and G{\'o}mez-D{\'\i}az, Elena and Otto, Thomas D},
  journal={Briefings in Bioinformatics},
  volume={24},
  number={4},
  pages={bbad248},
  year={2023},
  publisher={Oxford University Press}
}
```

ILRA is distributed under the GNU General Public License v3.0. Please open an [issue](https://github.com/ThomasDOtto/ILRA/issues) or [contact us](mailto:joseluis.ruiz@csic.es?subject=[GitHub]%20Source%20ILRA%20Support) for support.
