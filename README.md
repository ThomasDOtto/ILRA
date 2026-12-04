# ILRA v2.0 — Improvement of Long Reads Assemblies

**ILRA** is an automated pipeline to curate, scaffold, circularize, polish, decontaminate, and evaluate long-read *de novo* genome assemblies (PacBio / Oxford Nanopore), originally developed and benchmarked on *Plasmodium falciparum* and adaptable to eukaryotic and prokaryotic genomes.

---

## Key Highlights in ILRA v2.0

1. **YAML Configuration + CLI Override + Dry-Run + Provenance:**
   - Run entire workflows reproducibly from a heavily documented YAML file (`ILRA.sh -options your_config.yaml`), modeled on [`reanalyzerGSE`](https://github.com/BioinfoIPBLN/reanalyzerGSE).
   - Strict precedence (`CLI flags > YAML file > built-in defaults`), unknown-key validation, `-dry | -dry_run` pre-flight validation, and automatic provenance (`provenance/run_parameters_latest.yaml`, `run_history.tsv`, `step_times.tsv`, `tool_versions.txt`, `reference_checksums.tsv`).
2. **Full Parameter Exposure Across All Steps:**
   - Every previously hardcoded threshold in Steps 1–7 is now exposed on both the CLI and YAML (`contained_end_deviation`, `overlap_end_deviation`, `notcovered_ratio_threshold`, `merging_two_sided`, `abacas_check_overlap`, `abacas_max_contig_end`, `abacas_gap_size`, `icorn2_fragment_size`, `icorn2_min_qual`, `bowtie2_maxins`, `telomere_window`, `busco_predictor`, etc.).
3. **Benchmarked Performance & Scalability Upgrades (0 Biological Drift):**
   - **Streaming `ILRA.findoverlaps_ver3.pl`:** Cuts Step 2b peak RAM **23×** (from tens of GB to ~100 MB) and runtime **1.7–3.3×**, with deterministic `sort keys` contig merging.
   - **Patched `zlib` + 64-bit `snp-o-matic` (`findknownsnps`):** Streams `.fastq.gz` natively without temporary disk decompression (**0 GB temp FASTQ disk**, **22% faster**) and eliminates the 32-bit `uint` overflow segfault on chromosomes `>61.36 Mbp`.
4. **Standalone Read-QC-Only + Interactive Sphinx `final_report.html`:**
   - Evaluates paired Illumina reads (`FastQC`, `fastp` QC-only mode, `seqkit stats`) and long reads (`seqkit stats` N50/median/Q-score + distribution plots) **without ever trimming or modifying input reads**.
   - Exports structured progression tables (`QC_and_others/tables/01..09_*.tsv`), MultiQC report, pipeline Gantt chart, and a collapsible Sphinx `final_report.html` deduplicated via hard-links (`prune_sphinx_html.py`).
5. **Optional OpenAI-Compatible AI Insights:**
   - Supports any local or remote `/v1/chat/completions` server (Ollama, vLLM, llama.cpp, OpenAI) via `-Lep` and `-Lm`, with cross-process `flock` serialization, text-only TSV inputs, and complete redaction of endpoints, hosts, and API keys from all outputs.
6. **Apptainer-First Deployment (+ Single-Env Conda Fallback):**
   - Build once from `external_software/installation/ILRA.def` into a self-contained `ILRA.sif` (encapsulating all modern tools plus isolated legacy JDK7/JDK8 for iCORN2), or use the consolidated single-environment `external_software/ILRA/ILRA_env.yml` fallback.

---

## Installation

### Option A — Apptainer Container (Recommended)

```bash
apptainer build ILRA.sif external_software/installation/ILRA.def 2>&1 | tee ILRA.sif.build.log
```

### Option B — Unified Single-Environment Conda Fallback

```bash
bash external_software/ILRA/ILRA_installation.sh
source external_software/ILRA/path_to_source
```

*(External Kraken2 and NCBI FCS BLAST databases for `-m taxon|blast|both` remain external and are passed via `-D /path/to/databases`.)*

---

## Quick Start

### 1. Copy and edit the YAML configuration template
```bash
cp scripts/config_template.yaml my_run.yaml
```

### 2. Validate inputs, databases, and tools without writing anything (`-dry`)
```bash
# With Apptainer:
apptainer exec -B /scratch ILRA.sif ILRA.sh -options test_data/options_test.yaml -dry yes

# Or direct execution:
./ILRA.sh -options test_data/options_test.yaml -dry yes
```

### 3. Execute on bundled `test_data` (CLI flags override YAML values)
```bash
./ILRA.sh -options test_data/options_test.yaml -o /path/to/ILRA_test_out -t 8
```

### 4. Optional AI Insights (vLLM / Ollama / OpenAI-compatible endpoint)
```bash
./ILRA.sh -options my_run.yaml \
  -Lep http://127.0.0.1:8000/v1/chat/completions \
  -Lm Qwen3-32B \
  -aii all
```

Run `./ILRA.sh -h` or inspect `scripts/config_template.yaml` for full documentation of all parameters.

---

## Citation & License

Ruiz J.L. & Otto T.D. (2023). *Persistence pays off: Finishing long-read assemblies with ILRA.* GNU General Public License v3.0.
