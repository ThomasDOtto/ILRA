# Quick start / Minimal example (`test_data`)

This folder contains a four-contig *Plasmodium falciparum* subset (`742.9 kb` draft assembly, paired-end Illumina reads, corrected PacBio long reads, and the *P. falciparum* 3D7 reference genome and GFF annotation) together with [`options_test.yaml`](options_test.yaml).

## Running the example with Apptainer

Run from the root of the `ILRA` repository using `ILRA.sif` (downloaded from GitHub Releases or built from `external_software/installation/ILRA.def`; see the main [`README.md`](../README.md)):

```bash
# Optional: download the ready-to-use Apptainer image if not already present
# wget -L https://github.com/ThomasDOtto/ILRA/releases/download/v2.1.0/ILRA.sif -O ILRA.sif

# 1. Dry-run check (validates inputs and tools without writing to the output folder)
apptainer exec --pwd "$PWD" -B "$PWD":"$PWD" ILRA.sif \
  ILRA.sh -options test_data/options_test.yaml -o "$PWD/test_data/out_ILRA_test_v2" -dry yes

# 2. Run in 'light' mode (skips external decontamination databases; ~3 min and ~5 GB RAM on 8-16 threads)
apptainer exec --pwd "$PWD" -B "$PWD":"$PWD" ILRA.sif \
  ILRA.sh -options test_data/options_test.yaml -o "$PWD/test_data/out_ILRA_test_v2" -t 8 \
  2>&1 | tee -a out_ILRA_test_v2.log
```

Equivalent inline CLI invocation without a YAML file:

```bash
apptainer exec --pwd "$PWD" -B "$PWD":"$PWD" ILRA.sif \
  ILRA.sh \
    -a test_data/assembly_Pf_test.fasta \
    -I test_data/Illumina_short_reads_Pf_test_subset \
    -c test_data/corrected_reads_Pf_test_subset.fastq.gz \
    -L pb \
    -r test_data/PlasmoDB-47_Pfalciparum3D7_Genome_core_PMID_29862326.fasta \
    -g test_data/PlasmoDB-50_Pfalciparum3D7.gff \
    -o "$PWD/test_data/out_ILRA_test_v2" \
    -n test -t 8 -Mj 16g -y yes
```

To also exercise Step 6 taxonomic and foreign-contamination screening (`-m both`), stage the databases once with `download_databases.sh -D /path/to/databases --preset pluspfp_16gb` and add `-m both -D /path/to/databases` (binding `-B /path/to/databases:/path/to/databases`); one contaminant contig is removed in `-m both`, leaving two finished sequences (`649,047 bp`). Pass `-q no` if you want to skip Step 7 quality evaluation.

*(The folder `out_ILRA_test/` and `out_ILRA_test_log.txt` in this directory preserve the reference `test.ILRA.fasta` output from the original ILRA publication benchmark.)*

## Output directory overview

A completed run in `out_ILRA_test_v2/` produces the following structure (with default `-Ti yes` storage tidying enabled):

- **Root directory**
  - `test.ILRA.fasta` — finished assembly (`3` sequences, `683,296 bp` in `-m light`: one merged nuclear chromosome plus circularized apicoplast and mitochondrion).
  - `Excluded.contigs.fofn` — step-by-step audit of contigs discarded or merged during the run.
  - `final_report.html` (and `sphinx_report/`) — collapsible HTML report with search, index, summary tables, diagnostic warnings, plots, and provenance.
  - `all_logs/` and `all_output_files_log_out.txt` — collected step logs and full file manifest.
- **`0.Read_QC/`** — standalone read-level QC outputs (`seqkit` stats, `FastQC` reports, and `fastp` Illumina QC HTML/JSON; input reads are never trimmed or altered).
- **`1.Filtering/`** — contigs passing the `-f` size threshold (`01.assembly.fa.gz`), contig-length distribution plots (`Contig_length_distribution*.pdf`), and `makeblastdb` logs.
- **`2.MegaBLAST/`** — self-`BLAST+` (`megablast`) containment lists (`List.Contained.fofn`, `02.ListContained.txt`), short-read alignment logs (`bwa-mem3`), overlap-merging logs (`ILRA.findoverlaps_ver3.pl_log_out.txt`), and pre-/post-merge assemblies (`02.assembly.fa.gz`, `03.assembly.fa.gz`, `mergedseq_OUT.fasta.gz`, `contained_OUT.fasta.gz`, `notcovered_OUT.fasta.gz`).
- **`3.ABACAS2/`** — reference-ordered sequences (`03b.assembly.fa.gz`), unplaced contig bin (`unplaced_abacasBin.fna.gz`), `act_tiling/` GFF placement tracks, `comp/` comparison files, and `launch_ACT.sh` for desktop Sanger ACT.
- **`4.iCORN2/`** (or `4.polypolish/` / `4.pilon/` when `-Pe polypolish` or `-Pe pilon` is selected) — per-iteration polished sequences, per-iteration variant/correction summaries (`04.*.final_corrections.results.txt`), and mapping/caller logs.
- **`5.Circlator/`** — circularized organelle list (`List.circular_sequences.fofn`), reference-linked alignment archive (`Mapped.corrected.04.bam.cram`), post-circularization assembly (`05.assembly.fa.gz`), `Meryl`/`Winnowmap` logs, and `Out.Circ/` Circlator outputs.
- **`6.Decontamination/`** — populated when `-m taxon`, `-m blast`, or `-m both` is selected (`Kraken2` `k2` report, `recentrifuge_contamination_report.html`, and/or `blast_filtering_for_Genbank_upload/` masking BED and BLAST/VecScreen outputs).
- **`7.Stats/`** — GC and length summaries (`07.Contigs_GC_size.txt`, `07.assembly_stats_original_correction_ILRA.txt`), telomere audit (`07.TelomeresSummary.txt`, `07.TelomerContigs.txt`), Illumina coverage depth (`07.fastq_info_depth_IlluminaReads_assembly.txt`), `quast_results/`, `busco_results/`, `blobdir_results/`, `plotsr_results/`, `NGenomeSyn/`, and `tapestry_results/`.
- **`QC_and_others/`** — TSV and `.xlsx` summary tables (`tables/01_*.tsv` through `11_*.tsv`), `plots/` (long-read length distributions and pipeline execution Gantt chart), `multiqc/multiqc_report.html`, unified `test_ILRA_QC_summary.pdf` (plus `test_ILRA_QC_commented.pdf` and `ai_insights/` when `-Lep` is configured), and self-contained offline browsers (`test_IGV_viewer.html`, `test_igv_session.xml`, `igvShinyApp.R`, and `test_ACT_viewer.html`).
- **`provenance/`** — `run_parameters_latest.yaml` (reusable directly with `-options`), `run_history.tsv`, `step_times.tsv`, `tool_versions.txt`, `R_packages.txt`, `python_packages.txt`, and `reference_checksums.tsv`.
