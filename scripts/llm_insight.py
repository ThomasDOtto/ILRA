#!/usr/bin/env python3
"""
llm_insight.py -- generate concise, factual AI insights and cross-table anomaly diagnostics
for ILRA v2.1 report sections from text-only TSV summary tables via llm_common.chat_completion().

Supports:
  1) Pipeline batch mode:
     llm_insight.py --outdir <ILRA_output_dir> --name <prefix> [--reference <ref.fa>] --tasks <all|csv>
  2) Single-artifact mode:
     llm_insight.py --input <tsv_file> [<tsv_file> ...] --task <diagnostics|reads_qc|overlaps|polishing|decontamination|final_qc> --out <md_file>
"""

import argparse
import csv
import gzip
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import llm_common

COMMON = (
    "You are a careful genome assembly finishing specialist reviewing outputs from the ILRA v2.1 pipeline. "
    "Base every statement strictly on the numbers and rows in the provided TSV tables; never invent contig names, "
    "gene counts, or thresholds. Your text appears under an 'AI summary (verify against data)' banner. "
    "Always respond in English."
)

PROSE_RULE = "Write 2-4 concise plain-prose sentences (no headings or tables)."

TASKS = {
    "diagnostics": (
        "Perform a cross-table diagnostic audit across all provided ILRA v2.1 QC tables and outlier summaries. "
        "Write 3-6 concise markdown bullet points ('- ...', no headings or tables), using severity badges such as "
        ":span[metric]{.text-green}, :span[warning]{.text-orange}, or :span[critical]{.text-red} where appropriate. "
        "Explicitly evaluate every applicable check supported by the data:\n"
        "1) Host dilution & read GC skew: compare short/long-read GC% and sequencing depth against final assembly/reference GC% and host-depletion stats.\n"
        "2) Sample swap / wrong-isolate reads: check Illumina mapping %, alignment error/divergence %, 0x-coverage assembly bases, and polishing convergence.\n"
        "3) Contig stoichiometry & purity: flag any contigs with <0.45x sub-stoichiometric depth (potential co-culture/contaminant plasmids) or >2.2x depth "
        "(multi-copy organelles/plasmids/collapsed repeats), aberrant GC%, foreign Kraken2 taxon, or Kraken2-excluded contigs carrying telomeres/reference synteny.\n"
        "4) Genome size, repeat collapse, or haplotigs: compare assembled size against reference size, meryl k=21 spectrum genome size, and BUSCO Duplicated_pct "
        "(distinguishing repeat expansion vs. collapsed short-read reference vs. uncollapsed haplotigs).\n"
        "5) Circularity & chromosome ends: flag any contig with Terminal_Self_Overlap_bp > 0 (untrimmed circular overlap; recommend -S5t all) and summarize T2T vs. non-telomeric ends.\n"
        "6) Read concordance & clonality: distinguish residual errors (ShortRead_Consensus_Disagreements_ge80pct, LongRead_Consensus_SV_Indels_ge50bp, "
        "LongRead_Unspanned_Clip_Breakpoints) from benign spanned NUMT/homolog clip hotspots (LongRead_Spanned_Clip_Hotspots) and non-clonal/mobile-IS polymorphism "
        "(ShortRead_Mixed_Heterozygous_Sites_30_70pct, LongRead_Mixed_Polymorphic_SV_Loci).\n"
        "7) Gene/BUSCO/ORF integrity: summarize BUSCO and miniprot/prodigal ORF/frameshift recovery, noting broad-lineage odb10 ceilings when pre- and post-ILRA share identical Missing_pct.\n"
        "If all checks are clean, confirm assembly health concisely in 3-4 bullets citing the exact metrics."
    ),
    "reads_qc": (
        PROSE_RULE + " Given the standalone QC tables for paired-end Illumina short reads and/or long reads alongside "
        "any host-depletion stats and the assembly progression table (for target assembly size and GC%), assess whether "
        "effective post-host short-read coverage (>= 30x ideal) and read GC% match the target assembly for overlap "
        "validation and polishing, and whether long-read N50/depth is adequate for circularization and structural QC."
    ),
    "overlaps": (
        PROSE_RULE + " Given the Step 2b overlap-merging audit table, merged contig pairs, and assembly progression across "
        "Steps 1-3, summarize how many contigs were filtered by size/containment, how many terminal overlap candidates "
        "were validated by short-read coverage and fused, and whether many terminal candidates were rejected at the "
        "coverage or overhang stages (suggesting inspection of -Mc/-Md or -Od/-Cd if unexpected)."
    ),
    "polishing": (
        PROSE_RULE + " Given the per-iteration short-read polishing table (iCORN2, Pilon, or Polypolish SNPs, insertions, "
        "deletions, and heterozygous positions) and any pre-polishing divergence guard metrics, summarize total base-level "
        "errors corrected, whether corrections plateaued or remained high in the final round, and flag any elevated read divergence."
    ),
    "decontamination": (
        PROSE_RULE + " Given the contig exclusion and decontamination summary table, any Kraken2 nuclear-evidence guard table, "
        "and per-contig depth/GC/taxonomy metrics, summarize which stages accounted for excluded contigs, flag any excluded "
        "contigs that carried telomeres or reference synteny, and note any retained contigs with sub-stoichiometric depth or deviant GC%."
    ),
    "final_qc": (
        "Write a 3-5 sentence plain-prose executive synthesis (no headings or tables) comparing the input draft assembly "
        "against the final ILRA assembly across progression, QUAST, BUSCO, telomere/circularity, meryl k=21 QV, read concordance, "
        "and proteome/ORF integrity tables: highlight contiguity (contigs, N50, gaps, T2T/circular sequences), consensus QV and "
        "read concordance, BUSCO/ORF completeness recovery, and QUAST reference fraction or misassemblies."
    ),
}

BATCH_TABLES = {
    "diagnostics": [
        "01_illumina_reads_qc.tsv",
        "02_long_reads_qc.tsv",
        "02b_host_depletion.tsv",
        "03_assembly_step_progression.tsv",
        "04_overlap_merging_audit.tsv",
        "05_polishing_iterations.tsv",
        "05b_polishing_guard.tsv",
        "07_exclusion_and_decontamination.tsv",
        "08_quast_comparison.tsv",
        "09_busco_comparison.tsv",
        "10_read_concordance_and_kmer_qc.tsv",
        "10b_disputed_loci.tsv",
        "11_proteome_orf_integrity.tsv",
    ],
    "reads_qc": [
        "01_illumina_reads_qc.tsv",
        "02_long_reads_qc.tsv",
        "02b_host_depletion.tsv",
        "03_assembly_step_progression.tsv",
    ],
    "overlaps": ["03_assembly_step_progression.tsv", "04_overlap_merging_audit.tsv", "04b_overlap_merged_pairs.tsv"],
    "polishing": ["05_polishing_iterations.tsv", "05b_polishing_guard.tsv"],
    "decontamination": ["07_exclusion_and_decontamination.tsv", "06_telomeres_and_organelles.tsv"],
    "final_qc": [
        "03_assembly_step_progression.tsv",
        "08_quast_comparison.tsv",
        "09_busco_comparison.tsv",
        "06_telomeres_and_organelles.tsv",
        "10_read_concordance_and_kmer_qc.tsv",
        "11_proteome_orf_integrity.tsv",
    ],
}


def fasta_baseline_summary(path):
    if not path or not os.path.isfile(path):
        return ""
    opener = gzip.open if path.endswith(".gz") else open
    seqs = 0
    bp = 0
    gc = 0
    n_bp = 0
    try:
        with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
            for ln in fh:
                if ln.startswith(">"):
                    seqs += 1
                else:
                    su = ln.strip().upper()
                    bp += len(su)
                    gc += su.count("G") + su.count("C")
                    n_bp += su.count("N")
    except OSError:
        return ""
    if bp == 0:
        return ""
    acgt = max(1, bp - n_bp)
    return f"Reference ({os.path.basename(path)}): sequences={seqs}, total_bp={bp}, GC_pct={100.0 * gc / acgt:.2f}%"


def extract_contig_outliers_digest(telo_tsv_path):
    """Scan ALL rows of 06_telomeres_and_organelles.tsv so small sub-stoichiometric or untrimmed contigs are never truncated."""
    if not os.path.isfile(telo_tsv_path):
        return ""
    with open(telo_tsv_path, "r", encoding="utf-8", errors="replace") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if not rows:
        return ""

    tot_bp = sum(int(r.get("Length_bp", 0) or 0) for r in rows)
    w_gc = (
        sum(float(r.get("GC_pct", 0) or 0) * int(r.get("Length_bp", 0) or 0) for r in rows) / float(max(1, tot_bp))
    )
    t2t_n = sum(1 for r in rows if r.get("Both_Ends_T2T") == "yes")
    one_telo_n = sum(
        1 for r in rows if (r.get("Left_Telomere") == "yes") != (r.get("Right_Telomere") == "yes")
    )
    no_telo_n = len(rows) - t2t_n - one_telo_n
    circ_n = sum(1 for r in rows if r.get("Circularized_Target") == "yes")

    outliers = []
    for r in rows:
        reasons = []
        ovl = int(r.get("Terminal_Self_Overlap_bp", 0) or 0)
        if ovl > 0:
            reasons.append(f"untrimmed_self_overlap={ovl}bp")
        dvm = r.get("Depth_vs_Median", "NA")
        if dvm and dvm != "NA" and dvm.endswith("x"):
            try:
                dv = float(dvm[:-1])
                if dv < 0.45:
                    reasons.append(f"sub_stoichiometric_depth={dvm}")
                elif dv > 2.20:
                    reasons.append(f"elevated_copy_depth={dvm}")
            except ValueError:
                pass
        try:
            c_gc = float(r.get("GC_pct", 0) or 0)
            if abs(c_gc - w_gc) > 6.0:
                reasons.append(f"GC_outlier={c_gc:.2f}%(asm_mean={w_gc:.2f}%)")
        except ValueError:
            pass
        if reasons:
            outliers.append(
                f"{r.get('Sequence_ID')}\tlen={r.get('Length_bp')}bp\tGC={r.get('GC_pct')}%\t"
                f"depth_ratio={dvm}\tself_ovl={ovl}bp\ttaxon={r.get('Kraken2_Taxon', '-')}\tflags={','.join(reasons)}"
            )

    summary_lines = [
        "### Full-Assembly Contig & Stoichiometry Scan (from all rows of 06_telomeres_and_organelles.tsv)",
        f"total_sequences={len(rows)}\ttotal_bp={tot_bp}\tweighted_GC={w_gc:.2f}%\t"
        f"T2T_both_ends={t2t_n}\tsingle_telomere={one_telo_n}\tno_telomere={no_telo_n}\tcircularized={circ_n}\toutlier_contigs={len(outliers)}",
    ]
    if outliers:
        summary_lines.extend(outliers[:40])
    else:
        summary_lines.append("No contigs exhibited untrimmed terminal self-overlaps, <0.45x/>2.20x depth outliers, or >6% GC deviation.")
    return "\n".join(summary_lines)


def read_tables_bundle(paths, max_rows, context_window, extra_sections=None):
    chunks = []
    if extra_sections:
        for sec in extra_sections:
            if sec:
                chunks.append(sec)
    for p in paths:
        if not os.path.isfile(p):
            continue
        with open(p, "r", encoding="utf-8", errors="replace") as fh:
            lines = [ln.rstrip("\n") for ln in fh if ln.strip()]
        if len(lines) <= 1:
            continue
        sliced = lines if max_rows <= 0 else lines[: max_rows + 1]
        chunks.append(f"### Table: {os.path.basename(p)}\n" + "\n".join(sliced))
    if not chunks:
        return ""
    return llm_common.cap_text("\n\n".join(chunks), context_window, floor=2500)


def run_one_insight(task, input_paths, out_md, endpoint, model, api_key, context_window, timeout, title="", extra_sections=None):
    max_r = 45 if task == "diagnostics" else 80
    bundle = read_tables_bundle(input_paths, max_rows=max_r, context_window=context_window, extra_sections=extra_sections)
    if not bundle:
        llm_common.log(f"[llm_insight] skip task '{task}': no non-empty input tables.")
        return "skipped"

    user_msg = f"{TASKS[task]}\n\n" + (f"Assembly: {title}\n\n" if title else "") + f"Data:\n{bundle}"
    messages = [
        {"role": "system", "content": COMMON + "\n\n" + TASKS[task]},
        {"role": "user", "content": user_msg},
    ]
    text, usage = llm_common.chat_completion(endpoint, model, api_key, messages, timeout=timeout)
    text = (text or "").strip()
    if not text or llm_common.is_degraded(text):
        llm_common.log(f"[llm_insight] empty or degraded response for '{task}'; omitting box.")
        return "omitted"

    secrets = llm_common.secret_values(endpoint=endpoint, api_key=api_key)
    text, _ = llm_common.mask(text, secrets)

    sec = float(usage.get("duration_s", 0.0) or 0.0)
    tps = (llm_common.answer_tokens(usage) / sec) if sec > 0 else 0.0
    stamp = time.strftime("%Y-%m-%d %H:%M UTC", time.gmtime())
    label = "AI cross-table diagnostic audit" if task == "diagnostics" else "AI summary"
    header = (
        f"**{label}** — Automatic interpretation by an LLM; MUST always verify against the data — "
        f"Generated by `{model}` on {stamp}, {tps:.0f} TPS, {sec:.0f} seconds"
    )
    os.makedirs(os.path.dirname(out_md), exist_ok=True)
    with open(out_md, "w", encoding="utf-8") as fh:
        fh.write(header + "\n\n" + text + "\n")
    llm_common.log(f"[llm_insight] wrote {out_md} ({tps:.0f} TPS, {sec:.1f}s)")
    return "ok"


def write_timeout_placeholder(out_md):
    os.makedirs(os.path.dirname(out_md), exist_ok=True)
    with open(out_md, "w", encoding="utf-8") as fh:
        fh.write("**AI summary** — Request timed out\n\nai_insights timeout. Please try again.\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--outdir", default=None, help="ILRA output directory for batch insight generation")
    ap.add_argument("--name", default="", help="Assembly project prefix")
    ap.add_argument("--reference", default="", help="Optional reference genome FASTA for size/GC baseline")
    ap.add_argument("--tasks", default="all", help="Comma-separated tasks or 'all'")
    ap.add_argument("--input", nargs="*", default=[], help="Single-task input TSV file(s)")
    ap.add_argument("--task", default="final_qc", choices=list(TASKS))
    ap.add_argument("--out", default=None, help="Single-task output .ai_insight.md path")
    ap.add_argument("--endpoint", default=os.environ.get("LLM_ENDPOINT"))
    ap.add_argument("--model", default=os.environ.get("LLM_MODEL"))
    ap.add_argument("--api-key", default=os.environ.get("LLM_API_KEY") or "")
    ap.add_argument("--context-window", type=int, default=int(os.environ.get("LLM_CONTEXT_WINDOW") or "32000"))
    ap.add_argument("--timeout", type=int, default=int(os.environ.get("LLM_TIMEOUT") or "300"))
    a = ap.parse_args()

    if not a.endpoint:
        llm_common.log("[llm_insight] LLM_ENDPOINT not set; skipping AI insights.")
        return 0
    a.model = llm_common.resolve_model(a.endpoint, a.model, api_key=a.api_key)
    if not a.model:
        llm_common.log("[llm_insight] LLM_MODEL not set and /v1/models discovery returned no models; skipping AI insights.")
        return 0

    if a.outdir:
        raw_tasks = [t.strip() for t in a.tasks.split(",") if t.strip()]
        if "no" in raw_tasks:
            return 0
        if "all" in raw_tasks:
            selected = ["diagnostics", "reads_qc", "overlaps", "polishing", "decontamination", "final_qc"]
        else:
            selected = [t for t in raw_tasks if t in BATCH_TABLES]

        tables_dir = os.path.join(a.outdir, "QC_and_others", "tables")
        ai_dir = os.path.join(a.outdir, "QC_and_others", "ai_insights")
        ref_summary = fasta_baseline_summary(a.reference)
        telo_digest = extract_contig_outliers_digest(os.path.join(tables_dir, "06_telomeres_and_organelles.tsv"))
        k2_guard_tsv = os.path.join(a.outdir, "6.Decontamination", "kraken2_evidence_guard.tsv")
        circ_audit_tsv = os.path.join(a.outdir, "5.Circlator", "direct_circularization_audit.tsv")

        timed_out = False
        for t_name in selected:
            out_md = os.path.join(ai_dir, f"{t_name}.ai_insight.md")
            t_paths = [
                os.path.join(tables_dir, fn)
                for fn in BATCH_TABLES[t_name]
                if os.path.isfile(os.path.join(tables_dir, fn))
            ]
            if t_name in ("diagnostics", "decontamination") and os.path.isfile(k2_guard_tsv):
                t_paths.append(k2_guard_tsv)
            if t_name == "diagnostics" and os.path.isfile(circ_audit_tsv):
                t_paths.append(circ_audit_tsv)
            extra = []
            if t_name in ("diagnostics", "reads_qc", "final_qc") and ref_summary:
                extra.append("### Reference Genome Baseline\n" + ref_summary)
            if t_name in ("diagnostics", "decontamination") and telo_digest:
                extra.append(telo_digest)

            if not t_paths and not extra:
                continue
            if timed_out:
                write_timeout_placeholder(out_md)
                continue
            try:
                run_one_insight(
                    t_name,
                    t_paths,
                    out_md,
                    a.endpoint,
                    a.model,
                    a.api_key,
                    a.context_window,
                    a.timeout,
                    title=a.name,
                    extra_sections=extra,
                )
            except llm_common.LLMTimeout as exc:
                llm_common.log(f"[llm_insight] TIMEOUT on '{t_name}': {exc}")
                timed_out = True
                write_timeout_placeholder(out_md)
            except llm_common.LLMClientError as exc:
                secrets = llm_common.secret_values(endpoint=a.endpoint, api_key=a.api_key)
                llm_common.log(
                    f"[llm_insight] permanent client error on '{t_name}': {llm_common.mask(str(exc), secrets)[0]}; stopping remaining AI insight calls."
                )
                break
            except Exception as exc:
                secrets = llm_common.secret_values(endpoint=a.endpoint, api_key=a.api_key)
                llm_common.log(f"[llm_insight] error on '{t_name}': {llm_common.mask(str(exc), secrets)[0]}; skipping.")
        llm_common.redact_outputs(os.path.join(a.outdir, "QC_and_others"), endpoint=a.endpoint, api_key=a.api_key)
        return 42 if timed_out else 0

    if a.input:
        out_md = a.out or (a.input[0] + ".ai_insight.md")
        try:
            run_one_insight(
                a.task, a.input, out_md, a.endpoint, a.model, a.api_key, a.context_window, a.timeout, title=a.name
            )
        except llm_common.LLMTimeout:
            write_timeout_placeholder(out_md)
            return 42
        except Exception as exc:
            secrets = llm_common.secret_values(endpoint=a.endpoint, api_key=a.api_key)
            llm_common.log(f"[llm_insight] error: {llm_common.mask(str(exc), secrets)[0]}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
