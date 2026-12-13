#!/usr/bin/env python3
"""
llm_insight.py -- generate concise, factual AI insights for ILRA v2.0 report sections
from text-only TSV summary tables via llm_common.chat_completion().

Supports:
  1) Pipeline batch mode:
     llm_insight.py --outdir <ILRA_output_dir> --name <prefix> --tasks <all|csv>
  2) Single-artifact mode:
     llm_insight.py --input <tsv_file> [<tsv_file> ...] --task <reads_qc|overlaps|polishing|decontamination|final_qc> --out <md_file>
"""

import argparse
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import llm_common

COMMON = (
    "You are a careful genome assembly finishing specialist reviewing outputs from the ILRA v2.0 pipeline. "
    "Base every statement strictly on the numbers and rows in the provided TSV tables; never invent contig names, "
    "gene counts, or thresholds. Write 2-4 concise plain-prose sentences (no headings or tables). "
    "Your text appears under an 'AI summary (verify against data)' banner. Always respond in English."
)

TASKS = {
    "reads_qc": (
        "Given the standalone QC tables for paired-end Illumina short reads and/or long reads (read counts, total bp, "
        "median/N50 read length, GC%, quality scores, and estimated sequencing depth vs. the assembly), summarize in "
        "2-4 sentences whether short-read coverage is sufficient (>= 30x ideal) for overlap validation and iCORN2/Pilon "
        "polishing, and whether long-read N50/depth looks adequate for organelle circularization and Tapestry inspection."
    ),
    "overlaps": (
        "Given the Step 2b overlap-merging audit table, merged contig pairs, and assembly progression across Steps 1-3, "
        "summarize in 2-4 sentences how many contigs were filtered by size/containment, how many terminal MegaBLAST "
        "overlap candidates were validated by short-read coverage and fused, and whether many terminal candidates were "
        "rejected at the coverage or overhang stages (suggesting inspection of -Mc/-Md or -Od/-Cd if unexpected)."
    ),
    "polishing": (
        "Given the per-iteration short-read polishing table (iCORN2 or Pilon SNPs, insertions, deletions, and totals across "
        "iterations), summarize in 2-3 sentences the total base-level errors corrected and whether corrections decreased "
        "across iterations toward a plateau or remained high in the final iteration (which could warrant increasing -i)."
    ),
    "decontamination": (
        "Given the contig exclusion and decontamination summary table, summarize in 2-3 sentences which pipeline stages "
        "accounted for excluded contigs (size filter, containment, ABACAS2 unplaced bin, Kraken2 taxonomic filter, or "
        "NCBI FCS BLAST/VecScreen masking) and flag if a notable number of contigs fell into the unplaced bin."
    ),
    "final_qc": (
        "Given the step-by-step assembly progression table alongside pre-ILRA vs. post-ILRA BUSCO and QUAST comparison "
        "tables and telomere summary, write a 3-5 sentence executive synthesis comparing the input draft assembly against "
        "the final ILRA assembly: highlight changes in contig/scaffold count, N50, gap count, T2T telomere-capped sequences, "
        "BUSCO completeness recovery (Fragmented/Missing -> Complete), and QUAST reference fraction or misassemblies."
    ),
}

BATCH_TABLES = {
    "reads_qc": ["01_illumina_reads_qc.tsv", "02_long_reads_qc.tsv"],
    "overlaps": ["03_assembly_step_progression.tsv", "04_overlap_merging_audit.tsv", "04b_overlap_merged_pairs.tsv"],
    "polishing": ["05_polishing_iterations.tsv"],
    "decontamination": ["07_exclusion_and_decontamination.tsv"],
    "final_qc": [
        "03_assembly_step_progression.tsv",
        "08_quast_comparison.tsv",
        "09_busco_comparison.tsv",
        "06_telomeres_and_organelles.tsv",
    ],
}


def read_tables_bundle(paths, max_rows, context_window):
    chunks = []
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
    return llm_common.cap_text("\n\n".join(chunks), context_window, floor=2000)


def run_one_insight(task, input_paths, out_md, endpoint, model, api_key, context_window, timeout, title=""):
    bundle = read_tables_bundle(input_paths, max_rows=80, context_window=context_window)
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
    header = (
        f"**AI summary** — Automatic interpretation by an LLM; MUST always verify against the data — "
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
            selected = ["reads_qc", "overlaps", "polishing", "decontamination", "final_qc"]
        else:
            selected = [t for t in raw_tasks if t in BATCH_TABLES]

        tables_dir = os.path.join(a.outdir, "QC_and_others", "tables")
        ai_dir = os.path.join(a.outdir, "QC_and_others", "ai_insights")
        timed_out = False
        for t_name in selected:
            out_md = os.path.join(ai_dir, f"{t_name}.ai_insight.md")
            t_paths = [os.path.join(tables_dir, fn) for fn in BATCH_TABLES[t_name] if os.path.isfile(os.path.join(tables_dir, fn))]
            if not t_paths:
                continue
            if timed_out:
                write_timeout_placeholder(out_md)
                continue
            try:
                run_one_insight(
                    t_name, t_paths, out_md, a.endpoint, a.model, a.api_key, a.context_window, a.timeout, title=a.name
                )
            except llm_common.LLMTimeout as exc:
                llm_common.log(f"[llm_insight] TIMEOUT on '{t_name}': {exc}")
                timed_out = True
                write_timeout_placeholder(out_md)
            except llm_common.LLMClientError as exc:
                secrets = llm_common.secret_values(endpoint=a.endpoint, api_key=a.api_key)
                llm_common.log(f"[llm_insight] permanent client error on '{t_name}': {llm_common.mask(str(exc), secrets)[0]}; stopping remaining AI insight calls.")
                break
            except Exception as exc:
                secrets = llm_common.secret_values(endpoint=a.endpoint, api_key=a.api_key)
                llm_common.log(f"[llm_insight] error on '{t_name}': {llm_common.mask(str(exc), secrets)[0]}; skipping.")
        llm_common.redact_outputs(os.path.join(a.outdir, "QC_and_others"), endpoint=a.endpoint, api_key=a.api_key)
        return 42 if timed_out else 0

    if a.input:
        out_md = a.out or (a.input[0] + ".ai_insight.md")
        try:
            run_one_insight(a.task, a.input, out_md, a.endpoint, a.model, a.api_key, a.context_window, a.timeout, title=a.name)
        except llm_common.LLMTimeout:
            write_timeout_placeholder(out_md)
            return 42
        except Exception as exc:
            secrets = llm_common.secret_values(endpoint=a.endpoint, api_key=a.api_key)
            llm_common.log(f"[llm_insight] error: {llm_common.mask(str(exc), secrets)[0]}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
