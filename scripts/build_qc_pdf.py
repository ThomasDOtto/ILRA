#!/usr/bin/env python3
"""Compile ILRA v2.0 unified multi-page QC PDF and optional AI commentary slides.

Workflow:
  1. Builds <outdir>/QC_and_others/<name>_ILRA_QC_summary.pdf combining rendered summary
     table cards, embedded PNG plots, and existing PDF figures (BUSCO, Step 1 contig distributions,
     long-read distributions, SyRI/plotsr synteny, Gantt chart).
  2. When LLM_ENDPOINT is configured and --ai-pdf yes is passed, queries the OpenAI-compatible
     endpoint via llm_common.py (redacting secrets) and interleaves landscape A4 AI commentary
     cards into <outdir>/QC_and_others/<name>_ILRA_QC_commented.pdf.
"""

import argparse
import csv
import glob
import io
import os
import re
import sys
import textwrap
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import llm_common

SYS_PROMPT = "\n".join(
    [
        "You are an expert genome assembly bioinformatician evaluating ILRA v2.0 quality control tables.",
        "Summarise the table metrics in 2-4 concise, factual bullet points.",
        "Highlight contiguity gains, overlap merges, polishing corrections, telomere completeness, or anomalies.",
        "Never invent numbers not present in the provided table. Respond in English.",
    ]
)

TABLE_SECTIONS = [
    ("03_assembly_step_progression.tsv", "Step-by-Step Assembly Progression", "Evaluate contig count reduction, N50 improvement, total assembly size stability, and gap statistics across ILRA steps."),
    ("10_read_concordance_and_kmer_qc.tsv", "Read Concordance, Clonality & Meryl k=21 QV", "Evaluate short/long-read mapping %, consensus disagreements, mixed/heterozygous sites, unspanned vs. spanned clip hotspots, meryl k=21 Merqury QV, and assembly-to-kmer genome size ratio."),
    ("01_illumina_reads_qc.tsv", "Illumina Short-Read QC", "Evaluate paired-end Illumina read counts, Q30 percentage, GC content, and estimated genome sequencing depth."),
    ("02_long_reads_qc.tsv", "Long-Read Input QC", "Evaluate long-read count, read N50, median length, and sequencing coverage depth."),
    ("02b_host_depletion.tsv", "Host-Read Depletion Summary", "Evaluate percentage of host DNA reads removed and target reads rescued before assembly finishing."),
    ("04_overlap_merging_audit.tsv", "Step 2b Overlap Merging Audit", "Evaluate candidate terminal overlaps vs. pairs passing Illumina depth validation and merged contigs."),
    ("05_polishing_iterations.tsv", "Step 4 Iterative Short-Read Polishing", "Evaluate SNP, insertion, and deletion corrections across polishing iterations and convergence."),
    ("07_exclusion_and_decontamination.tsv", "Contig Exclusions & Decontamination", "Evaluate contigs excluded for short size, containment, lack of coverage, or taxonomic/FCS contamination."),
    ("09_busco_comparison.tsv", "BUSCO Completeness (Pre- vs. Post-ILRA)", "Compare complete, fragmented, duplicated, and missing BUSCO orthologs before and after ILRA."),
    ("11_proteome_orf_integrity.tsv", "Proteome & ORF Integrity (Pre- vs. Post-ILRA)", "Compare intact ORFs, exact 100%-identical proteins, frameshifts, and internal stops before and after ILRA."),
    ("08_quast_comparison.tsv", "QUAST Evaluation (Pre- vs. Post-ILRA)", "Compare genome fraction, duplication ratio, NGA50, mismatches, indels, and misassemblies."),
    ("06_telomeres_and_organelles.tsv", "Telomeres, Stoichiometry & Circularization", "Assess T2T chromosomes, per-contig depth vs. nuclear median, untrimmed terminal self-overlaps, and circularized organelles."),
]


def clean_md_for_pdf(text):
    text = text or ""
    # Preserve arrows, minus signs, dashes, and scientific inequalities in standard PDF fonts
    for src, dst in (
        ("\u2192", "->"),
        ("\u2190", "<-"),
        ("\u2194", "<->"),
        ("\u2212", "-"),
        ("\u2013", "-"),
        ("\u2014", " -- "),
        ("\u2265", ">="),
        ("\u2264", "<="),
        ("\u2248", "~"),
        ("\u00d7", "x"),
        ("\u00b1", "+/-"),
    ):
        text = text.replace(src, dst)
    text = re.sub(r"(?m)^#{1,6}\s+", "", text)
    text = re.sub(r"\*{1,3}(.*?)\*{1,3}", r"\1", text)
    text = re.sub(r"__(.*?)__", r"\1", text)
    text = re.sub(r"(?:(?<=^)|(?<=\s))_([^_\s][^_\n]*?)_(?=$|[\s.,;:!?)])", r"\1", text)
    text = re.sub(r"`([^`]+)`", r"\1", text)
    text = re.sub(r":(?:span|sample)\[([^\]]*)\]\s*\{[^}]*\}", r"\1", text)
    text = re.sub(r":(?:span|sample)\[([^\]]*)\]\s*\(\.text-\w+\)", r"\1", text)
    text = re.sub(r":(?:span|sample)\[([^\]]*)\]", r"\1", text)
    text = re.sub(r"\s*\{\s*\.text-(?:red|orange|yellow|green)\s*\}", "", text)
    text = re.sub(r"\s*\*{1,3}\{\s*\.text-(?:red|orange|yellow|green)\s*\}\*{1,3}", "", text)
    text = re.sub(r"\s+\.text-(?:red|orange|yellow|green)\b", "", text)
    text = re.sub(r"\s*\(\.text-(?:red|orange|yellow|green)\)", "", text)
    text = re.sub(r"[^\x00-\x7F\u00A0-\u024F\u2022]", "", text)
    return text.strip()


def read_tsv(path, max_rows=28):
    if not os.path.isfile(path):
        return [], []
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        rows = [r for r in csv.reader(fh, delimiter="\t") if any(c.strip() for c in r)]
    if not rows:
        return [], []
    return rows[0], rows[1 : max_rows + 1]


def ask_ai_slide(endpoint, model, api_key, ctx_win, prompt, raw_tsv, timeout=180):
    capped = llm_common.cap_text(raw_tsv, ctx_win)
    msgs = [
        {"role": "system", "content": SYS_PROMPT},
        {"role": "user", "content": f"Task: {prompt}\n\nTable:\n{capped}"},
    ]
    secrets = llm_common.secret_values(endpoint=endpoint, api_key=api_key)
    try:
        ans, usage = llm_common.chat_completion(endpoint, model, api_key, msgs, timeout=timeout)
        ans, _ = llm_common.mask(ans or "", secrets)
        return ans, usage
    except (llm_common.LLMTimeout, llm_common.LLMClientError):
        raise
    except Exception as exc:
        print(f"[ILRA QC PDF AI] Warning: {llm_common.mask(str(exc), secrets)[0]}", flush=True)
        return "", {}


def render_matplotlib_pages(outdir, name, do_ai):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.backends.backend_pdf import PdfPages
    except ImportError:
        return None, None

    tables_dir = os.path.join(outdir, "QC_and_others", "tables")
    endpoint = os.environ.get("LLM_ENDPOINT", "").strip()
    api_key = os.environ.get("LLM_API_KEY", "dummy")
    model = llm_common.resolve_model(endpoint, os.environ.get("LLM_MODEL", "").strip(), api_key=api_key) if (do_ai and endpoint) else os.environ.get("LLM_MODEL", "").strip()
    ctx_win = int(os.environ.get("LLM_CONTEXT_WINDOW") or "128000")
    timeout = int(os.environ.get("LLM_TIMEOUT") or "300")
    use_ai = bool(do_ai and endpoint and model)

    base_buf = io.BytesIO()
    ai_buf = io.BytesIO() if use_ai else None

    def add_table_slide(pdf_objs, title, headers, rows):
        fig, ax = plt.subplots(figsize=(11.69, 8.27))
        ax.axis("off")
        ax.text(0.03, 0.94, f"ILRA v2.1 QC — {title} ({name})", fontsize=14, fontweight="bold", color="#1c3d5a", va="top", transform=ax.transAxes)
        disp_rows = [[c[:38] + ("..." if len(c) > 38 else "") for c in (r + ["-"] * len(headers))[: len(headers)]] for r in rows[:22]]
        disp_hdr = [h[:28] for h in headers]
        tbl = ax.table(cellText=disp_rows, colLabels=disp_hdr, loc="upper center", bbox=[0.03, 0.06, 0.94, 0.83])
        tbl.auto_set_font_size(False)
        tbl.set_fontsize(8)
        for (r_i, _), cell in tbl.get_celld().items():
            cell.set_edgecolor("#cbd5e1")
            if r_i == 0:
                cell.set_facecolor("#eef2f7")
                cell.set_text_props(weight="bold", color="#1e3a5f")
            elif r_i % 2 == 0:
                cell.set_facecolor("#f9fbfd")
        for p in pdf_objs:
            p.savefig(fig)
        plt.close(fig)

    def _wrap_ai_lines(cleaned_txt, wrap_w):
        lines_out = []
        for ln in cleaned_txt.splitlines():
            s = ln.strip()
            if not s:
                if lines_out and lines_out[-1] != "":
                    lines_out.append("")
                continue
            if s.startswith("- ") or s.startswith("* "):
                bullet_s = "\u2022 " + s[2:].strip()
                lines_out.extend(textwrap.wrap(bullet_s, width=wrap_w, subsequent_indent="  "))
            else:
                lines_out.extend(textwrap.wrap(s, width=wrap_w))
        while lines_out and lines_out[-1] == "":
            lines_out.pop()
        return lines_out

    def add_ai_card(pdf_obj, title, ai_text, usage_info, model_id, tsv_name):
        cleaned = clean_md_for_pdf(ai_text)
        fsize, wrap_w, lspace, max_ln = 10.5, 96, 1.38, 25
        wrapped = _wrap_ai_lines(cleaned, wrap_w)
        if len(wrapped) > max_ln:
            fsize, wrap_w, lspace, max_ln = 9.4, 108, 1.30, 31
            wrapped = _wrap_ai_lines(cleaned, wrap_w)
        if len(wrapped) > max_ln:
            fsize, wrap_w, lspace, max_ln = 8.5, 118, 1.24, 36
            wrapped = _wrap_ai_lines(cleaned, wrap_w)
        chunks = [wrapped[i : i + max_ln] for i in range(0, max(1, len(wrapped)), max_ln)]
        secs = float((usage_info or {}).get("duration_s", 0.0) or 0.0)
        toks = llm_common.answer_tokens(usage_info)
        tps = (toks / secs) if secs > 0 else 0.0
        stamp = time.strftime("%Y-%m-%d %H:%M UTC", time.gmtime())
        footer_txt = (
            "AI summary -- Automatic interpretation by an LLM; MUST always verify against the data\n"
            f"Generated by {model_id} on {stamp}, {tps:.0f} TPS, {secs:.1f} seconds -- Table parsed: {tsv_name}"
        )
        clean_t = clean_md_for_pdf(title)
        for ci, chunk in enumerate(chunks, 1):
            fig, ax = plt.subplots(figsize=(11.69, 8.27))
            ax.axis("off")
            rect = plt.Rectangle((0.04, 0.06), 0.92, 0.88, transform=ax.transAxes, facecolor="#f8fafc", edgecolor="#2563eb", linewidth=2)
            ax.add_patch(rect)
            hdr_t = f"AI Summary: {clean_t}" + (f" ({ci}/{len(chunks)})" if len(chunks) > 1 else "")
            ax.text(0.07, 0.89, hdr_t, transform=ax.transAxes, fontsize=15, fontweight="bold", color="#1d4ed8", va="top")
            ax.text(0.07, 0.81, "\n".join(chunk), transform=ax.transAxes, fontsize=fsize, color="#1f2937", va="top", linespacing=lspace)
            ax.text(0.07, 0.08, footer_txt, transform=ax.transAxes, fontsize=8, color="#64748b", style="italic", va="bottom")
            pdf_obj.savefig(fig)
            plt.close(fig)

    def add_png_slide(pdf_objs, png_path, caption):
        try:
            img = plt.imread(png_path)
        except Exception:
            return
        fig, ax = plt.subplots(figsize=(11.69, 8.27))
        ax.imshow(img)
        ax.axis("off")
        ax.set_title(caption, fontsize=13, fontweight="bold", color="#1c3d5a", pad=10)
        for p in pdf_objs:
            p.savefig(fig)
        plt.close(fig)

    pdf_base = PdfPages(base_buf)
    pdf_ai = PdfPages(ai_buf) if use_ai else None
    targets = [pdf_base] + ([pdf_ai] if pdf_ai else [])

    timed_out = False
    client_failed = False
    ai_cards_added = 0
    diag_md = os.path.join(outdir, "QC_and_others", "ai_insights", "diagnostics.ai_insight.md")
    if pdf_ai is not None and os.path.isfile(diag_md):
        with open(diag_md, "r", encoding="utf-8", errors="replace") as dfh:
            dlines = [ln.strip() for ln in dfh if ln.strip()]
        if len(dlines) > 1:
            dbody = "\n".join(dlines[1:])
            if not llm_common.is_degraded(dbody):
                add_ai_card(pdf_ai, "Cross-Table Diagnostic Audit (All Steps)", dbody, {}, model or "LLM", "01..11_cross_table_digest")
                ai_cards_added += 1
    for fname, sec_title, ai_prompt in TABLE_SECTIONS:
        tpath = os.path.join(tables_dir, fname)
        hdr, rws = read_tsv(tpath)
        if not hdr or not rws:
            continue
        add_table_slide(targets, sec_title, hdr, rws)
        if pdf_ai is not None and not client_failed:
            if timed_out:
                add_ai_card(pdf_ai, sec_title, "ai_insights timeout. Please try again.", {}, model, fname)
                ai_cards_added += 1
                continue
            raw_txt = open(tpath, "r", encoding="utf-8", errors="replace").read()
            try:
                ai_txt, usage = ask_ai_slide(endpoint, model, api_key, ctx_win, ai_prompt, raw_txt, timeout=timeout)
            except llm_common.LLMTimeout:
                timed_out = True
                add_ai_card(pdf_ai, sec_title, "ai_insights timeout. Please try again.", {}, model, fname)
                ai_cards_added += 1
                continue
            except llm_common.LLMClientError as exc:
                secrets = llm_common.secret_values(endpoint=endpoint, api_key=api_key)
                print(f"[ILRA QC PDF AI] Permanent client error ({llm_common.mask(str(exc), secrets)[0]}); skipping remaining AI PDF slides.", flush=True)
                client_failed = True
                continue
            if ai_txt and not llm_common.is_degraded(ai_txt):
                add_ai_card(pdf_ai, sec_title, ai_txt, usage, model, fname)
                ai_cards_added += 1

    png_candidates = [
        (os.path.join(outdir, "QC_and_others", "plots", "long_reads_qc_distributions.png"), "Long-Read Length Distribution"),
        (os.path.join(outdir, "QC_and_others", "plots", "pipeline_gantt_chart.png"), "Pipeline Step Execution Timeline"),
    ]
    for bp in sorted(glob.glob(os.path.join(outdir, "7.Stats", "busco_results", "*", "busco_figure.png"))):
        png_candidates.append((bp, f"BUSCO Summary ({os.path.basename(os.path.dirname(bp))})"))
    for sn in sorted(glob.glob(os.path.join(outdir, "7.Stats", "blobdir_results", "*snail*.png"))):
        png_candidates.append((sn, f"BlobToolKit Snail Plot ({os.path.basename(sn)})"))
    for ng in sorted(glob.glob(os.path.join(outdir, "7.Stats", "NGenomeSyn", "*.png")))[:6]:
        png_candidates.append((ng, f"NGenomeSyn Synteny ({os.path.basename(ng)})"))

    for png_p, cap in png_candidates:
        if os.path.isfile(png_p):
            add_png_slide(targets, png_p, cap)

    pdf_base.close()
    if pdf_ai is not None:
        pdf_ai.close()
    return base_buf.getvalue(), (ai_buf.getvalue() if (ai_buf is not None and ai_cards_added > 0) else None)


def append_existing_pdfs(lead_bytes, extra_pdf_paths, out_pdf_path):
    valid_extras = [p for p in extra_pdf_paths if os.path.isfile(p) and os.path.getsize(p) > 0]
    try:
        from pypdf import PdfReader, PdfWriter
        writer = PdfWriter()
        if lead_bytes:
            for page in PdfReader(io.BytesIO(lead_bytes)).pages:
                writer.add_page(page)
        for p in valid_extras:
            try:
                for page in PdfReader(p).pages:
                    writer.add_page(page)
            except Exception:
                continue
        if len(writer.pages) > 0:
            with open(out_pdf_path, "wb") as fh:
                writer.write(fh)
            return True
    except ImportError:
        if lead_bytes:
            with open(out_pdf_path, "wb") as fh:
                fh.write(lead_bytes)
            return True
    return False


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--name", required=True)
    ap.add_argument("--ai-pdf", default="yes")
    args = ap.parse_args()

    qc_dir = os.path.join(args.outdir, "QC_and_others")
    os.makedirs(qc_dir, exist_ok=True)

    extra_pdfs = [
        os.path.join(args.outdir, "1.Filtering", "Contig_length_distribution.pdf"),
        os.path.join(args.outdir, "1.Filtering", "Contig_length_distribution_after_filtering.pdf"),
    ]
    extra_pdfs.extend(sorted(glob.glob(os.path.join(args.outdir, "7.Stats", "busco_results", "*.pdf"))))
    extra_pdfs.append(os.path.join(args.outdir, "7.Stats", "plotsr_results", "plotsr_assembly_reference_plot.pdf"))

    base_bytes, ai_bytes = render_matplotlib_pages(args.outdir, args.name, args.ai_pdf == "yes")

    summary_pdf = os.path.join(qc_dir, f"{args.name}_ILRA_QC_summary.pdf")
    if append_existing_pdfs(base_bytes, extra_pdfs, summary_pdf):
        print(f"Wrote unified QC summary PDF: {summary_pdf}")

    if ai_bytes:
        comm_pdf = os.path.join(qc_dir, f"{args.name}_ILRA_QC_commented.pdf")
        if append_existing_pdfs(ai_bytes, extra_pdfs, comm_pdf):
            secrets = llm_common.secret_values(
                endpoint=os.environ.get("LLM_ENDPOINT"),
                api_key=os.environ.get("LLM_API_KEY"),
            )
            llm_common.scrub_file(comm_pdf, secrets)
            print(f"Wrote AI-commented QC PDF: {comm_pdf}", flush=True)
    if os.environ.get("LLM_ENDPOINT"):
        llm_common.redact_outputs(
            qc_dir,
            endpoint=os.environ.get("LLM_ENDPOINT"),
            api_key=os.environ.get("LLM_API_KEY"),
        )


if __name__ == "__main__":
    main()
