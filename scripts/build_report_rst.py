#!/usr/bin/env python3
"""Generate Sphinx index.rst (and standalone HTML fallback) for ILRA v2.0 final_report.html."""

import argparse
import csv
import glob
import html
import os
import re


def esc(val):
    return html.escape(str(val or ""), quote=True)


def read_tsv_rows(path):
    if not os.path.isfile(path):
        return [], []
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        reader = csv.reader(fh, delimiter="\t")
        rows = [r for r in reader if any(c.strip() for c in r)]
    if not rows:
        return [], []
    return rows[0], rows[1:]


def rst_list_table(title, headers, rows):
    if not headers or not rows:
        return ""
    lines = [f"\n.. list-table:: {title}", "   :header-rows: 1\n"]
    lines.append("   * - " + headers[0])
    for h in headers[1:]:
        lines.append("     - " + h)
    for r in rows:
        padded = list(r) + ["-"] * max(0, len(headers) - len(r))
        lines.append("   * - " + (padded[0] or "-"))
        for cell in padded[1 : len(headers)]:
            lines.append("     - " + (cell or "-"))
    lines.append("")
    return "\n".join(lines)


def html_table(title, headers, rows):
    if not headers or not rows:
        return ""
    th = "".join(f"<th>{esc(h)}</th>" for h in headers)
    trs = []
    for r in rows:
        padded = list(r) + ["-"] * max(0, len(headers) - len(r))
        tds = "".join(f"<td>{esc(c)}</td>" for c in padded[: len(headers)])
        trs.append(f"<tr>{tds}</tr>")
    cap = f"<caption>{esc(title)}</caption>" if title else ""
    return f'<table class="docutils align-default">{cap}<thead><tr>{th}</tr></thead><tbody>{"".join(trs)}</tbody></table>'


def render_ai_box_html(md_path):
    if not os.path.isfile(md_path):
        return ""
    try:
        with open(md_path, "r", encoding="utf-8", errors="replace") as fh:
            lines = [ln.strip() for ln in fh if ln.strip()]
    except OSError:
        return ""
    if not lines:
        return ""

    def fmt_inline(s):
        out = esc(s)
        out = re.sub(r"\*\*(.+?)\*\*", r"<strong>\1</strong>", out)
        out = re.sub(r"`(.+?)`", r"<code>\1</code>", out)
        return out

    stamp = fmt_inline(lines[0])
    body = "".join(f'<p class="ilra-ai-p">{fmt_inline(ln)}</p>' for ln in lines[1:])
    return (
        f'<div class="ilra-ai-box">'
        f'<div class="ilra-ai-stamp">&#x1F916; {stamp}</div>'
        f"{body}</div>"
    )


def discover_links(outdir, rel_prefix=""):
    """Find interactive HTML/PDF/TSV artifacts inside outdir and return relative hrefs."""
    items = []

    def check_add(category, label, rel_path):
        full = os.path.join(outdir, rel_path)
        if os.path.isfile(full):
            href = f"{rel_prefix}{rel_path}" if rel_prefix else rel_path
            items.append((category, label, href))

    check_add("Executive", "Improved Assembly FASTA", f"{os.path.basename(glob.glob(os.path.join(outdir, '*.ILRA.fasta'))[0])}" if glob.glob(os.path.join(outdir, "*.ILRA.fasta")) else "__none__")
    check_add("Executive", "Excluded Contigs Audit (Excluded.contigs.fofn)", "Excluded.contigs.fofn")
    check_add("MultiQC", "MultiQC Interactive Summary Report", "QC_and_others/multiqc/multiqc_report.html")
    check_add("Reads_QC", "fastp Illumina Read-QC Report (HTML)", "0.Read_QC/fastp_illumina_qc.html")
    check_add("Reads_QC", "Long-Read Length Distribution Plot (PDF)", "QC_and_others/plots/long_reads_qc_distributions.pdf")
    for fq_html in sorted(glob.glob(os.path.join(outdir, "0.Read_QC", "*_fastqc.html"))) or sorted(glob.glob(os.path.join(outdir, "7.Stats", "*_fastqc.html"))):
        rel = os.path.relpath(fq_html, outdir).replace(os.sep, "/")
        check_add("Reads_QC", f"FastQC Report ({os.path.basename(fq_html)})", rel)
    check_add("Step1", "Step 1 Contig Length Distribution Plot (PDF)", "1.Filtering/Contig_length_distribution.pdf")
    check_add("Step6", "Recentrifuge Taxonomic Contamination Interactive Chart", "6.Decontamination/recentrifuge_contamination_report.html")
    check_add("QUAST", "QUAST Pre- vs. Post-ILRA HTML Report", "7.Stats/quast_results/latest/report.html")
    check_add("QUAST", "QUAST Icarus Contig Alignment Browser", "7.Stats/quast_results/latest/icarus.html")
    for bp in sorted(glob.glob(os.path.join(outdir, "7.Stats", "busco_results", "*.pdf"))) + sorted(glob.glob(os.path.join(outdir, "7.Stats", "busco_results", "*", "busco_figure.png"))):
        rel = os.path.relpath(bp, outdir).replace(os.sep, "/")
        check_add("BUSCO", f"BUSCO Completeness Plot ({os.path.basename(bp)})", rel)
    check_add("Synteny", "SyRI + plotsr Chromosome Synteny & Rearrangements (PDF)", "7.Stats/plotsr_results/plotsr_assembly_reference_plot.pdf")
    for ng in sorted(glob.glob(os.path.join(outdir, "7.Stats", "NGenomeSyn", "*.png"))):
        rel = os.path.relpath(ng, outdir).replace(os.sep, "/")
        check_add("Synteny", f"NGenomeSyn Alignment ({os.path.basename(ng)})", rel)
    for sn in sorted(glob.glob(os.path.join(outdir, "7.Stats", "blobdir_results", "*snail*.png"))):
        rel = os.path.relpath(sn, outdir).replace(os.sep, "/")
        check_add("Tapestry", f"BlobToolKit Snail Plot ({os.path.basename(sn)})", rel)
    check_add("Tapestry", "Tapestry Interactive Chromosome & Telomere Report", "7.Stats/tapestry_results/out/report.html")
    for tap_h in sorted(glob.glob(os.path.join(outdir, "7.Stats", "tapestry_results", "out", "*.html"))):
        rel = os.path.relpath(tap_h, outdir).replace(os.sep, "/")
        if os.path.basename(tap_h) != "report.html":
            check_add("Tapestry", f"Tapestry Interactive View ({os.path.basename(tap_h)})", rel)
    check_add("Timing", "Pipeline Execution Gantt Chart (PDF)", "QC_and_others/plots/pipeline_gantt_chart.pdf")
    check_add("Provenance", "Effective Run Parameters YAML (Redacted)", "provenance/run_parameters_latest.yaml")
    check_add("Provenance", "Run History Log (TSV)", "provenance/run_history.tsv")
    check_add("Provenance", "Software & Tool Versions", "provenance/tool_versions.txt")
    check_add("Provenance", "Input & Reference Checksums (TSV)", "provenance/reference_checksums.tsv")
    return items


def build_sections(outdir, name, sphinx_mode=True):
    """Build structured report sections with tables, links, plots, and optional AI insights."""
    tables_dir = os.path.join(outdir, "QC_and_others", "tables")
    ai_dir = os.path.join(outdir, "QC_and_others", "ai_insights")
    # In Sphinx mode, index.rst lives in <outdir>/sphinx_report/ and links in final_report.html are relative to <outdir>/
    links = discover_links(outdir, rel_prefix="../" if False else "")

    def links_by_cat(cats):
        return [(lbl, href) for (c, lbl, href) in links if c in cats]

    sections = []

    # 1. Executive Summary & Assembly Step Progression
    h3, r3 = read_tsv_rows(os.path.join(tables_dir, "03_assembly_step_progression.tsv"))
    sections.append({
        "id": "assembly-progression",
        "title": f"1. Executive Summary & Step-by-Step Assembly Progression ({name})",
        "intro": "Contig count, total base pairs, N50, L50, GC%, and gap tracts tracked across every active ILRA stage.",
        "tables": [("Step-by-step assembly metrics", h3, r3, "QC_and_others/tables/03_assembly_step_progression.tsv")],
        "links": links_by_cat({"Executive", "MultiQC"}),
        "images": [],
        "ai_html": render_ai_box_html(os.path.join(ai_dir, "final_qc.ai_insight.md")),
    })

    # 2. Input Sequencing Read QC (Read-QC-Only)
    h1, r1 = read_tsv_rows(os.path.join(tables_dir, "01_illumina_reads_qc.tsv"))
    h2, r2 = read_tsv_rows(os.path.join(tables_dir, "02_long_reads_qc.tsv"))
    lr_png = "QC_and_others/plots/long_reads_qc_distributions.png"
    imgs_r = [lr_png] if os.path.isfile(os.path.join(outdir, lr_png)) else []
    sections.append({
        "id": "input-read-qc",
        "title": "2. Input Sequencing Read QC (Short & Long Reads — QC-Only)",
        "intro": "Standalone read-level quality and coverage depth diagnostics (ILRA never trims or alters input reads).",
        "tables": [
            ("Paired-end Illumina short reads", h1, r1, "QC_and_others/tables/01_illumina_reads_qc.tsv"),
            ("Long reads (corrected / raw)", h2, r2, "QC_and_others/tables/02_long_reads_qc.tsv"),
        ],
        "links": links_by_cat({"Reads_QC"}),
        "images": imgs_r,
        "ai_html": render_ai_box_html(os.path.join(ai_dir, "reads_qc.ai_insight.md")),
    })

    # 3. Contig Filtering, Overlap Merging & Reference Ordering (Steps 1–3)
    h4, r4 = read_tsv_rows(os.path.join(tables_dir, "04_overlap_merging_audit.tsv"))
    h4b, r4b = read_tsv_rows(os.path.join(tables_dir, "04b_overlap_merged_pairs.tsv"))
    sections.append({
        "id": "overlaps-and-ordering",
        "title": "3. Size Filtering, Overlap Merging & Reference Ordering (Steps 1–3)",
        "intro": "Self-MegaBLAST containment filtering, Illumina-depth-validated terminal overlap merging, and ABACAS2 ordering.",
        "tables": [
            ("Step 2b overlap merging audit", h4, r4, "QC_and_others/tables/04_overlap_merging_audit.tsv"),
            ("Merged contig pairs", h4b, r4b[:50], "QC_and_others/tables/04b_overlap_merged_pairs.tsv"),
        ],
        "links": links_by_cat({"Step1"}),
        "images": [],
        "ai_html": render_ai_box_html(os.path.join(ai_dir, "overlaps.ai_insight.md")),
    })

    # 4. Short-Read Polishing & Organelle Circularization (Steps 4–5)
    h5, r5 = read_tsv_rows(os.path.join(tables_dir, "05_polishing_iterations.tsv"))
    sections.append({
        "id": "polishing-and-circularization",
        "title": "4. Iterative Short-Read Polishing & Circularization (Steps 4–5)",
        "intro": "Per-iteration SNPs, insertions, and deletions corrected by iCORN2 (native .fastq.gz SNP-o-matic) or Pilon.",
        "tables": [("Iterative polishing corrections", h5, r5, "QC_and_others/tables/05_polishing_iterations.tsv")],
        "links": [],
        "images": [],
        "ai_html": render_ai_box_html(os.path.join(ai_dir, "polishing.ai_insight.md")),
    })

    # 5. Contig Exclusions & Decontamination (Step 6)
    h7, r7 = read_tsv_rows(os.path.join(tables_dir, "07_exclusion_and_decontamination.tsv"))
    sections.append({
        "id": "decontamination",
        "title": "5. Contig Exclusions & Contamination Screening (Step 6)",
        "intro": "Summary of excluded contigs across pipeline steps and taxonomic / GenBank FCS contamination screening.",
        "tables": [("Exclusion & decontamination summary", h7, r7, "QC_and_others/tables/07_exclusion_and_decontamination.tsv")],
        "links": links_by_cat({"Step6"}),
        "images": [],
        "ai_html": render_ai_box_html(os.path.join(ai_dir, "decontamination.ai_insight.md")),
    })

    # 6. Pre- vs. Post-ILRA Completeness, Telomeres & Synteny (Step 7)
    h8, r8 = read_tsv_rows(os.path.join(tables_dir, "08_quast_comparison.tsv"))
    h9, r9 = read_tsv_rows(os.path.join(tables_dir, "09_busco_comparison.tsv"))
    h6, r6 = read_tsv_rows(os.path.join(tables_dir, "06_telomeres_and_organelles.tsv"))
    sections.append({
        "id": "final-qc-and-synteny",
        "title": "6. Assembly Completeness (BUSCO, QUAST), Telomeres & Synteny (Step 7)",
        "intro": "Side-by-side pre-ILRA vs. post-ILRA QUAST and BUSCO evaluations, telomere-to-telomere (T2T) motif audit, and synteny links.",
        "tables": [
            ("BUSCO completeness comparison (pre- vs. post-ILRA)", h9, r9, "QC_and_others/tables/09_busco_comparison.tsv"),
            ("QUAST assembly evaluation (pre- vs. post-ILRA)", h8, r8, "QC_and_others/tables/08_quast_comparison.tsv"),
            ("Per-sequence telomere & circularization audit (first 60 sequences)", h6, r6[:60], "QC_and_others/tables/06_telomeres_and_organelles.tsv"),
        ],
        "links": links_by_cat({"QUAST", "BUSCO", "Synteny", "Tapestry"}),
        "images": [],
        "ai_html": "",
    })

    # 7. Pipeline Timing & Provenance
    ht, rt = read_tsv_rows(os.path.join(outdir, "provenance", "step_times.tsv"))
    gantt_png = "QC_and_others/plots/pipeline_gantt_chart.png"
    imgs_t = [gantt_png] if os.path.isfile(os.path.join(outdir, gantt_png)) else []
    sections.append({
        "id": "timing-and-provenance",
        "title": "7. Pipeline Timing & Reproducibility Provenance",
        "intro": "Wall-clock execution time per step, redacted YAML rerun file, and exact tool versions/checksums.",
        "tables": [("Pipeline step timing", ht, rt, "provenance/step_times.tsv")],
        "links": links_by_cat({"Timing", "Provenance"}),
        "images": imgs_t,
        "ai_html": "",
    })
    return sections


def write_rst(sections, name, rst_path):
    title = f"ILRA v2.0 Final Report — {name}"
    bar = "=" * len(title)
    out = [title, bar, "", ".. contents:: Report Sections", "   :depth: 2", "   :local:", ""]
    for sec in sections:
        out.append(sec["title"])
        out.append("-" * len(sec["title"]))
        out.append("")
        out.append(sec["intro"])
        out.append("")
        if sec["ai_html"]:
            out.append(".. raw:: html\n")
            out.append(f"   {sec['ai_html']}\n")
        for t_title, hdr, rows, tsv_rel in sec["tables"]:
            if hdr and rows:
                out.append(rst_list_table(t_title, hdr, rows))
                out.append(".. raw:: html\n")
                out.append(f'   <p><a class="ilra-dl" href="{esc(tsv_rel)}" target="_blank">Download TSV ({esc(os.path.basename(tsv_rel))})</a></p>\n')
        for img_rel in sec["images"]:
            out.append(".. raw:: html\n")
            out.append(f'   <div class="ilra-plot"><img src="{esc(img_rel)}" alt="{esc(os.path.basename(img_rel))}"/></div>\n')
        if sec["links"]:
            out.append(".. raw:: html\n")
            out.append('   <ul class="ilra-links">')
            for lbl, href in sec["links"]:
                out.append(f'   <li><a href="{esc(href)}" target="_blank" rel="noopener noreferrer">{esc(lbl)}</a></li>')
            out.append("   </ul>\n")
        out.append("")
    with open(rst_path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(out))


def write_standalone_html(sections, name, html_path, css_text, js_text):
    # TODO(security): final_report.html is a static local file opened via file:// or static HTTP; inline CSS/JS are self-contained without external CDNs, and Content-Security-Policy restricts object-src/base-uri.
    nav_items = "".join(f'<li><a href="#{esc(s["id"])}">{esc(s["title"])}</a></li>' for s in sections)
    sec_blocks = []
    for sec in sections:
        parts = [f'<section id="{esc(sec["id"])}">', f'<h2>{esc(sec["title"])}</h2>', f'<p>{esc(sec["intro"])}</p>']
        if sec["ai_html"]:
            parts.append(sec["ai_html"])
        for t_title, hdr, rows, tsv_rel in sec["tables"]:
            if hdr and rows:
                parts.append(html_table(t_title, hdr, rows))
                parts.append(f'<p><a class="ilra-dl" href="{esc(tsv_rel)}" target="_blank">Download TSV ({esc(os.path.basename(tsv_rel))})</a></p>')
        for img_rel in sec["images"]:
            parts.append(f'<div class="ilra-plot"><img src="{esc(img_rel)}" alt="{esc(os.path.basename(img_rel))}"/></div>')
        if sec["links"]:
            lis = "".join(f'<li><a href="{esc(href)}" target="_blank" rel="noopener noreferrer">{esc(lbl)}</a></li>' for lbl, href in sec["links"])
            parts.append(f'<ul class="ilra-links">{lis}</ul>')
        parts.append("</section>")
        sec_blocks.append("\n".join(parts))

    doc = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8"/>
<meta name="viewport" content="width=device-width, initial-scale=1"/>
<meta http-equiv="Content-Security-Policy" content="default-src 'self' 'unsafe-inline' data:; object-src 'none'; base-uri 'none';"/>
<title>{esc(f"ILRA v2.0 Final Report — {name}")}</title>
<style>
body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif; margin: 0; background: #f5f7fa; color: #1f2937; line-height: 1.5; }}
header.ilra-banner {{ background: #1c3d5a; color: #ffffff; padding: 18px 32px; }}
header.ilra-banner h1 {{ margin: 0; font-size: 22px; }}
div.body {{ max-width: 1240px; margin: 20px auto; background: #ffffff; padding: 24px 32px; border-radius: 6px; box-shadow: 0 1px 4px rgba(0,0,0,0.08); }}
nav.ilra-toc {{ background: #f8fafc; border: 1px solid #e2e8f0; border-radius: 4px; padding: 12px 18px; margin-bottom: 18px; }}
nav.ilra-toc ul {{ margin: 6px 0 0; padding-left: 20px; }}
table.docutils {{ border-collapse: collapse; width: 100%; margin: 12px 0; font-size: 13px; }}
table.docutils caption {{ text-align: left; font-weight: 600; margin-bottom: 6px; color: #1e3a5f; }}
table.docutils th, table.docutils td {{ border: 1px solid #cbd5e1; padding: 6px 10px; text-align: left; }}
table.docutils th {{ background: #eef2f7; font-weight: 600; }}
table.docutils tr:nth-child(even) td {{ background: #f9fbfd; }}
section {{ margin-top: 24px; border-top: 1px solid #e5e7eb; padding-top: 12px; }}
h2 {{ font-size: 18px; color: #1c3d5a; margin: 6px 0 8px; }}
{css_text}
</style>
</head>
<body>
<header class="ilra-banner"><h1>{esc(f"ILRA v2.0 Final Report — {name}")}</h1></header>
<div class="body">
<nav class="ilra-toc"><strong>Report Sections</strong><ul>{nav_items}</ul></nav>
{"".join(sec_blocks)}
</div>
<script>
{js_text}
</script>
</body>
</html>
"""
    with open(html_path, "w", encoding="utf-8") as fh:
        fh.write(doc)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--name", required=True)
    ap.add_argument("--rst-out", required=True)
    ap.add_argument("--fallback-html", default="")
    ap.add_argument("--css-file", required=True)
    ap.add_argument("--js-file", required=True)
    args = ap.parse_args()

    sections = build_sections(args.outdir, args.name)
    write_rst(sections, args.name, args.rst_out)
    if args.fallback_html:
        css_txt = open(args.css_file, "r", encoding="utf-8").read() if os.path.isfile(args.css_file) else ""
        js_txt = open(args.js_file, "r", encoding="utf-8").read() if os.path.isfile(args.js_file) else ""
        write_standalone_html(sections, args.name, args.fallback_html, css_txt, js_txt)


if __name__ == "__main__":
    main()
