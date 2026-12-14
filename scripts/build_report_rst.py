#!/usr/bin/env python3
"""Generate Sphinx index.rst (and standalone HTML fallback) for ILRA v2.0 final_report.html.

Features of ILRA v2.0 Sphinx reporting:
  - Native Sphinx :download:, .. literalinclude::, and .. index:: entries (enabling search.html & genindex.html)
  - Automatic diagnostic admonitions (.. warning:: / .. note::) for unplaced contigs, uncovered contigs,
    contaminant removals, telomere completeness, and BUSCO changes
  - Nested default-closed drawers (ilra-fold ilra-fold-closed) for long tables, Excluded.contigs.fofn,
    and inline provenance files (run_history.tsv, tool_versions.txt, R_packages.txt, reference_checksums.tsv)
  - Dual TSV + Excel (.xlsx) download links
  - Unified QC summary PDF (+ AI-commented PDF) and IGV genome browser section
"""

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


def count_fasta_records(path):
    if not os.path.isfile(path):
        return 0
    cnt = 0
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if ln.startswith(">"):
                cnt += 1
    return cnt


def rst_list_table(title, headers, rows, indent=""):
    if not headers or not rows:
        return ""
    lines = [f"\n{indent}.. list-table:: {title}", f"{indent}   :header-rows: 1\n"]
    lines.append(f"{indent}   * - " + headers[0])
    for h in headers[1:]:
        lines.append(f"{indent}     - " + h)
    for r in rows:
        padded = list(r) + ["-"] * max(0, len(headers) - len(r))
        lines.append(f"{indent}   * - " + (padded[0] or "-"))
        for cell in padded[1 : len(headers)]:
            lines.append(f"{indent}     - " + (cell or "-"))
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


def fmt_ai_inline(raw_line):
    out = esc(raw_line)
    # Render severity badges :span[text]{.text-red|orange|yellow|green} safely after HTML escaping
    out = re.sub(
        r":(?:span|sample)\[([^\]]+)\]\s*\{\.text-(red|orange|yellow|green)\}",
        r'<span class="ilra-badge-\2">\1</span>',
        out,
    )
    out = re.sub(r"\*\*(.+?)\*\*", r"<strong>\1</strong>", out)
    out = re.sub(r"`(.+?)`", r"<code>\1</code>", out)
    return out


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
    stamp = fmt_ai_inline(lines[0])
    parts = []
    in_ul = False
    for ln in lines[1:]:
        if ln.startswith("- ") or ln.startswith("* "):
            if not in_ul:
                parts.append('<ul style="margin:6px 0 6px 18px;padding:0;">')
                in_ul = True
            parts.append(f'<li style="margin:3px 0;">{fmt_ai_inline(ln[2:].strip())}</li>')
        else:
            if in_ul:
                parts.append("</ul>")
                in_ul = False
            parts.append(f'<p class="ilra-ai-p">{fmt_ai_inline(ln)}</p>')
    if in_ul:
        parts.append("</ul>")
    return f'<div class="ilra-ai-box"><div class="ilra-ai-stamp">&#x1F916; {stamp}</div>{"".join(parts)}</div>'


def discover_links(outdir, name):
    items = []

    def check_add(category, label, rel_path):
        full = os.path.join(outdir, rel_path)
        if os.path.isfile(full):
            items.append((category, label, rel_path))

    check_add("Executive", f"Improved Assembly FASTA ({name}.ILRA.fasta)", f"{name}.ILRA.fasta")
    check_add("Executive", "Excluded Contigs Audit (Excluded.contigs.fofn)", "Excluded.contigs.fofn")
    check_add("Executive", "Unified QC Summary PDF (with AI Commentary Slides)", f"QC_and_others/{name}_ILRA_QC_commented.pdf")
    check_add("Executive", "Unified Multi-Page QC Summary PDF", f"QC_and_others/{name}_ILRA_QC_summary.pdf")
    check_add("MultiQC", "MultiQC Interactive Summary Report", "QC_and_others/multiqc/multiqc_report.html")
    check_add("Reads_QC", "fastp Illumina Read-QC Report (HTML)", "0.Read_QC/fastp_illumina_qc.html")
    check_add("Reads_QC", "Long-Read Length Distribution Plot (PDF)", "QC_and_others/plots/long_reads_qc_distributions.pdf")
    for fq_html in sorted(glob.glob(os.path.join(outdir, "0.Read_QC", "*_fastqc.html"))) or sorted(glob.glob(os.path.join(outdir, "7.Stats", "*_fastqc.html"))):
        rel = os.path.relpath(fq_html, outdir).replace(os.sep, "/")
        check_add("Reads_QC", f"FastQC Report ({os.path.basename(fq_html)})", rel)
    check_add("Step1", "Step 1 Contig Length Distribution Plot (PDF)", "1.Filtering/Contig_length_distribution.pdf")
    check_add("Step1", "Step 1 Post-Filter Length Distribution Plot (PDF)", "1.Filtering/Contig_length_distribution_after_filtering.pdf")
    check_add("Step3", f"Self-Contained ACT Synteny & Tiling Viewer ({name}_ACT_viewer.html)", f"QC_and_others/{name}_ACT_viewer.html")
    check_add("Step3", "Sanger ACT CLI Launcher (3.ABACAS2/launch_ACT.sh)", "3.ABACAS2/launch_ACT.sh")
    check_add("Step3", "Unplaced ABACAS2 Contigs (unplaced_abacasBin.fna)", "3.ABACAS2/unplaced_abacasBin.fna")
    check_add("Step5", "Step 5 Direct Circularization & Origin Rotation Audit (TSV)", "5.Circlator/direct_circularization_audit.tsv")
    check_add("Step6", "Step 6 Kraken2 Nuclear Evidence Guard Audit (TSV)", "6.Decontamination/kraken2_evidence_guard.tsv")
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
    check_add("IGV", f"Self-Contained Offline IGV Genome Browser ({name}_IGV_viewer.html)", f"QC_and_others/{name}_IGV_viewer.html")
    check_add("IGV", f"Self-Contained Offline ACT Synteny & Tiling Viewer ({name}_ACT_viewer.html)", f"QC_and_others/{name}_ACT_viewer.html")
    check_add("IGV", f"Pre-Configured IGV Desktop Session ({name}_igv_session.xml)", f"QC_and_others/{name}_igv_session.xml")
    check_add("IGV", "Pre-Configured R/Shiny IGV App (igvShinyApp.R)", "QC_and_others/igvShinyApp.R")
    check_add("IGV", "Sanger ACT Desktop CLI Launcher (3.ABACAS2/launch_ACT.sh)", "3.ABACAS2/launch_ACT.sh")
    check_add("Timing", "Pipeline Execution Gantt Chart (PDF)", "QC_and_others/plots/pipeline_gantt_chart.pdf")
    check_add("Provenance", "Effective Run Parameters YAML (Redacted)", "provenance/run_parameters_latest.yaml")
    check_add("Provenance", "Python Package Environment Freeze", "provenance/python_packages.txt")
    return items


def compute_admonitions(outdir):
    """Inspect pipeline outputs and return per-section diagnostic ('warning'|'note', message) alerts."""
    alerts = {k: [] for k in ("exec", "overlaps", "decontam", "final_qc")}
    tables_dir = os.path.join(outdir, "QC_and_others", "tables")

    # 1. ABACAS2 unplaced contigs
    unplaced_n = count_fasta_records(os.path.join(outdir, "3.ABACAS2", "unplaced_abacasBin.fna"))
    if unplaced_n > 0:
        alerts["overlaps"].append(
            ("warning", f"ABACAS2 left {unplaced_n} contig(s) unplaced against the reference genome. They were excluded from downstream pseudochromosomes and preserved in 3.ABACAS2/unplaced_abacasBin.fna.")
        )

    # 2. Uncovered contigs in Step 2b
    notcov_n = count_fasta_records(os.path.join(outdir, "2.MegaBLAST", "notcovered_OUT.fasta"))
    if notcov_n > 0:
        alerts["overlaps"].append(
            ("note", f"Step 2b flagged {notcov_n} contig(s) with insufficient Illumina short-read coverage (saved in 2.MegaBLAST/notcovered_OUT.fasta).")
        )

    # 3. Decontamination alerts
    _, r_dec = read_tsv_rows(os.path.join(tables_dir, "07_exclusion_and_decontamination.tsv"))
    for row in r_dec:
        if len(row) >= 2 and "Kraken2" in row[0]:
            try:
                k_ex = int(float(row[1]))
                if k_ex > 0:
                    alerts["decontam"].append(("warning", f"Kraken2 taxonomic decontamination excluded {k_ex} non-target/contaminant contig(s). Inspect Excluded.contigs.fofn and Recentrifuge chart for taxonomic breakdown."))
            except ValueError:
                pass
    for fcs_name in ("contam_in_euks_genbank.out", "contam_in_proks_genbank.out", "vecscreen_in_euks_genbank.out", "vecscreen_in_proks_genbank.out"):
        fp = os.path.join(outdir, "6.Decontamination", "blast_filtering_for_Genbank_upload", fcs_name)
        if os.path.isfile(fp) and os.path.getsize(fp) > 0:
            alerts["decontam"].append(("warning", f"NCBI Foreign Contamination / VecScreen detected hits in {fcs_name} (regions masked in final assembly)."))

    # 4. Telomeres, residual self-overlaps, read concordance warnings & BUSCO progression
    h_tel, r_tel = read_tsv_rows(os.path.join(tables_dir, "06_telomeres_and_organelles.tsv"))
    if h_tel and r_tel:
        t2t_idx = h_tel.index("Both_Ends_T2T") if "Both_Ends_T2T" in h_tel else -1
        t2t = sum(
            1
            for r in r_tel
            if (t2t_idx >= 0 and t2t_idx < len(r) and r[t2t_idx].strip().lower() == "yes")
        )
        if t2t > 0:
            alerts["final_qc"].append(("note", f"Telomere scan identified {t2t} telomere-to-telomere (both-end) chromosome scaffold(s) in the finished assembly."))
        if "Terminal_Self_Overlap_bp" in h_tel:
            ovl_idx = h_tel.index("Terminal_Self_Overlap_bp")
            ovl_cnt = sum(1 for r in r_tel if ovl_idx < len(r) and (r[ovl_idx].strip().isdigit() and int(r[ovl_idx].strip()) > 0))
            if ovl_cnt > 0:
                alerts["final_qc"].append(
                    ("warning", f"Detected {ovl_cnt} contig(s) in the final assembly with untrimmed terminal self-overlaps (>500 bp). Rerun with '-S5t all' (step5_trim_overlaps: 'all') to circularize/trim all replicons.")
                )

    k2_guard_p = os.path.join(outdir, "6.Decontamination", "kraken2_evidence_guard.tsv")
    h_kg, r_kg = read_tsv_rows(k2_guard_p)
    if h_kg and r_kg:
        act_idx = h_kg.index("Action") if "Action" in h_kg else -1
        n_warn = sum(1 for r in r_kg if act_idx >= 0 and act_idx < len(r) and r[act_idx] == "excluded_warning")
        n_resc = sum(1 for r in r_kg if act_idx >= 0 and act_idx < len(r) and r[act_idx] == "rescued")
        if n_warn > 0:
            alerts["decontam"].append(
                ("warning", f"{n_warn} Kraken2-excluded contig(s) carried terminal telomeres or >=2 kb reference synteny (possible TE/repeat k-mer misclassification; pass '-Kpr yes' to rescue automatically).")
            )
        if n_resc > 0:
            alerts["decontam"].append(
                ("note", f"Step 6 nuclear evidence guard (-Kpr yes) rescued {n_resc} contig(s) carrying telomeres or reference synteny from Kraken2 exclusion.")
            )

    h_rc, r_rc = read_tsv_rows(os.path.join(tables_dir, "10_read_concordance_and_kmer_qc.tsv"))
    if h_rc and r_rc and "Status" in h_rc:
        st_idx = h_rc.index("Status")
        for r in r_rc:
            if st_idx < len(r) and r[st_idx].strip().upper() == "WARNING":
                alerts["final_qc"].append(("warning", f"Read concordance / divergence alert — {r[0]}: {r[1]} ({r[3] if len(r) > 3 else ''})"))

    h_bus, r_bus = read_tsv_rows(os.path.join(tables_dir, "09_busco_comparison.tsv"))
    if h_bus and len(r_bus) >= 2:
        try:
            comp_idx = next((i for i, c in enumerate(h_bus) if "Complete" in c), -1)
            if comp_idx >= 0:
                vals = []
                for r in r_bus:
                    m = re.search(r"([0-9]+(?:\.[0-9]+)?)", r[comp_idx])
                    if m:
                        vals.append((r[0], float(m.group(1))))
                if len(vals) >= 2:
                    pre_v = next((v for lbl, v in vals if "pre" in lbl.lower()), vals[0][1])
                    post_v = next((v for lbl, v in vals if "pre" not in lbl.lower()), vals[-1][1])
                    diff_v = post_v - pre_v
                    if diff_v < -0.5:
                        alerts["final_qc"].append(("warning", f"Complete BUSCO score decreased from {pre_v:.1f}% (pre-ILRA) to {post_v:.1f}% (post-ILRA). Check unplaced ABACAS2 contigs or taxonomic filtering."))
                    elif diff_v > 0:
                        alerts["exec"].append(("note", f"Complete BUSCO completeness improved by +{diff_v:.1f} percentage points ({pre_v:.1f}% -> {post_v:.1f}%)."))
        except Exception:
            pass

    return alerts


def build_sections(outdir, name):
    tables_dir = os.path.join(outdir, "QC_and_others", "tables")
    ai_dir = os.path.join(outdir, "QC_and_others", "ai_insights")
    links = discover_links(outdir, name)
    alerts = compute_admonitions(outdir)

    def links_by_cat(cats):
        return [(lbl, href) for (c, lbl, href) in links if c in cats]

    def table_entry(title, tsv_fname, preview_limit=0):
        tsv_rel = f"QC_and_others/tables/{tsv_fname}"
        xlsx_rel = f"QC_and_others/tables/{os.path.splitext(tsv_fname)[0]}.xlsx"
        has_xlsx = os.path.isfile(os.path.join(outdir, xlsx_rel))
        hdr, rws = read_tsv_rows(os.path.join(outdir, tsv_rel))
        return {
            "title": title,
            "headers": hdr,
            "rows": rws,
            "preview_limit": preview_limit,
            "tsv_rel": tsv_rel,
            "xlsx_rel": xlsx_rel if has_xlsx else "",
        }

    sections = []

    # 1. Executive Summary
    exec_ai = (
        render_ai_box_html(os.path.join(ai_dir, "diagnostics.ai_insight.md"))
        + render_ai_box_html(os.path.join(ai_dir, "final_qc.ai_insight.md"))
    )
    sections.append({
        "id": "assembly-progression",
        "index_term": "Assembly progression; Diagnostic audit",
        "title": f"1. Executive Summary & Step-by-Step Assembly Progression ({name})",
        "intro": "Contig count, total base pairs, N50, L50, GC%, and gap tracts tracked across every active ILRA stage.",
        "alerts": alerts["exec"],
        "tables": [table_entry("Step-by-step assembly metrics", "03_assembly_step_progression.tsv")],
        "drawers": [],
        "links": links_by_cat({"Executive", "MultiQC"}),
        "images": [],
        "ai_html": exec_ai,
    })

    # 2. Input Read QC
    lr_png = "QC_and_others/plots/long_reads_qc_distributions.png"
    sections.append({
        "id": "input-read-qc",
        "index_term": "Read QC; Host depletion",
        "title": "2. Input Sequencing Read QC & Host Depletion (Step 0)",
        "intro": "Standalone read-level quality and coverage depth diagnostics, plus optional pre-polishing host-read removal (-Hr).",
        "alerts": [],
        "tables": [
            table_entry("Paired-end Illumina short reads", "01_illumina_reads_qc.tsv"),
            table_entry("Long reads (corrected / raw)", "02_long_reads_qc.tsv"),
            table_entry("Host-read depletion summary", "02b_host_depletion.tsv"),
        ],
        "drawers": [],
        "links": links_by_cat({"Reads_QC"}),
        "images": [lr_png] if os.path.isfile(os.path.join(outdir, lr_png)) else [],
        "ai_html": render_ai_box_html(os.path.join(ai_dir, "reads_qc.ai_insight.md")),
    })

    # 3. Overlaps & ABACAS2
    sections.append({
        "id": "overlaps-and-ordering",
        "index_term": "Overlap merging; ABACAS2",
        "title": "3. Size Filtering, Overlap Merging & Reference Ordering (Steps 1–3)",
        "intro": "BLAST+ megablast containment filtering, bwa-mem3 short-read depth-validated overlap merging, and ABACAS2 ordering.",
        "alerts": alerts["overlaps"],
        "tables": [
            table_entry("Step 2b overlap merging audit", "04_overlap_merging_audit.tsv"),
            table_entry("Merged contig pairs", "04b_overlap_merged_pairs.tsv", preview_limit=20),
        ],
        "drawers": [],
        "links": links_by_cat({"Step1", "Step3"}),
        "images": [],
        "ai_html": render_ai_box_html(os.path.join(ai_dir, "overlaps.ai_insight.md")),
    })

    # 4. Polishing & Circularization
    sections.append({
        "id": "polishing-and-circularization",
        "index_term": "Polishing; iCORN2; Pilon; Circlator",
        "title": "4. Iterative Short-Read Polishing & Circularization (Steps 4–5)",
        "intro": "Per-iteration SNPs, insertions, and deletions corrected by iCORN2, Pilon, or Polypolish, pre-polishing divergence guard, and circularization / origin rotation.",
        "alerts": [],
        "tables": [
            table_entry("Iterative polishing corrections", "05_polishing_iterations.tsv"),
            table_entry("Pre-polishing read-vs-assembly divergence guard", "05b_polishing_guard.tsv"),
        ],
        "drawers": [],
        "links": links_by_cat({"Step5"}),
        "images": [],
        "ai_html": render_ai_box_html(os.path.join(ai_dir, "polishing.ai_insight.md")),
    })

    # 5. Exclusions & Decontamination
    excl_drawers = []
    if os.path.isfile(os.path.join(outdir, "Excluded.contigs.fofn")):
        excl_drawers.append(("Click to inspect Excluded.contigs.fofn audit log", "Excluded.contigs.fofn"))
    sections.append({
        "id": "decontamination",
        "index_term": "Decontamination; Kraken2; Excluded contigs",
        "title": "5. Contig Exclusions & Contamination Screening (Step 6)",
        "intro": "Summary of excluded contigs across pipeline steps and Kraken2 (k2 daemon) / GenBank FCS contamination screening.",
        "alerts": alerts["decontam"],
        "tables": [table_entry("Exclusion & decontamination summary", "07_exclusion_and_decontamination.tsv")],
        "drawers": excl_drawers,
        "links": links_by_cat({"Step6"}),
        "images": [],
        "ai_html": render_ai_box_html(os.path.join(ai_dir, "decontamination.ai_insight.md")),
    })

    # 6. BUSCO, QUAST, Read Concordance, k-mer QV, ORF Integrity, Telomeres & Synteny
    sections.append({
        "id": "final-qc-and-synteny",
        "index_term": "BUSCO; QUAST; Merqury QV; Read concordance; Telomeres; Synteny",
        "title": "6. Assembly Completeness (BUSCO, QUAST), Read Concordance, k-mer QV & Telomeres (Step 7)",
        "intro": "Pre- vs. post-ILRA QUAST, BUSCO, and reference-proteome/Prodigal ORF evaluations, reference-free meryl k=21 Merqury consensus QV and genome-size estimation, short/long-read structural concordance, and per-sequence stoichiometry/telomere audit.",
        "alerts": alerts["final_qc"],
        "tables": [
            table_entry("Read concordance, clonality & meryl k=21 Merqury QV", "10_read_concordance_and_kmer_qc.tsv"),
            table_entry("Proteome / ORF & frameshift integrity (pre- vs. post-ILRA)", "11_proteome_orf_integrity.tsv"),
            table_entry("BUSCO completeness comparison (pre- vs. post-ILRA)", "09_busco_comparison.tsv"),
            table_entry("QUAST assembly evaluation (pre- vs. Post-ILRA)", "08_quast_comparison.tsv"),
            table_entry("Per-sequence telomere, stoichiometry, self-overlap & circularization audit", "06_telomeres_and_organelles.tsv", preview_limit=25),
            table_entry("Disputed consensus, mixed-clonality & clip-hotspot loci", "10b_disputed_loci.tsv", preview_limit=20),
        ],
        "drawers": [],
        "links": links_by_cat({"QUAST", "BUSCO", "Synteny", "Tapestry"}),
        "images": [],
        "ai_html": "",
    })

    # 7. Interactive Genome & Synteny Browsers (IGV & ACT)
    igv_links = links_by_cat({"IGV"}) + [
        ("Open IGV Web App (igv.org/app)", "https://igv.org/app/"),
        ("Download IGV Desktop (igv.org/doc/desktop)", "https://igv.org/doc/desktop/"),
    ]
    sections.append({
        "id": "igv-browser",
        "index_term": "IGV; ACT; Artemis Comparison Tool; Genome browser",
        "title": "7. Interactive Genome & Synteny Browsers (Self-Contained IGV & ACT)",
        "intro": "Inspect sequence-level audit loci, placed contigs, N-gaps, and polished variants directly offline in the self-contained IGV HTML viewer, or inspect reference-vs-assembly BLAST+ synteny ribbons and scaffold tiling in the self-contained ACT HTML viewer (plus Desktop IGV XML, igvShinyApp.R, and Sanger ACT launcher).",
        "alerts": [],
        "tables": [],
        "drawers": [],
        "links": igv_links,
        "images": [],
        "ai_html": "",
    })

    # 8. Pipeline Timing & Provenance
    ht, rt = read_tsv_rows(os.path.join(outdir, "provenance", "step_times.tsv"))
    gantt_png = "QC_and_others/plots/pipeline_gantt_chart.png"
    prov_drawers = []
    for lbl, rel in [
        ("Invocations & resume history (provenance/run_history.tsv)", "provenance/run_history.tsv"),
        ("Pipeline & tool versions (provenance/tool_versions.txt)", "provenance/tool_versions.txt"),
        ("R environment & package versions (provenance/R_packages.txt)", "provenance/R_packages.txt"),
        ("Input & reference MD5 checksums (provenance/reference_checksums.tsv)", "provenance/reference_checksums.tsv"),
    ]:
        if os.path.isfile(os.path.join(outdir, rel)):
            prov_drawers.append((lbl, rel))

    sections.append({
        "id": "timing-and-provenance",
        "index_term": "Timing; Provenance; Reproducibility",
        "title": "8. Pipeline Timing & Reproducibility Provenance",
        "intro": "Wall-clock execution time per step, redacted YAML rerun configuration (passable directly to -options), tool versions, and reference MD5 checksums.",
        "alerts": [],
        "tables": [
            {
                "title": "Pipeline step timing",
                "headers": ht,
                "rows": rt,
                "preview_limit": 0,
                "tsv_rel": "provenance/step_times.tsv",
                "xlsx_rel": "",
            }
        ],
        "drawers": prov_drawers,
        "links": links_by_cat({"Timing", "Provenance"}),
        "images": [gantt_png] if os.path.isfile(os.path.join(outdir, gantt_png)) else [],
        "ai_html": "",
    })
    return sections


def write_rst(sections, outdir, name, rst_path):
    title = f"ILRA v2.1 Final Report — {name}"
    bar = "=" * len(title)
    out = [title, bar, "", ".. contents:: Report Sections", "   :depth: 2", "   :local:", ""]
    for sec in sections:
        out.append(sec["title"])
        out.append("-" * len(sec["title"]))
        out.append("")
        out.append(sec["intro"])
        out.append("")
        for kind, msg in sec["alerts"]:
            out.append(f".. {kind}::\n\n   {msg}\n")
        if sec["ai_html"]:
            out.append(".. raw:: html\n")
            out.append(f"   {sec['ai_html']}\n")
        for tbl in sec["tables"]:
            hdr, rows = tbl["headers"], tbl["rows"]
            if not hdr or not rows:
                continue
            lim = tbl["preview_limit"]
            shown = rows[:lim] if (lim and len(rows) > lim) else rows
            out.append(rst_list_table(tbl["title"], hdr, shown))
            dl_parts = [f":download:`{os.path.basename(tbl['tsv_rel'])} <../{tbl['tsv_rel']}>`"]
            if tbl["xlsx_rel"]:
                dl_parts.append(f"(:download:`xlsx version <../{tbl['xlsx_rel']}>`)")
            out.append("Download table: " + " ".join(dl_parts) + "\n")
            if lim and len(rows) > lim:
                out.append(".. container:: ilra-fold ilra-fold-closed\n")
                out.append(f"   **Show all {len(rows)} rows of {tbl['title']}**\n")
                out.append(rst_list_table("", hdr, rows, indent="   "))
        for d_lbl, d_rel in sec["drawers"]:
            out.append(".. container:: ilra-fold ilra-fold-closed\n")
            out.append(f"   **{d_lbl}**\n")
            out.append(f"   .. literalinclude:: ../{d_rel}")
            out.append("      :language: text\n")
        for img_rel in sec["images"]:
            out.append(".. raw:: html\n")
            out.append(f'   <div class="ilra-plot"><img src="{esc(img_rel)}" alt="{esc(os.path.basename(img_rel))}"/></div>\n')
        if sec["links"]:
            out.append(".. raw:: html\n")
            out.append('   <ul class="ilra-links">')
            for lbl, href in sec["links"]:
                out.append(f'   <li><a href="{esc(href)}" target="_blank" rel="noopener noreferrer">{esc(lbl)}</a></li>')
            out.append("   </ul>\n")
        for idx_term in [t.strip() for t in sec.get("index_term", "").split(";") if t.strip()]:
            out.append(f".. index:: {idx_term}")
        out.append("")
    with open(rst_path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(out))


def write_standalone_html(sections, outdir, name, html_path, css_text, js_text):
    # TODO(security): final_report.html is a static local report opened via file:// or static HTTP; inline CSS/JS use zero external CDNs and Content-Security-Policy blocks object-src and base-uri.
    nav_items = "".join(f'<li><a href="#{esc(s["id"])}">{esc(s["title"])}</a></li>' for s in sections)
    sec_blocks = []
    for sec in sections:
        parts = [f'<section id="{esc(sec["id"])}">', f'<h2>{esc(sec["title"])}</h2>', f'<p>{esc(sec["intro"])}</p>']
        for kind, msg in sec["alerts"]:
            parts.append(f'<div class="admonition {esc(kind)}"><p class="admonition-title">{esc(kind.capitalize())}</p><p>{esc(msg)}</p></div>')
        if sec["ai_html"]:
            parts.append(sec["ai_html"])
        for tbl in sec["tables"]:
            hdr, rows = tbl["headers"], tbl["rows"]
            if not hdr or not rows:
                continue
            lim = tbl["preview_limit"]
            shown = rows[:lim] if (lim and len(rows) > lim) else rows
            parts.append(html_table(tbl["title"], hdr, shown))
            xlsx_html = f' (<a class="ilra-dl" href="{esc(tbl["xlsx_rel"])}" download="{esc(os.path.basename(tbl["xlsx_rel"]))}">xlsx version</a>)' if tbl["xlsx_rel"] else ""
            parts.append(
                f'<p><a class="ilra-dl" href="{esc(tbl["tsv_rel"])}" download="{esc(os.path.basename(tbl["tsv_rel"]))}">Download {esc(os.path.basename(tbl["tsv_rel"]))}</a>{xlsx_html}</p>'
            )
            if lim and len(rows) > lim:
                parts.append(f'<div class="ilra-fold ilra-fold-closed"><p><strong>Show all {len(rows)} rows of {esc(tbl["title"])}</strong></p>{html_table("", hdr, rows)}</div>')
        for d_lbl, d_rel in sec["drawers"]:
            full_p = os.path.join(outdir, d_rel)
            if os.path.isfile(full_p):
                txt = open(full_p, "r", encoding="utf-8", errors="replace").read(200000)
                parts.append(f'<div class="ilra-fold ilra-fold-closed"><p><strong>{esc(d_lbl)}</strong></p><pre>{esc(txt)}</pre></div>')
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
<title>{esc(f"ILRA v2.1 Final Report — {name}")}</title>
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
pre {{ background: #f8fafc; border: 1px solid #e2e8f0; padding: 10px; overflow-x: auto; font-size: 12px; border-radius: 4px; }}
section {{ margin-top: 24px; border-top: 1px solid #e5e7eb; padding-top: 12px; }}
h2 {{ font-size: 18px; color: #1c3d5a; margin: 6px 0 8px; }}
{css_text}
</style>
</head>
<body>
<header class="ilra-banner"><h1>{esc(f"ILRA v2.1 Final Report — {name}")}</h1></header>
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
    write_rst(sections, args.outdir, args.name, args.rst_out)
    if args.fallback_html:
        css_txt = open(args.css_file, "r", encoding="utf-8").read() if os.path.isfile(args.css_file) else ""
        js_txt = open(args.js_file, "r", encoding="utf-8").read() if os.path.isfile(args.js_file) else ""
        write_standalone_html(sections, args.outdir, args.name, args.fallback_html, css_txt, js_txt)


if __name__ == "__main__":
    main()
