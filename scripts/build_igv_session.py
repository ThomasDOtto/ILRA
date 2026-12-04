#!/usr/bin/env python3
"""
Generate ILRA v2.0 Genome Browser (IGV) deliverables:
  1. QC_and_others/<name>_IGV_viewer.html — 100% offline self-contained igv.js HTML (via igv-reports create_report, with pure-Python offline fallback)
  2. QC_and_others/<name>_igv_session.xml — pre-configured Desktop IGV XML session
  3. QC_and_others/igvShinyApp.R          — pre-filled R igvShiny whole-genome browser app (matching reanalyzerGSE)
"""

import argparse
import glob
import gzip
import json
import os
import re
import shutil
import subprocess
from xml.sax.saxutils import quoteattr


def open_text(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "r", encoding="utf-8", errors="replace")


def read_fasta(path):
    seqs = {}
    cur = None
    buf = []
    with open_text(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur is not None:
                    seqs[cur] = "".join(buf)
                cur = line[1:].split()[0]
                buf = []
            else:
                buf.append(line)
    if cur is not None:
        seqs[cur] = "".join(buf)
    return seqs


def map_base_to_final_id(final_ids, project_name):
    """Map pre-Step6 contig/chromosome ID (e.g. Pf3D7_01_v3) -> final <name>.ILRA.fasta ID."""
    mapping = {}
    prefixes = [f"{project_name}_with_ref_", f"{project_name}_"]
    for fid in final_ids:
        mapping[fid] = fid
        core = re.sub(r"_\d+$", "", fid)
        mapping[core] = fid
        for pref in prefixes:
            if core.startswith(pref):
                base = core[len(pref):]
                mapping[base] = fid
                mapping[base.replace("|", "_").replace(".", "_")] = fid
    return mapping


def build_tracks_and_sites(outdir, qc_dir, name, seqs):
    id_map = map_base_to_final_id(list(seqs.keys()), name)
    tiling_bed = os.path.join(qc_dir, f"{name}_contig_tiling.bed")
    variants_bed = os.path.join(qc_dir, f"{name}_polished_variants.bed")
    sites_tsv = os.path.join(qc_dir, f"{name}_igv_audit_sites.tsv")

    tiling_rows = []
    sites = []

    # 1. ABACAS2 contig placement & N-gaps mapped to final chromosome IDs
    gff_cands = sorted(
        glob.glob(os.path.join(outdir, "3.ABACAS2", "act_tiling", "Res.*.contigs.gff"))
        or glob.glob(os.path.join(outdir, "3.ABACAS2", "Res.*.contigs.gff"))
    )
    for gp in gff_cands:
        m = re.match(r"^Res\.(.+)\.contigs\.gff$", os.path.basename(gp))
        if not m:
            continue
        fid = id_map.get(m.group(1))
        if not fid:
            continue
        with open_text(gp) as fh:
            for line in fh:
                if not line or line.startswith("#"):
                    continue
                p = line.rstrip("\n").split("\t")
                if len(p) < 9:
                    continue
                try:
                    s1 = max(1, int(float(p[3])))
                    e1 = max(s1, int(float(p[4])))
                except ValueError:
                    continue
                strand = p[6] if p[6] in ("+", "-") else "+"
                lbl = re.sub(r'[\s";]+', "_", p[8]).strip("_")[:60] or p[2]
                is_gap = "gap" in p[2].lower() or "gap" in p[8].lower()
                rgb = "245,158,11" if is_gap else "13,148,136"
                tiling_rows.append((fid, s1 - 1, e1, lbl, 1000, strand, s1 - 1, e1, rgb))
                if is_gap:
                    sites.append((fid, s1, e1, "Scaffold_Gap", "ABACAS2_N_Gap", f"{e1 - s1 + 1}bp_gap"))

    # Also detect any N-runs directly in final FASTA if no gap rows existed
    if not any(s[3] == "Scaffold_Gap" for s in sites):
        for fid, seq in seqs.items():
            for m in re.finditer(r"[Nn]{10,}", seq):
                s1, e1 = m.start() + 1, m.end()
                tiling_rows.append((fid, s1 - 1, e1, f"N_gap_{e1-s1+1}bp", 1000, "+", s1 - 1, e1, "245,158,11"))
                sites.append((fid, s1, e1, "Scaffold_Gap", "Assembly_N_Gap", f"{e1 - s1 + 1}bp_Ns"))

    # 2. Polished SNPs / indels from iCORN2 VCFs or Pilon .changes
    var_rows = []
    for vcf in sorted(
        glob.glob(os.path.join(outdir, "4.iCORN2", "ICORN2_*", "*.out", "gatk_variants.variants.*.vcf*"))
        + glob.glob(os.path.join(outdir, "4.pilon", "iter_*", "*.vcf*"))
    ):
        if vcf.endswith((".idx", ".tbi", ".csi")):
            continue
        iter_m = re.search(r"(?:ICORN2_|iter_)(\d+)", vcf)
        iter_lbl = f"iter{iter_m.group(1)}" if iter_m else "polish"
        try:
            with open_text(vcf) as fh:
                for line in fh:
                    if not line or line.startswith("#"):
                        continue
                    p = line.rstrip("\n").split("\t")
                    if len(p) < 6:
                        continue
                    fid = id_map.get(p[0])
                    if not fid:
                        continue
                    pos = int(p[1])
                    ref_a, alt_a = p[3], p[4]
                    try:
                        qual = float(p[5])
                    except ValueError:
                        qual = 99.0
                    if qual < 60:
                        continue
                    if 1 <= pos <= len(seqs[fid]):
                        vtype = "SNP" if len(ref_a) == len(alt_a) == 1 else "INDEL"
                        lbl = f"{iter_lbl}_{vtype}_{ref_a}>{alt_a}"[:60]
                        var_rows.append((fid, pos - 1, min(len(seqs[fid]), pos + len(ref_a) - 1), lbl))
                        if len([x for x in sites if x[3] == "Polished_Variant"]) < 35:
                            sites.append((fid, max(1, pos - 25), min(len(seqs[fid]), pos + 25), "Polished_Variant", f"{iter_lbl}_{vtype}", f"{ref_a}>{alt_a}_Q{int(qual)}"))
        except Exception:
            continue

    for chg in sorted(glob.glob(os.path.join(outdir, "4.pilon", "iter_*", "*.changes*"))):
        try:
            with open_text(chg) as fh:
                for line in fh:
                    p = line.strip().split()
                    if len(p) < 4 or ":" not in p[1]:
                        continue
                    ctg_part, coord_part = p[1].rsplit(":", 1)
                    fid = id_map.get(ctg_part)
                    if not fid:
                        continue
                    pos = int(coord_part.split("-")[0])
                    if 1 <= pos <= len(seqs[fid]):
                        lbl = f"Pilon_{p[2]}>{p[3]}"[:60]
                        var_rows.append((fid, pos - 1, pos, lbl))
                        if len([x for x in sites if x[3] == "Polished_Variant"]) < 35:
                            sites.append((fid, max(1, pos - 25), min(len(seqs[fid]), pos + 25), "Polished_Variant", "Pilon_Edit", f"{p[2]}>{p[3]}"))
        except Exception:
            continue

    # 3. Telomere ends & circularized organelles
    tel_file = os.path.join(outdir, "7.Stats", "07.TelomeresContigs.txt")
    tel_ctgs = set()
    if os.path.isfile(tel_file):
        with open_text(tel_file) as fh:
            for line in fh:
                parts = line.strip().split()
                if parts and parts[0] in seqs:
                    tel_ctgs.add(parts[0])

    for fid, seq in seqs.items():
        slen = len(seq)
        if fid in tel_ctgs or len(sites) < 6:
            sites.append((fid, 1, min(slen, 1000), "Chromosome_End", "5prime_Terminal", f"len={slen:,}bp"))
            if slen > 2000:
                sites.append((fid, max(1, slen - 999), slen, "Chromosome_End", "3prime_Terminal", f"len={slen:,}bp"))
        if re.search(r"(?:MT|M76611|API)", fid, re.IGNORECASE):
            sites.append((fid, 1, min(slen, 1500), "Organelle", "Circularized_Origin", f"len={slen:,}bp"))

    written_tracks = []
    if tiling_rows:
        tiling_rows.sort(key=lambda r: (r[0], r[1], r[2]))
        with open(tiling_bed, "w", encoding="utf-8") as fh:
            for r in tiling_rows:
                fh.write("\t".join(str(x) for x in r) + "\n")
        written_tracks.append(("ABACAS2 Contig Placement & N-Gaps", tiling_bed))

    if var_rows:
        var_rows.sort(key=lambda r: (r[0], r[1], r[2]))
        with open(variants_bed, "w", encoding="utf-8") as fh:
            for r in var_rows:
                fh.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\n")
        written_tracks.append(("Polished SNPs & Indels (Step 4)", variants_bed))

    # Deduplicate & cap audit sites to keep standalone HTML nimble (~1.5–4 MB)
    dedup = []
    seen_keys = set()
    for s in sites:
        k = (s[0], s[1] // 100, s[3])
        if k not in seen_keys:
            seen_keys.add(k)
            dedup.append(s)
    dedup = dedup[:80]

    with open(sites_tsv, "w", encoding="utf-8") as fh:
        fh.write("chrom\tstart\tend\tcategory\tfeature\tdetails\n")
        for s in dedup:
            fh.write("\t".join(str(x) for x in s) + "\n")

    return sites_tsv, dedup, written_tracks


FALLBACK_IGV_HTML = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>ILRA v2.0 — Offline Audit Locus Inspector</title>
<style>
  body { font-family: system-ui, sans-serif; margin: 0; background: #f8fafc; color: #0f172a; }
  header { background: #0f172a; color: #fff; padding: 14px 22px; }
  header h1 { margin: 0; font-size: 1.15rem; }
  .wrap { max-width: 1400px; margin: 16px auto; padding: 0 18px 32px; display: grid; grid-template-columns: 520px 1fr; gap: 16px; }
  @media (max-width: 1000px) { .wrap { grid-template-columns: 1fr; } }
  .card { background: #fff; border: 1px solid #cbd5e1; border-radius: 8px; padding: 12px 14px; }
  .tbl-wrap { max-height: 540px; overflow: auto; }
  table { width: 100%; border-collapse: collapse; font-size: 0.83rem; }
  th, td { padding: 6px 8px; border-bottom: 1px solid #e2e8f0; text-align: left; }
  th { position: sticky; top: 0; background: #f8fafc; }
  tr:hover { background: #eff6ff; cursor: pointer; }
  pre#seq-box { background: #0f172a; color: #e2e8f0; padding: 12px; border-radius: 6px; overflow-x: auto; font-size: 0.82rem; line-height: 1.45; white-space: pre-wrap; word-break: break-all; }
</style>
</head>
<body>
<header><h1 id="hdr">ILRA v2.0 — Self-Contained Locus &amp; Sequence Inspector</h1></header>
<div class="wrap">
  <div class="card">
    <h3 style="margin-top:0">Audit Loci (Click to inspect sequence slice)</h3>
    <div class="tbl-wrap"><table id="loci-tbl"><thead><tr><th>Sequence</th><th>Region</th><th>Category</th><th>Feature</th></tr></thead><tbody></tbody></table></div>
  </div>
  <div class="card">
    <h3 style="margin-top:0" id="loc-title">Select a locus</h3>
    <div id="loc-meta" style="font-size:0.86rem;color:#475569;margin-bottom:8px"></div>
    <pre id="seq-box"></pre>
  </div>
</div>
<script id="igv-fallback-data" type="application/json">__JSON__</script>
<script>
(function () {
  "use strict";
  var D = JSON.parse(document.getElementById("igv-fallback-data").textContent);
  document.getElementById("hdr").textContent = "ILRA v2.0 — Offline Locus Inspector (" + D.project + ")";
  var tb = document.querySelector("#loci-tbl tbody");
  function show(idx) {
    var it = D.loci[idx];
    if (!it) { return; }
    document.getElementById("loc-title").textContent = it.chrom + ":" + it.slice_start + "-" + it.slice_end + " (" + it.category + " — " + it.feature + ")";
    document.getElementById("loc-meta").textContent = "Target: " + it.start + ".." + it.end + " | Details: " + it.details;
    document.getElementById("seq-box").textContent = it.seq;
  }
  D.loci.forEach(function (it, idx) {
    var tr = document.createElement("tr");
    [it.chrom, it.start + ".." + it.end, it.category, it.feature].forEach(function (v) {
      var td = document.createElement("td");
      td.textContent = String(v);
      tr.appendChild(td);
    });
    tr.addEventListener("click", function () { show(idx); });
    tb.appendChild(tr);
  });
  if (D.loci.length) { show(0); }
})();
</script>
</body>
</html>
"""


def write_igv_shiny_app(qc_dir, name, tracks):
    shiny_path = os.path.join(qc_dir, "igvShinyApp.R")
    bed_Loads = []
    for lbl, tpath in tracks:
        rel = os.path.basename(tpath)
        bed_Loads.append(
            f'    if (file.exists("{rel}")) {{\n'
            f'      tbl <- read.table("{rel}", sep = "\\t", header = FALSE, stringsAsFactors = FALSE)\n'
            f'      df_bed <- data.frame(chr = tbl[,1], start = as.integer(tbl[,2]), end = as.integer(tbl[,3]), name = if (ncol(tbl)>=4) tbl[,4] else ".", stringsAsFactors = FALSE)\n'
            f'      loadBedTrack(session, id = "igvShiny_0", trackName = {json.dumps(lbl)}, tbl = df_bed)\n'
            f'    }}'
        )
    loads_code = "\n".join(bed_Loads)
    r_code = f"""# igvShinyApp.R — Pre-configured local R/Shiny IGV browser for ILRA v2.0 ({name})
# Launch with: Rscript -e 'shiny::runApp("QC_and_others/igvShinyApp.R", launch.browser = TRUE)'

library(shiny)
library(igvShiny)

setwd(dirname(normalizePath(sys.frame(1)$ofile %||% "QC_and_others/igvShinyApp.R", mustWork = FALSE)))
fasta_file <- normalizePath("../{name}.ILRA.fasta", mustWork = TRUE)

ui <- fluidPage(
  titlePanel("ILRA v2.0 — IGV Genome Browser ({name})"),
  igvShinyOutput("igvShiny_0", height = "760px")
)

server <- function(input, output, session) {{
  output$igvShiny_0 <- renderIgvShiny({{
    opts <- parseAndValidateGenomeSpec(genomeName = "{name}", initialLocus = "all", stockGenome = FALSE, dataMode = "localFiles", fasta = fasta_file, fastaIndex = paste0(fasta_file, ".fai"))
    igvShiny(opts)
  }})
  observeEvent(input$igvReady, {{
{loads_code}
  }})
}}

shinyApp(ui, server)
"""
    with open(shiny_path, "w", encoding="utf-8") as fh:
        fh.write(r_code)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--name", required=True)
    ap.add_argument("--reference", default="")
    ap.add_argument("--gff", default="")
    args = ap.parse_args()

    asm_fa = os.path.join(args.outdir, f"{args.name}.ILRA.fasta")
    if not os.path.isfile(asm_fa):
        return

    qc_dir = os.path.join(args.outdir, "QC_and_others")
    os.makedirs(qc_dir, exist_ok=True)

    seqs = read_fasta(asm_fa)
    if not seqs:
        return

    sites_tsv, dedup_sites, tracks = build_tracks_and_sites(args.outdir, qc_dir, args.name, seqs)

    # 1. Desktop IGV Session XML
    xml_path = os.path.join(qc_dir, f"{args.name}_igv_session.xml")
    res_xml = "\n".join(
        f"        <Resource name={quoteattr(lbl)} path={quoteattr(os.path.basename(tp))}/>" for lbl, tp in tracks
    )
    trk_xml = "\n".join(
        f"        <Track altColor=\"0,0,178\" color=\"13,148,136\" displayMode=\"EXPANDED\" id={quoteattr(os.path.basename(tp))} name={quoteattr(lbl)} visible=\"true\"/>"
        for lbl, tp in tracks
    )
    xml_doc = f"""<?xml version="1.0" encoding="UTF-8" standalone="no"?>
<Session genome={quoteattr(f"../{args.name}.ILRA.fasta")} hasGeneTrack="false" hasSequenceTrack="true" version="8">
    <Resources>
{res_xml}
    </Resources>
    <Panel height="540" name="FeaturePanel" width="1280">
        <Track attributeKey="Reference sequence" clazz="org.broad.igv.track.SequenceTrack" fontSize="10" id="Reference sequence" name="Reference sequence" visible="true"/>
{trk_xml}
    </Panel>
</Session>
"""
    with open(xml_path, "w", encoding="utf-8") as fh:
        fh.write(xml_doc)

    # 2. Pre-filled igvShinyApp.R (matching reanalyzerGSE)
    write_igv_shiny_app(qc_dir, args.name, tracks)

    # 3. True Single-File Self-Contained Offline IGV HTML (<name>_IGV_viewer.html)
    igv_html = os.path.join(qc_dir, f"{args.name}_IGV_viewer.html")
    create_report_bin = shutil.which("create_report")
    built_igv_js = False
    if create_report_bin and dedup_sites:
        samtools_bin = shutil.which("samtools")
        created_fai = False
        fai_path = asm_fa + ".fai"
        if not os.path.isfile(fai_path) and samtools_bin:
            subprocess.run([samtools_bin, "faidx", asm_fa], check=False)
            created_fai = True
        cmd = [
            create_report_bin,
            sites_tsv,
            "--fasta",
            asm_fa,
            "--sequence",
            "1",
            "--begin",
            "2",
            "--end",
            "3",
            "--info-columns",
            "category",
            "feature",
            "details",
            "--flanking",
            "750",
            "--standalone",
            "--title",
            f"ILRA v2.0 — Self-Contained IGV Browser ({args.name})",
            "--output",
            igv_html,
        ]
        if tracks:
            cmd.extend(["--tracks"] + [tp for _, tp in tracks])
        rc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        if created_fai and os.path.isfile(fai_path):
            os.remove(fai_path)
        if rc.returncode == 0 and os.path.isfile(igv_html) and os.path.getsize(igv_html) > 10_000:
            built_igv_js = True
            print(f"Wrote self-contained igv.js viewer: {igv_html}")

    if not built_igv_js:
        loci_payload = []
        for chrom, s1, e1, cat, feat, det in dedup_sites:
            full_s = seqs.get(chrom, "")
            sl_s = max(1, s1 - 250)
            sl_e = min(len(full_s), e1 + 250)
            loci_payload.append({
                "chrom": chrom,
                "start": s1,
                "end": e1,
                "slice_start": sl_s,
                "slice_end": sl_e,
                "category": cat,
                "feature": feat,
                "details": det,
                "seq": full_s[sl_s - 1 : sl_e],
            })
        safe_json = (
            json.dumps({"project": args.name, "loci": loci_payload}, separators=(",", ":"))
            .replace("&", "\\u0026")
            .replace("<", "\\u003c")
            .replace(">", "\\u003e")
        )
        with open(igv_html, "w", encoding="utf-8") as fh:
            fh.write(FALLBACK_IGV_HTML.replace("__JSON__", safe_json))
        print(f"Wrote offline IGV locus inspector fallback: {igv_html}")

    print(f"Wrote pre-configured IGV session: {xml_path} (and QC_and_others/igvShinyApp.R)")


if __name__ == "__main__":
    main()
