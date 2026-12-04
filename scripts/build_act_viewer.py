#!/usr/bin/env python3
"""
Generate ILRA v2.0 ACT (Artemis Comparison Tool) deliverables from Step 3 ABACAS2:
  1. 3.ABACAS2/launch_ACT.sh          — zero-bloat Sanger 'act' CLI launcher (streams plain or .gz)
  2. QC_and_others/<name>_ACT_viewer.html — 100% offline self-contained HTML5/SVG ACT synteny & tiling viewer
"""

import argparse
import glob
import gzip
import json
import os
import re
import stat


def open_text(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "r", encoding="utf-8", errors="replace")


def read_fasta_lengths(path):
    lengths = {}
    if not path or not os.path.isfile(path):
        return lengths
    cur = None
    cur_len = 0
    with open_text(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur is not None:
                    lengths[cur] = cur_len
                cur = line[1:].split()[0]
                cur_len = 0
            else:
                cur_len += len(line)
    if cur is not None:
        lengths[cur] = cur_len
    return lengths


def parse_tiling_gff(gff_path):
    """Parse ABACAS2 Res.<chr>.contigs.gff placed contigs and N-gaps."""
    features = []
    if not os.path.isfile(gff_path):
        return features
    with open_text(gff_path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 9:
                continue
            ftype = parts[2].lower()
            try:
                start = int(float(parts[3]))
                end = int(float(parts[4]))
            except ValueError:
                continue
            if end < start:
                start, end = end, start
            strand = parts[6] if parts[6] in ("+", "-") else "+"
            attr = parts[8]
            label = attr
            m = re.search(r'(?:Name|ID|contig|note)\s*[= ]\s*"?([^";]+)"?', attr, re.IGNORECASE)
            if m:
                label = m.group(1).strip()
            else:
                m2 = re.search(r'"([^"]+)"', attr)
                if m2:
                    label = m2.group(1).strip()
            kind = "gap" if "gap" in ftype or "gap" in attr.lower() else "contig"
            features.append({
                "kind": kind,
                "start": start,
                "end": end,
                "strand": strand,
                "label": label[:80],
            })
    features.sort(key=lambda x: (x["start"], x["end"]))
    return features


def parse_ref_genes(gff_path, target_chrs, max_per_chr=600):
    genes = {c: [] for c in target_chrs}
    if not gff_path or not os.path.isfile(gff_path):
        return genes
    with open_text(gff_path) as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            chrom = parts[0]
            if chrom not in genes or len(genes[chrom]) >= max_per_chr:
                continue
            if parts[2] not in ("gene", "protein_coding_gene", "ncRNA_gene", "pseudogene"):
                continue
            try:
                s, e = int(parts[3]), int(parts[4])
            except ValueError:
                continue
            strand = parts[6] if parts[6] in ("+", "-") else "+"
            gid = parts[8]
            m = re.search(r"(?:ID|Name)=([^;]+)", gid)
            if m:
                gid = m.group(1)
            genes[chrom].append([s, e, strand, gid[:60]])
    return genes


def parse_blast_comp(blast_path, max_hits=2500):
    """Parse outfmt 6 BLAST comparison: query=Res.<chr>.fna, subject=Reference/<chr>."""
    hits = []
    if not os.path.isfile(blast_path):
        return hits
    with open_text(blast_path) as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 12:
                continue
            try:
                pident = round(float(p[2]), 2)
                alen = int(p[3])
                mismatch = int(p[4])
                gapopen = int(p[5])
                qs, qe = int(p[6]), int(p[7])
                ss, se = int(p[8]), int(p[9])
                evalue = p[10]
                bitscore = round(float(p[11]), 1)
            except ValueError:
                continue
            hits.append([qs, qe, ss, se, pident, alen, mismatch, gapopen, evalue, bitscore])
    hits.sort(key=lambda h: (-h[5], -h[4]))
    return hits[:max_hits]


def write_launch_act_script(abacas_dir, ref_path, gff_path):
    launcher = os.path.join(abacas_dir, "launch_ACT.sh")
    ref_q = ref_path or ""
    gff_q = gff_path or ""
    script = f"""#!/bin/bash
# Launch classic Sanger ACT (Artemis Comparison Tool) on ILRA Step 3 ABACAS2 output.
# Automatically streams plain or .gz-archived files via process substitution.

set -euo pipefail
ABACAS_DIR=$( cd "$( dirname "${{BASH_SOURCE[0]}}" )" &> /dev/null && pwd )
REF_FASTA={json.dumps(ref_q)}
REF_GFF={json.dumps(gff_q)}

list_chrs() {{
	find "$ABACAS_DIR/comp" -maxdepth 1 -type f \\( -name "comp.*.blast" -o -name "comp.*.blast.gz" \\) 2>/dev/null \\
		| sed -E 's,.*/comp\\.(.+)\\.blast(\\.gz)?$,\\1,' | sort -u
}}

if [ "${{1:-}}" == "--list" ] || [ -z "${{1:-}}" ]; then
	echo "Available ABACAS2 scaffolded chromosomes for ACT in $ABACAS_DIR:"
	list_chrs | sed 's/^/  - /'
	echo ""
	echo "Usage: $0 <chromosome_name>   (requires 'act' from bioconda::artemis in PATH and X11 display)"
	exit 0
fi

CHR="$1"
if ! command -v act >/dev/null 2>&1; then
	echo "ERROR: 'act' (bioconda::artemis) not found in PATH. Open QC_and_others/*_ACT_viewer.html in any browser instead!" >&2
	exit 1
fi

BLAST_FILE=""
if [ -f "$ABACAS_DIR/comp/comp.$CHR.blast" ]; then
	BLAST_FILE="$ABACAS_DIR/comp/comp.$CHR.blast"
elif [ -f "$ABACAS_DIR/comp/comp.$CHR.blast.gz" ]; then
	BLAST_FILE="$ABACAS_DIR/comp/comp.$CHR.blast.gz"
else
	echo "ERROR: No ACT BLAST comparison file found for chromosome '$CHR' in $ABACAS_DIR/comp/" >&2
	exit 1
fi

QRY_ASM=""
for cand in "$ABACAS_DIR/03b.assembly.fa" "$ABACAS_DIR/03b.assembly.fa.gz"; do
	[ -f "$cand" ] && {{ QRY_ASM="$cand"; break; }}
done
if [ -z "$QRY_ASM" ] || [ ! -f "$REF_FASTA" ]; then
	echo "ERROR: Missing reference ($REF_FASTA) or Step 3 assembly ($ABACAS_DIR/03b.assembly.fa[.gz])." >&2
	exit 1
fi

_extract_seq() {{
	local fa="$1"
	local id="$2"
	if command -v seqkit >/dev/null 2>&1; then
		seqkit grep -p "$id" "$fa"
	elif [[ "$fa" == *.gz ]]; then
		gzip -dc "$fa" | awk -v t="$id" '/^>/ {{ ok=(substr($1,2)==t) }} ok {{ print }}'
	else
		awk -v t="$id" '/^>/ {{ ok=(substr($1,2)==t) }} ok {{ print }}' "$fa"
	fi
}}

_stream_blast() {{
	if [[ "$BLAST_FILE" == *.gz ]]; then gzip -dc "$BLAST_FILE"; else cat "$BLAST_FILE"; fi
}}

TILING_GFF="$ABACAS_DIR/act_tiling/Res.$CHR.contigs.gff"
exec act \\
	<({{ [ -n "$REF_GFF" ] && [ -f "$REF_GFF" ] && awk -v c="$CHR" '$1==c || /^##gff-version/' "$REF_GFF" || true; _extract_seq "$REF_FASTA" "$CHR"; }}) \\
	<(_stream_blast) \\
	<({{ [ -f "$TILING_GFF" ] && cat "$TILING_GFF" || true; _extract_seq "$QRY_ASM" "$CHR"; }})
"""
    with open(launcher, "w", encoding="utf-8") as fh:
        fh.write(script)
    os.chmod(launcher, os.stat(launcher).st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    return launcher


HTML_TEMPLATE = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>__TITLE__</title>
<style>
  :root { --bg:#f8fafc; --card:#ffffff; --ink:#0f172a; --muted:#475569; --border:#cbd5e1; --accent:#1d4ed8; --fwd:#dc2626; --rev:#2563eb; --gap:#f59e0b; }
  * { box-sizing: border-box; }
  body { margin: 0; font-family: system-ui, -apple-system, Segoe UI, Roboto, sans-serif; background: var(--bg); color: var(--ink); }
  header { background: #0f172a; color: #f8fafc; padding: 14px 22px; display: flex; flex-wrap: wrap; justify-content: space-between; align-items: center; gap: 12px; }
  header h1 { margin: 0; font-size: 1.15rem; font-weight: 700; }
  header .sub { font-size: 0.85rem; color: #cbd5e1; }
  .wrap { max-width: 1500px; margin: 16px auto; padding: 0 18px 32px; }
  .toolbar { background: var(--card); border: 1px solid var(--border); border-radius: 8px; padding: 12px 16px; display: flex; flex-wrap: wrap; gap: 16px; align-items: center; margin-bottom: 12px; }
  .toolbar label { font-size: 0.85rem; font-weight: 600; color: var(--muted); display: flex; align-items: center; gap: 6px; }
  .toolbar select, .toolbar input[type="number"], .toolbar button { padding: 5px 9px; border: 1px solid var(--border); border-radius: 5px; font-size: 0.85rem; background: #fff; color: var(--ink); }
  .toolbar button { cursor: pointer; font-weight: 600; background: #eff6ff; border-color: #93c5fd; color: #1e40af; }
  .toolbar button:hover { background: #dbeafe; }
  .legend { display: flex; gap: 14px; font-size: 0.82rem; color: var(--muted); margin-left: auto; align-items: center; }
  .swatch { display: inline-block; width: 12px; height: 12px; border-radius: 3px; margin-right: 4px; vertical-align: middle; }
  .canvas-card { background: var(--card); border: 1px solid var(--border); border-radius: 8px; padding: 12px; overflow-x: auto; }
  svg#act-svg { display: block; background: #ffffff; user-select: none; }
  .inspector { margin-top: 10px; background: #f1f5f9; border: 1px solid var(--border); border-radius: 6px; padding: 9px 14px; font-size: 0.86rem; min-height: 36px; display: flex; align-items: center; justify-content: space-between; gap: 12px; }
  .grid { display: grid; grid-template-columns: 1fr 1fr; gap: 14px; margin-top: 14px; }
  @media (max-width: 1000px) { .grid { grid-template-columns: 1fr; } }
  .panel { background: var(--card); border: 1px solid var(--border); border-radius: 8px; padding: 12px 14px; }
  .panel h2 { margin: 0 0 8px; font-size: 0.96rem; color: #1e293b; }
  .tbl-wrap { max-height: 290px; overflow: auto; border: 1px solid #e2e8f0; border-radius: 5px; }
  table { width: 100%; border-collapse: collapse; font-size: 0.82rem; }
  th, td { padding: 6px 8px; border-bottom: 1px solid #e2e8f0; text-align: left; white-space: nowrap; }
  th { position: sticky; top: 0; background: #f8fafc; font-weight: 700; color: #334155; }
  tr.clickable:hover { background: #eff6ff; cursor: pointer; }
</style>
</head>
<body>
<header>
  <div>
    <h1 id="hdr-title">ILRA v2.0 — Self-Contained ACT Comparison Viewer</h1>
    <div class="sub" id="hdr-sub">Step 3 ABACAS2 Reference vs. Scaffolded Contigs &amp; BLAST+ Synteny</div>
  </div>
  <div class="sub" id="hdr-cmd"></div>
</header>
<div class="wrap">
  <div class="toolbar">
    <label>Chromosome: <select id="chr-select"></select></label>
    <label>Min % Identity: <input type="range" id="min-id" min="80" max="100" step="0.5" value="95"> <span id="min-id-val">95.0%</span></label>
    <label>Min Hit Length (bp): <input type="number" id="min-len" min="50" max="500000" step="250" value="500" style="width:88px"></label>
    <label><input type="checkbox" id="chk-fwd" checked> Forward</label>
    <label><input type="checkbox" id="chk-rev" checked> Inverted</label>
    <label><input type="checkbox" id="chk-genes" checked> Ref Genes</label>
    <label>Zoom: <button type="button" id="btn-zout">-</button> <span id="zoom-val">1.0x</span> <button type="button" id="btn-zin">+</button> <button type="button" id="btn-zreset">Reset</button></label>
    <div class="legend">
      <span><i class="swatch" style="background:#dc2626"></i>Collinear (+)</span>
      <span><i class="swatch" style="background:#2563eb"></i>Inverted (-)</span>
      <span><i class="swatch" style="background:#0d9488"></i>Placed Contig</span>
      <span><i class="swatch" style="background:#f59e0b"></i>N-Gap</span>
    </div>
  </div>
  <div class="canvas-card" id="canvas-wrap">
    <svg id="act-svg" height="390"></svg>
  </div>
  <div class="inspector" id="inspector">Hover or click any synteny ribbon, contig block, N-gap, or reference gene to inspect exact coordinates.</div>
  <div class="grid">
    <div class="panel">
      <h2 id="tiling-heading">Placed Contigs &amp; Scaffold N-Gaps</h2>
      <div class="tbl-wrap"><table id="tbl-tiling"><thead><tr><th>#</th><th>Type</th><th>Label</th><th>Start (bp)</th><th>End (bp)</th><th>Length (bp)</th><th>Strand</th></tr></thead><tbody></tbody></table></div>
    </div>
    <div class="panel">
      <h2 id="hits-heading">Filtered BLAST+ Synteny Alignments</h2>
      <div class="tbl-wrap"><table id="tbl-hits"><thead><tr><th>Query Start..End</th><th>Ref Start..End</th><th>Orient</th><th>% Id</th><th>Length (bp)</th><th>Mism</th><th>E-value</th></tr></thead><tbody></tbody></table></div>
    </div>
  </div>
</div>
<script id="act-data" type="application/json">__DATA_JSON__</script>
<script>
(function () {
  "use strict";
  var DATA = JSON.parse(document.getElementById("act-data").textContent);
  var NS = "http://www.w3.org/2000/svg";
  var chrSelect = document.getElementById("chr-select");
  var minIdInput = document.getElementById("min-id");
  var minIdVal = document.getElementById("min-id-val");
  var minLenInput = document.getElementById("min-len");
  var chkFwd = document.getElementById("chk-fwd");
  var chkRev = document.getElementById("chk-rev");
  var chkGenes = document.getElementById("chk-genes");
  var zoomVal = document.getElementById("zoom-val");
  var svg = document.getElementById("act-svg");
  var inspector = document.getElementById("inspector");
  var zoom = 1.0;

  document.getElementById("hdr-title").textContent = "ILRA v2.0 — ACT Synteny & Tiling Viewer (" + DATA.project + ")";
  document.getElementById("hdr-cmd").textContent = DATA.act_hint || "";

  function clearNode(el) {
    while (el.firstChild) {
      el.removeChild(el.firstChild);
    }
  }

  function svgEl(tag, attrs, text) {
    var node = document.createElementNS(NS, tag);
    if (attrs) {
      Object.keys(attrs).forEach(function (k) {
        node.setAttribute(k, String(attrs[k]));
      });
    }
    if (text !== undefined && text !== null) {
      node.textContent = String(text);
    }
    return node;
  }

  function fmtBp(n) {
    return Number(n || 0).toLocaleString("en-US");
  }

  DATA.chromosomes.forEach(function (c, idx) {
    var opt = document.createElement("option");
    opt.value = String(idx);
    opt.textContent = c.name + " (Ref " + fmtBp(c.ref_len) + " bp | Assembly " + fmtBp(c.qry_len) + " bp | " + c.hits.length + " hits)";
    chrSelect.appendChild(opt);
  });

  function setInspector(msg) {
    inspector.textContent = msg;
  }

  function render() {
    clearNode(svg);
    if (!DATA.chromosomes.length) {
      setInspector("No Step 3 ABACAS2 comparison files found.");
      return;
    }
    var chr = DATA.chromosomes[Number(chrSelect.value) || 0];
    var minId = parseFloat(minIdInput.value) || 0;
    var minLen = parseInt(minLenInput.value, 10) || 0;
    minIdVal.textContent = minId.toFixed(1) + "%";
    zoomVal.textContent = zoom.toFixed(1) + "x";

    var wrapWidth = Math.max(960, (document.getElementById("canvas-wrap").clientWidth || 1100) - 28);
    var W = Math.round(wrapWidth * zoom);
    var H = 390;
    var padL = 70, padR = 30;
    var plotW = W - padL - padR;
    svg.setAttribute("width", String(W));
    svg.setAttribute("height", String(H));

    var maxBp = Math.max(chr.ref_len || 1, chr.qry_len || 1, 1);
    var xScale = function (bp) { return padL + (bp / maxBp) * plotW; };

    var yRef = 68, yGene = 42, yQry = 316, barH = 16;

    // Labels
    svg.appendChild(svgEl("text", { x: 10, y: yRef + 12, fill: "#0f172a", "font-size": 12, "font-weight": 700 }, "Ref"));
    svg.appendChild(svgEl("text", { x: padL, y: 22, fill: "#334155", "font-size": 12, "font-weight": 600 }, "Reference: " + chr.name + " (" + fmtBp(chr.ref_len) + " bp)"));
    svg.appendChild(svgEl("text", { x: 10, y: yQry + 12, fill: "#0f172a", "font-size": 12, "font-weight": 700 }, "ILRA"));
    svg.appendChild(svgEl("text", { x: padL, y: H - 12, fill: "#334155", "font-size": 12, "font-weight": 600 }, "ABACAS2 Scaffold: " + chr.name + " (" + fmtBp(chr.qry_len) + " bp)"));

    // Reference backbone & ticks
    svg.appendChild(svgEl("rect", { x: padL, y: yRef, width: Math.max(2, (chr.ref_len / maxBp) * plotW), height: barH, rx: 3, fill: "#cbd5e1", stroke: "#64748b" }));
    svg.appendChild(svgEl("rect", { x: padL, y: yQry, width: Math.max(2, (chr.qry_len / maxBp) * plotW), height: barH, rx: 3, fill: "#e2e8f0", stroke: "#64748b" }));

    var nTicks = Math.min(20, Math.max(5, Math.round(6 * zoom)));
    var stepBp = Math.max(1000, Math.round(maxBp / nTicks / 1000) * 1000);
    for (var tp = 0; tp <= maxBp; tp += stepBp) {
      var tx = xScale(tp);
      svg.appendChild(svgEl("line", { x1: tx, y1: yRef - 5, x2: tx, y2: yRef, stroke: "#64748b" }));
      svg.appendChild(svgEl("text", { x: tx + 2, y: yRef - 8, fill: "#64748b", "font-size": 10 }, (tp / 1000).toFixed(0) + " kb"));
    }

    // Reference genes
    if (chkGenes.checked && chr.genes && chr.genes.length) {
      chr.genes.forEach(function (g) {
        var gx = xScale(g[0]);
        var gw = Math.max(1.5, xScale(g[1]) - gx);
        var gy = g[2] === "-" ? yGene + 9 : yGene;
        var grect = svgEl("rect", { x: gx, y: gy, width: gw, height: 7, fill: g[2] === "-" ? "#7c3aed" : "#0284c7", opacity: 0.85 });
        grect.addEventListener("mouseenter", function () {
          setInspector("Ref Gene: " + g[3] + " | " + chr.name + ":" + fmtBp(g[0]) + "-" + fmtBp(g[1]) + " (" + g[2] + ")");
        });
        svg.appendChild(grect);
      });
    }

    // Filtered BLAST ribbons
    var shownHits = [];
    chr.hits.forEach(function (h) {
      var qs = h[0], qe = h[1], ss = h[2], se = h[3], pid = h[4], alen = h[5], mism = h[6], evalStr = h[8];
      if (pid < minId || alen < minLen) { return; }
      var isRev = (qs > qe) !== (ss > se);
      if (!isRev && !chkFwd.checked) { return; }
      if (isRev && !chkRev.checked) { return; }
      shownHits.push({ h: h, isRev: isRev });

      var rx1 = xScale(ss), rx2 = xScale(se);
      var qx1 = xScale(qs), qx2 = xScale(qe);
      var pts = rx1.toFixed(1) + "," + (yRef + barH) + " " +
                rx2.toFixed(1) + "," + (yRef + barH) + " " +
                qx2.toFixed(1) + "," + yQry + " " +
                qx1.toFixed(1) + "," + yQry;
      var alpha = Math.max(0.18, Math.min(0.62, (pid - 75) / 40));
      var poly = svgEl("polygon", {
        points: pts,
        fill: isRev ? "#2563eb" : "#dc2626",
        "fill-opacity": alpha.toFixed(2),
        stroke: isRev ? "#1d4ed8" : "#b91c1c",
        "stroke-width": 0.6
      });
      var desc = (isRev ? "[INVERTED] " : "[COLLINEAR] ") + chr.name +
        " | Query " + fmtBp(qs) + ".." + fmtBp(qe) +
        " <-> Ref " + fmtBp(ss) + ".." + fmtBp(se) +
        " | Identity: " + pid.toFixed(2) + "% | Length: " + fmtBp(alen) + " bp | Mismatches: " + mism + " | E=" + evalStr;
      poly.addEventListener("mouseenter", function () {
        poly.setAttribute("fill-opacity", "0.85");
        setInspector(desc);
      });
      poly.addEventListener("mouseleave", function () {
        poly.setAttribute("fill-opacity", alpha.toFixed(2));
      });
      poly.addEventListener("click", function () { setInspector(desc); });
      svg.appendChild(poly);
    });

    // Placed contigs & N-gaps on query scaffold
    var ctgIdx = 0;
    chr.tiling.forEach(function (t) {
      var tx1 = xScale(t.start);
      var tw = Math.max(2, xScale(t.end) - tx1);
      var col = t.kind === "gap" ? "#f59e0b" : (ctgIdx++ % 2 === 0 ? "#0d9488" : "#0f766e");
      var rect = svgEl("rect", {
        x: tx1,
        y: t.kind === "gap" ? yQry - 3 : yQry,
        width: tw,
        height: t.kind === "gap" ? barH + 6 : barH,
        fill: col,
        stroke: "#0f172a",
        "stroke-width": 0.6
      });
      var tdesc = (t.kind === "gap" ? "[N-GAP] " : "[CONTIG " + t.strand + "] ") + t.label +
        " | " + fmtBp(t.start) + ".." + fmtBp(t.end) + " (" + fmtBp(t.end - t.start + 1) + " bp)";
      rect.addEventListener("mouseenter", function () { setInspector(tdesc); });
      rect.addEventListener("click", function () { setInspector(tdesc); });
      svg.appendChild(rect);
      if (t.kind === "contig" && tw > 55) {
        svg.appendChild(svgEl("text", { x: tx1 + 4, y: yQry + 28, fill: "#0f172a", "font-size": 10 }, t.label.slice(0, 24) + " (" + t.strand + ")"));
      }
    });

    // Populate tables safely via createElement / textContent
    var tbTil = document.querySelector("#tbl-tiling tbody");
    clearNode(tbTil);
    document.getElementById("tiling-heading").textContent = "Placed Contigs & N-Gaps (" + chr.tiling.length + ")";
    chr.tiling.forEach(function (t, idx) {
      var tr = document.createElement("tr");
      tr.className = "clickable";
      [idx + 1, t.kind.toUpperCase(), t.label, fmtBp(t.start), fmtBp(t.end), fmtBp(t.end - t.start + 1), t.strand].forEach(function (v) {
        var td = document.createElement("td");
        td.textContent = String(v);
        tr.appendChild(td);
      });
      tr.addEventListener("click", function () {
        setInspector((t.kind === "gap" ? "[N-GAP] " : "[CONTIG] ") + t.label + " | " + fmtBp(t.start) + ".." + fmtBp(t.end));
      });
      tbTil.appendChild(tr);
    });

    var tbHits = document.querySelector("#tbl-hits tbody");
    clearNode(tbHits);
    document.getElementById("hits-heading").textContent = "Filtered BLAST+ Synteny Alignments (" + shownHits.length + " / " + chr.hits.length + ")";
    shownHits.slice(0, 400).forEach(function (item) {
      var h = item.h;
      var tr = document.createElement("tr");
      tr.className = "clickable";
      [
        fmtBp(h[0]) + ".." + fmtBp(h[1]),
        fmtBp(h[2]) + ".." + fmtBp(h[3]),
        item.isRev ? "INV (-)" : "FWD (+)",
        h[4].toFixed(2) + "%",
        fmtBp(h[5]),
        h[6],
        h[8]
      ].forEach(function (v) {
        var td = document.createElement("td");
        td.textContent = String(v);
        tr.appendChild(td);
      });
      tr.addEventListener("click", function () {
        setInspector("BLAST Hit: Query " + fmtBp(h[0]) + ".." + fmtBp(h[1]) + " <-> Ref " + fmtBp(h[2]) + ".." + fmtBp(h[3]) + " (" + h[4].toFixed(2) + "%, " + fmtBp(h[5]) + " bp)");
      });
      tbHits.appendChild(tr);
    });
  }

  [chrSelect, minIdInput, minLenInput, chkFwd, chkRev, chkGenes].forEach(function (el) {
    el.addEventListener("input", render);
    el.addEventListener("change", render);
  });
  document.getElementById("btn-zin").addEventListener("click", function () { zoom = Math.min(20, zoom * 1.4); render(); });
  document.getElementById("btn-zout").addEventListener("click", function () { zoom = Math.max(1, zoom / 1.4); render(); });
  document.getElementById("btn-zreset").addEventListener("click", function () { zoom = 1.0; render(); });
  window.addEventListener("resize", render);
  render();
})();
</script>
</body>
</html>
"""


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--name", required=True)
    ap.add_argument("--reference", default="")
    ap.add_argument("--gff", default="")
    args = ap.parse_args()

    abacas_dir = os.path.join(args.outdir, "3.ABACAS2")
    comp_dir = os.path.join(abacas_dir, "comp")
    if not os.path.isdir(comp_dir):
        return

    blast_files = sorted(glob.glob(os.path.join(comp_dir, "comp.*.blast")) + glob.glob(os.path.join(comp_dir, "comp.*.blast.gz")))
    if not blast_files:
        return

    write_launch_act_script(abacas_dir, args.reference, args.gff)

    ref_lens = read_fasta_lengths(args.reference)
    qry_fa = ""
    for cand in (
        os.path.join(abacas_dir, "03b.assembly.fa"),
        os.path.join(abacas_dir, "03b.assembly.fa.gz"),
    ):
        if os.path.isfile(cand):
            qry_fa = cand
            break
    qry_lens = read_fasta_lengths(qry_fa)

    seen_chrs = {}
    for bf in blast_files:
        bn = os.path.basename(bf)
        m = re.match(r"^comp\.(.+)\.blast(?:\.gz)?$", bn)
        if m:
            seen_chrs.setdefault(m.group(1), bf)

    genes_by_chr = parse_ref_genes(args.gff, set(seen_chrs.keys()))
    chromosomes = []
    for chr_name in sorted(seen_chrs.keys()):
        bf = seen_chrs[chr_name]
        hits = parse_blast_comp(bf)
        til_gff = os.path.join(abacas_dir, "act_tiling", f"Res.{chr_name}.contigs.gff")
        if not os.path.isfile(til_gff):
            til_gff = os.path.join(abacas_dir, f"Res.{chr_name}.contigs.gff")
        tiling = parse_tiling_gff(til_gff)

        max_hit_ref = max([max(h[2], h[3]) for h in hits], default=1000)
        max_hit_qry = max([max(h[0], h[1]) for h in hits] + [t["end"] for t in tiling], default=1000)
        rlen = ref_lens.get(chr_name, max_hit_ref)
        qlen = qry_lens.get(chr_name, max_hit_qry)
        chromosomes.append({
            "name": chr_name,
            "ref_len": rlen,
            "qry_len": qlen,
            "tiling": tiling,
            "hits": hits,
            "genes": genes_by_chr.get(chr_name, []),
        })

    chromosomes.sort(key=lambda c: (-c["ref_len"], c["name"]))
    payload = {
        "project": args.name,
        "act_hint": f"Desktop ACT CLI: 3.ABACAS2/launch_ACT.sh {chromosomes[0]['name']}" if chromosomes else "",
        "chromosomes": chromosomes,
    }
    safe_json = (
        json.dumps(payload, separators=(",", ":"))
        .replace("&", "\\u0026")
        .replace("<", "\\u003c")
        .replace(">", "\\u003e")
    )

    qc_dir = os.path.join(args.outdir, "QC_and_others")
    os.makedirs(qc_dir, exist_ok=True)
    out_html = os.path.join(qc_dir, f"{args.name}_ACT_viewer.html")
    html_text = (
        HTML_TEMPLATE
        .replace("__TITLE__", f"ILRA v2.0 ACT Viewer — {args.name}".replace("<", "").replace(">", ""))
        .replace("__DATA_JSON__", safe_json)
    )
    with open(out_html, "w", encoding="utf-8") as fh:
        fh.write(html_text)
    print(f"Wrote self-contained ACT viewer: {out_html} (and 3.ABACAS2/launch_ACT.sh)")


if __name__ == "__main__":
    main()
