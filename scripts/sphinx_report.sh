#!/bin/bash
# Build interactive ILRA v2.0 final_report.html via Sphinx (sphinxdoc theme, collapsible sections,
# nested drawers, native :download:/literalinclude/index search, diagnostic admonitions, TSV+.xlsx links),
# with automatic standalone HTML fallback when sphinx-build is not installed.

path="$1"
project_name="$2"
tidy_report="${3:-yes}"

SCRIPT_DIR=$( cd "$( dirname "${BASH_SOURCE[0]}" )" &> /dev/null && pwd )
mkdir -p "$path/sphinx_report/_static"
cd "$path/sphinx_report" || exit 1

cat > _static/ilra_fold.js <<'FOLDJS'
(function () {
  function fold(el, head) {
    var body = document.createElement("div");
    body.className = "ilra-fold-body";
    while (head.nextSibling) {
      body.appendChild(head.nextSibling);
    }
    el.appendChild(body);
    el.classList.add("ilra-foldable");
    if (/^H2$/.test(head.tagName)) {
      el.classList.add("ilra-fold-top");
    }
    head.classList.add("ilra-fold-head");
    head.addEventListener("click", function (e) {
      if (e.target && e.target.closest && e.target.closest("a")) {
        return;
      }
      el.classList.toggle("ilra-folded");
    });
  }
  function openTo(id) {
    var t = id ? document.getElementById(id) : null;
    for (; t; t = t.parentElement) {
      if (t.classList) {
        t.classList.remove("ilra-folded");
      }
    }
  }
  function hashId(href) {
    if (!href) {
      return "";
    }
    var i = href.indexOf("#");
    return i < 0 ? "" : decodeURIComponent(href.slice(i + 1));
  }
  document.addEventListener("DOMContentLoaded", function () {
    var root = document.querySelector("div.body") || document.body;
    root.querySelectorAll("section, div.section").forEach(function (sec) {
      var head = Array.prototype.find.call(sec.children, function (c) {
        return /^H[2-6]$/.test(c.tagName);
      });
      if (head) {
        fold(sec, head);
      }
    });
    root.querySelectorAll("div.ilra-fold").forEach(function (blk) {
      if (!blk.firstElementChild) {
        return;
      }
      fold(blk, blk.firstElementChild);
      if (blk.classList.contains("ilra-fold-closed")) {
        blk.classList.add("ilra-folded");
      }
    });
    var first = root.querySelector(".ilra-foldable");
    if (first && first.parentNode) {
      var bar = document.createElement("div");
      bar.className = "ilra-fold-bar";
      [
        ["Collapse all sections", ".ilra-fold-top", true],
        ["Expand all", ".ilra-foldable", false]
      ].forEach(function (b) {
        var btn = document.createElement("button");
        btn.type = "button";
        btn.textContent = b[0];
        btn.addEventListener("click", function () {
          root.querySelectorAll(b[1]).forEach(function (el) {
            el.classList.toggle("ilra-folded", b[2]);
          });
        });
        bar.appendChild(btn);
      });
      first.parentNode.insertBefore(bar, first);
    }
    document.addEventListener("click", function (e) {
      var a = e.target && e.target.closest ? e.target.closest("a[href*='#']") : null;
      if (a) {
        var h = a.getAttribute("href") || "";
        if (h.charAt(0) === "#" || a.pathname === location.pathname) {
          openTo(hashId(h));
        }
      }
    });
    window.addEventListener("hashchange", function () {
      openTo(hashId(location.hash));
    });
    openTo(hashId(location.hash));
  });
})();
FOLDJS

cat > _static/ilra_fold.css <<'FOLDCSS'
.ilra-fold-head { cursor: pointer; }
.ilra-fold-head::before { content: "\25BE"; display: inline-block; width: 1.1em; color: #5a6b7b; }
.ilra-folded > .ilra-fold-head::before { content: "\25B8"; }
.ilra-folded > .ilra-fold-body { display: none; }
.ilra-fold { border: 1px solid #e2e8f0; border-radius: 4px; padding: 8px 12px; margin: 10px 0; background: #fbfcfe; }
.ilra-fold-bar { margin: 0 0 14px; }
.ilra-fold-bar button { margin-right: 8px; padding: 4px 12px; font-size: 12px; cursor: pointer; border: 1px solid #cbd5e1; background: #f8fafc; border-radius: 4px; }
.ilra-ai-box { background: #eef6ff; border-left: 5px solid #4a90d9; padding: 10px 14px; margin: 12px 0; border-radius: 4px; font-size: 13px; }
.ilra-ai-stamp { color: #5a6b7b; font-size: 11px; margin-bottom: 6px; }
.ilra-ai-p { margin: 4px 0; }
.ilra-badge-red { color: #b91c1c; background: #fee2e2; padding: 1px 5px; border-radius: 3px; font-weight: 600; }
.ilra-badge-orange { color: #c2410c; background: #ffedd5; padding: 1px 5px; border-radius: 3px; font-weight: 600; }
.ilra-badge-yellow { color: #854d0e; background: #fef9c3; padding: 1px 5px; border-radius: 3px; font-weight: 600; }
.ilra-badge-green { color: #15803d; background: #dcfce7; padding: 1px 5px; border-radius: 3px; font-weight: 600; }
.ilra-plot img { max-width: 100%; height: auto; border: 1px solid #e2e8f0; border-radius: 4px; margin: 8px 0; }
.ilra-dl { font-size: 12px; font-weight: 600; color: #2563eb; text-decoration: none; }
.ilra-links li { margin: 4px 0; }
.admonition.warning { background: #fffbeb; border-left: 4px solid #d97706; padding: 10px 14px; margin: 12px 0; border-radius: 4px; }
.admonition.note { background: #f0f9ff; border-left: 4px solid #0284c7; padding: 10px 14px; margin: 12px 0; border-radius: 4px; }
.admonition-title { font-weight: 700; margin: 0 0 4px; }
@media print {
  .ilra-folded > .ilra-fold-body { display: block; }
  .ilra-fold-bar { display: none; }
}
FOLDCSS

SPHINX_CMD=""
if command -v sphinx-build >/dev/null 2>&1; then
	SPHINX_CMD="sphinx-build"
elif python3 -m sphinx --version >/dev/null 2>&1; then
	SPHINX_CMD="python3 -m sphinx"
fi

if [ -n "$SPHINX_CMD" ]; then
	python3 "$SCRIPT_DIR/build_report_rst.py" \
		--outdir "$path" --name "$project_name" \
		--rst-out "$path/sphinx_report/index.rst" \
		--css-file "$path/sphinx_report/_static/ilra_fold.css" \
		--js-file "$path/sphinx_report/_static/ilra_fold.js"

	cat > conf.py <<PYCONF
import os

project = '${project_name}'
author = 'ILRA v2.1'
extensions = []
templates_path = ['_templates']
exclude_patterns = ['_build', 'Thumbs.db', '.DS_Store', 'html', 'doctrees']
html_theme = 'sphinxdoc'
html_static_path = ['_static']
html_js_files = ['ilra_fold.js']
html_css_files = ['ilra_fold.css']
html_extra_path = [
    os.path.abspath(p)
    for p in ['../QC_and_others']
    if os.path.exists(p)
]
PYCONF

	$SPHINX_CMD -M html . . &> sphinx.log || true
	if [ -f "$path/sphinx_report/html/index.html" ]; then
		# Make relative workspace links inside sphinx_report/html/index.html point cleanly up two levels (../../)
		sed -i -E 's,(href|src)="(QC_and_others/|0\.Read_QC/|1\.Filtering/|2\.MegaBLAST/|3\.ABACAS2/|4\.iCORN2/|4\.pilon/|4\.polypolish/|5\.Circlator/|6\.Decontamination/|7\.Stats/|provenance/|Excluded\.contigs\.fofn|[^"/]+\.ILRA\.fasta),\1="../../\2,g' "$path/sphinx_report/html/index.html"

		# Create root-level final_report.html pointing Sphinx assets (_static, _downloads, _images, _sources, search, genindex) into sphinx_report/html/
		cp "$path/sphinx_report/html/index.html" "$path/final_report.html"
		sed -i -E 's,(href|src)="\.\./\.\./(QC_and_others/|0\.Read_QC/|1\.Filtering/|2\.MegaBLAST/|3\.ABACAS2/|4\.iCORN2/|4\.pilon/|4\.polypolish/|5\.Circlator/|6\.Decontamination/|7\.Stats/|provenance/|Excluded\.contigs\.fofn|[^"/]+\.ILRA\.fasta),\1="\2,g' "$path/final_report.html"
		sed -i 's,href="_static/,href="sphinx_report/html/_static/,g' "$path/final_report.html"
		sed -i 's,src="_static/,src="sphinx_report/html/_static/,g' "$path/final_report.html"
		sed -i 's,href="_sources/,href="sphinx_report/html/_sources/,g' "$path/final_report.html"
		sed -i 's,href="_downloads/,href="sphinx_report/html/_downloads/,g' "$path/final_report.html"
		sed -i 's,src="_images/,src="sphinx_report/html/_images/,g' "$path/final_report.html"
		sed -i 's,href="_images/,href="sphinx_report/html/_images/,g' "$path/final_report.html"
		sed -i 's,href="genindex,href="sphinx_report/html/genindex,g' "$path/final_report.html"
		sed -i 's,href="search,href="sphinx_report/html/search,g' "$path/final_report.html"
		sed -i 's,action="search.html",action="sphinx_report/html/search.html",g' "$path/final_report.html"

		if [ "$tidy_report" == "yes" ] && [ -f "$SCRIPT_DIR/prune_sphinx_html.py" ]; then
			python3 "$SCRIPT_DIR/prune_sphinx_html.py" "$path/sphinx_report/html" --source-root "$path" --extra-html "$path/final_report.html" || true
		fi
		echo "Sphinx final_report.html generated at: $path/final_report.html"
		exit 0
	fi
fi

# Fallback: standalone HTML report with identical tables, admonitions, drawers, plots, AI callouts, and folding
python3 "$SCRIPT_DIR/build_report_rst.py" \
	--outdir "$path" --name "$project_name" \
	--rst-out "$path/sphinx_report/index.rst" \
	--fallback-html "$path/final_report.html" \
	--css-file "$path/sphinx_report/_static/ilra_fold.css" \
	--js-file "$path/sphinx_report/_static/ilra_fold.js"
echo "Standalone final_report.html generated at: $path/final_report.html"
