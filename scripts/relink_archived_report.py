#!/usr/bin/env python3
"""Rewrite report download/file links when tidy_tmp_files compresses intermediates (.gz / .cram).

Modeled on reanalyzerGSE/scripts/relink_archived_report.py so zero links in final_report.html
or sphinx_report/html/*.html break after end-of-pipeline storage tidying.
"""

import html
import os
import re
import sys
import urllib.parse

LINK_RE = re.compile(r'(<a\b[^>]*?\bhref=")([^"#?]+)("[^>]*>)(.*?)(</a>)', re.S)


def rewrite_html(html_path):
    base_dir = os.path.dirname(os.path.abspath(html_path))
    with open(html_path, "r", encoding="utf-8", errors="surrogateescape") as fh:
        text = fh.read()
    changed = 0

    def repl(m):
        nonlocal changed
        pre, href, mid, label, post = m.groups()
        if href.startswith(("http://", "https://", "mailto:", "javascript:")):
            return m.group(0)
        unquoted = urllib.parse.unquote(html.unescape(href))
        target = os.path.normpath(os.path.join(base_dir, unquoted))
        if os.path.exists(target):
            return m.group(0)
        for suffix, note in ((".gz", " (.gz)"), (".cram", " (.cram)")):
            if os.path.exists(target + suffix):
                changed += 1
                new_href = href + suffix
                new_mid = re.sub(r'(\bdownload=")([^"]+)(")', rf"\1\2{suffix}\3", mid)
                new_lbl = label if suffix in label else f"{label}{note}"
                return f"{pre}{new_href}{new_mid}{new_lbl}{post}"
        return m.group(0)

    updated = LINK_RE.sub(repl, text)
    if changed > 0:
        tmp = html_path + ".relink_tmp"
        with open(tmp, "w", encoding="utf-8", errors="surrogateescape") as fh:
            fh.write(updated)
        os.replace(tmp, html_path)
        print(f"Relinked {changed} compressed artifact link(s) in {os.path.basename(html_path)}")


def main():
    if len(sys.argv) < 2:
        sys.exit("Usage: relink_archived_report.py <ILRA_OUTPUT_DIR>")
    outdir = os.path.abspath(sys.argv[1])
    candidates = [os.path.join(outdir, "final_report.html")]
    sph_html = os.path.join(outdir, "sphinx_report", "html")
    if os.path.isdir(sph_html):
        for fn in sorted(os.listdir(sph_html)):
            if fn.endswith(".html"):
                candidates.append(os.path.join(sph_html, fn))
    for p in candidates:
        if os.path.isfile(p):
            rewrite_html(p)


if __name__ == "__main__":
    main()
