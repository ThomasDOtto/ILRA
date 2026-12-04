#!/usr/bin/env python3
"""Shrink a built Sphinx html/ tree safely via duplicate pruning and hard-linking."""

import argparse
import os
import re
import sys
from urllib.parse import unquote

GENERATED_DIRS = {"_static", "_downloads", "_sources", "_images", "_modules"}
GENERATED_NAMES = {"objects.inv", "searchindex.js", ".nojekyll", ".buildinfo"}
KEEP_EXT = {
    ".html", ".htm", ".css", ".js", ".map", ".json", ".svg", ".ico",
    ".woff", ".woff2", ".ttf", ".eot", ".otf", ".inv",
}
SCAN_EXT = {".html", ".htm", ".js", ".css"}
NEVER_KEEP_EXT = {".bam", ".bai", ".cram", ".crai", ".csi", ".sam"}

ATTR_RE = re.compile(
    rb"""(?:href|src|data-src|data-href|srcset|action|content)\s*=\s*["']([^"'>]+)["']""",
    re.IGNORECASE,
)
URL_RE = re.compile(rb"""url\(\s*['"]?([^'")]+)""", re.IGNORECASE)
EXT_RE = re.compile(
    rb"""\.(?:txt|tsv|csv|xlsx|xls|pdf|png|jpg|jpeg|gif|svg|zip|gz|tar|bed|html|htm|json|log|out|xml)(?![\w])""",
    re.IGNORECASE,
)
NAME_BYTES = frozenset(b"abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_.-+")
MAX_NAME = 200


def _within_boundary(path, root):
    real_p = os.path.realpath(path)
    real_r = os.path.realpath(root)
    return real_p == real_r or real_p.startswith(real_r + os.sep)


def collect_references(root, extra_files):
    refs = set()

    def add(raw):
        try:
            token = unquote(raw.decode("utf-8", "replace")).strip()
        except Exception:
            return
        token = token.split("#", 1)[0].split("?", 1)[0].strip()
        if not token or "://" in token or token.startswith(("mailto:", "data:", "javascript:")):
            return
        refs.add(token.lstrip("./"))
        refs.add(os.path.basename(token))

    targets = list(extra_files)
    for dirpath, _, filenames in os.walk(root):
        for fn in filenames:
            if os.path.splitext(fn)[1].lower() in SCAN_EXT:
                targets.append(os.path.join(dirpath, fn))

    for path in targets:
        try:
            with open(path, "rb") as fh:
                blob = fh.read()
        except OSError:
            continue
        for m in ATTR_RE.finditer(blob):
            add(m.group(1))
        for m in URL_RE.finditer(blob):
            add(m.group(1))
        for m in EXT_RE.finditer(blob):
            start = m.start()
            left = max(0, start - MAX_NAME)
            i = start
            while i > left and blob[i - 1] in NAME_BYTES:
                i -= 1
            if i < start:
                add(blob[i:m.end()])
    return refs


def is_generated(rel):
    return rel.split(os.sep)[0] in GENERATED_DIRS or os.path.basename(rel) in GENERATED_NAMES


def is_referenced(rel, name, refs):
    return name in refs or rel in refs or rel.replace(os.sep, "/") in refs


def index_originals(source_root, html_root):
    index = {}
    for dirpath, dirnames, filenames in os.walk(source_root):
        dirnames[:] = [
            d for d in dirnames
            if os.path.realpath(os.path.join(dirpath, d)) != html_root and d != "sphinx_report"
        ]
        for fn in filenames:
            full = os.path.join(dirpath, fn)
            try:
                if os.path.islink(full) or not _within_boundary(full, source_root):
                    continue
                index.setdefault(fn, []).append((full, os.path.getsize(full)))
            except OSError:
                continue
    return index


def same_content(a, b):
    try:
        with open(a, "rb") as fa, open(b, "rb") as fb:
            while True:
                ba = fa.read(1 << 20)
                bb = fb.read(1 << 20)
                if ba != bb:
                    return False
                if not ba:
                    return True
    except OSError:
        return False


def human(n):
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if abs(n) < 1024 or unit == "TB":
            return "%.1f %s" % (n, unit)
        n /= 1024.0


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("html_root")
    ap.add_argument("--source-root", default=None)
    ap.add_argument("--extra-html", action="append", default=[])
    ap.add_argument("--no-link", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    html_root = os.path.realpath(args.html_root)
    if not os.path.isdir(html_root):
        return 0
    if not args.force and (
        os.path.basename(html_root) != "html"
        or not os.path.isfile(os.path.join(os.path.dirname(html_root), "conf.py"))
    ):
        return 0

    source_root = os.path.realpath(args.source_root or os.path.dirname(os.path.dirname(html_root)))
    refs = collect_references(html_root, [p for p in args.extra_html if os.path.isfile(p)])
    originals = index_originals(source_root, html_root)

    removed = removed_bytes = linked = linked_bytes = unique = 0
    for dirpath, _, filenames in os.walk(html_root):
        for fn in filenames:
            full = os.path.join(dirpath, fn)
            if not _within_boundary(full, html_root):
                continue
            rel = os.path.relpath(full, html_root)
            try:
                st = os.lstat(full)
            except OSError:
                continue
            if not os.path.isfile(full) or os.path.islink(full):
                continue

            twin = None
            for cand, size in originals.get(fn, ()):
                if (
                    size == st.st_size
                    and _within_boundary(cand, source_root)
                    and os.path.realpath(cand) != os.path.realpath(full)
                    and same_content(full, cand)
                ):
                    twin = cand
                    break
            if twin is None:
                unique += 1
                continue

            ext = os.path.splitext(fn)[1].lower()
            keep = ext not in NEVER_KEEP_EXT and (
                is_generated(rel) or ext in KEEP_EXT or is_referenced(rel, fn, refs)
            )
            if not keep:
                if not args.dry_run:
                    try:
                        os.remove(full)
                        removed += 1
                        removed_bytes += st.st_size
                    except OSError:
                        pass
                else:
                    removed += 1
                    removed_bytes += st.st_size
                continue

            if args.no_link or st.st_nlink > 1 or st.st_size == 0:
                continue
            if not args.dry_run:
                tmp = full + ".ilra_relink"
                try:
                    os.link(twin, tmp)
                    os.replace(tmp, full)
                    linked += 1
                    linked_bytes += st.st_size
                except OSError:
                    if os.path.lexists(tmp):
                        try:
                            os.remove(tmp)
                        except OSError:
                            pass
            else:
                linked += 1
                linked_bytes += st.st_size

    if not args.dry_run:
        for dirpath, dirnames, filenames in os.walk(html_root, topdown=False):
            if dirpath != html_root and _within_boundary(dirpath, html_root) and not dirnames and not filenames:
                try:
                    os.rmdir(dirpath)
                except OSError:
                    pass

    print(
        "Report tidying: removed %d duplicate(s) (%s); hard-linked %d file(s) (%s); kept %d unique report file(s)."
        % (removed, human(removed_bytes), linked, human(linked_bytes), unique)
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
