#!/usr/bin/env python3
"""Export ILRA v2.0 TSV summary tables into native OpenXML (.xlsx) spreadsheets.

Uses Python's standard library only (zero external runtime dependencies), enforces Excel's
32,767-character cell limit (splitting long text rows cleanly like reanalyzerGSE's R_convert_tables.R),
styles header rows in bold, and preserves numeric cell types.
"""

import argparse
import csv
import glob
import os
import zipfile
from xml.sax.saxutils import escape

MAX_CELL_CHARS = 32767


def col_letter(idx):
    """0-based column index -> Excel column letters (A, B, ..., Z, AA, ...)."""
    out = []
    n = idx + 1
    while n > 0:
        n, rem = divmod(n - 1, 26)
        out.append(chr(ord("A") + rem))
    return "".join(reversed(out))


def split_overflow_rows(rows):
    out = []
    for row in rows:
        chunks_per_col = []
        max_parts = 1
        for val in row:
            s = "" if val is None else str(val)
            if len(s) > MAX_CELL_CHARS:
                parts = [s[i : i + MAX_CELL_CHARS] for i in range(0, len(s), MAX_CELL_CHARS)]
            else:
                parts = [s]
            chunks_per_col.append(parts)
            if len(parts) > max_parts:
                max_parts = len(parts)
        for p_idx in range(max_parts):
            sub = []
            for parts in chunks_per_col:
                sub.append(parts[p_idx] if p_idx < len(parts) else "")
            out.append(sub)
    return out


def is_clean_number(val):
    if not val or val in ("-", "NA", "nan", "inf", "-inf"):
        return False
    if len(val) > 1 and val[0] == "0" and val[1].isdigit():
        return False
    try:
        float(val)
        return True
    except ValueError:
        return False


def write_xlsx(tsv_path, xlsx_path):
    with open(tsv_path, "r", encoding="utf-8", errors="replace") as fh:
        raw_rows = [r for r in csv.reader(fh, delimiter="\t") if any(c.strip() for c in r)]
    if not raw_rows or len(raw_rows[0]) < 2:
        return False

    rows = split_overflow_rows(raw_rows)
    sheet_rows_xml = []
    for r_idx, row in enumerate(rows, start=1):
        cells_xml = []
        style_attr = ' s="1"' if r_idx == 1 else ""
        for c_idx, val in enumerate(row):
            ref = f"{col_letter(c_idx)}{r_idx}"
            s = val.strip() if val else "-"
            if not s:
                s = "-"
            if r_idx > 1 and is_clean_number(s):
                cells_xml.append(f'<c r="{ref}"{style_attr}><v>{escape(s)}</v></c>')
            else:
                # Strip control chars invalid in XML 1.0
                clean_s = "".join(ch for ch in s if ch in ("\t", "\n", "\r") or ord(ch) >= 0x20)
                cells_xml.append(
                    f'<c r="{ref}" t="inlineStr"{style_attr}><is><t xml:space="preserve">{escape(clean_s)}</t></is></c>'
                )
        sheet_rows_xml.append(f'<row r="{r_idx}">{"".join(cells_xml)}</row>')

    sheet_xml = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
        f'<sheetData>{"".join(sheet_rows_xml)}</sheetData>'
        "</worksheet>"
    )
    styles_xml = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<styleSheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
        '<fonts count="2">'
        '<font><sz val="11"/><name val="Calibri"/></font>'
        '<font><b/><sz val="11"/><name val="Calibri"/></font>'
        "</fonts>"
        '<fills count="2"><fill><patternFill patternType="none"/></fill><fill><patternFill patternType="gray125"/></fill></fills>'
        '<borders count="1"><border><left/><right/><top/><bottom/><diagonal/></border></borders>'
        '<cellStyleXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0"/></cellStyleXfs>'
        '<cellXfs count="2">'
        '<xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0"/>'
        '<xf numFmtId="0" fontId="1" fillId="0" borderId="0" xfId="0" applyFont="1"/>'
        "</cellXfs>"
        "</styleSheet>"
    )
    wb_xml = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" '
        'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">'
        '<sheets><sheet name="ILRA_Table" sheetId="1" r:id="rId1"/></sheets>'
        "</workbook>"
    )
    wb_rels_xml = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
        '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet1.xml"/>'
        '<Relationship Id="rId2" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" Target="styles.xml"/>'
        "</Relationships>"
    )
    root_rels_xml = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
        '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="xl/workbook.xml"/>'
        "</Relationships>"
    )
    ctypes_xml = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
        '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
        '<Default Extension="xml" ContentType="application/xml"/>'
        '<Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>'
        '<Override PartName="/xl/worksheets/sheet1.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>'
        '<Override PartName="/xl/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/>'
        "</Types>"
    )

    with zipfile.ZipFile(xlsx_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("[Content_Types].xml", ctypes_xml)
        zf.writestr("_rels/.rels", root_rels_xml)
        zf.writestr("xl/workbook.xml", wb_xml)
        zf.writestr("xl/_rels/workbook.xml.rels", wb_rels_xml)
        zf.writestr("xl/styles.xml", styles_xml)
        zf.writestr("xl/worksheets/sheet1.xml", sheet_xml)
    return True


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--dir", required=True, help="Folder containing .tsv tables")
    args = ap.parse_args()

    if not os.path.isdir(args.dir):
        return
    converted = 0
    for tsv in sorted(glob.glob(os.path.join(args.dir, "*.tsv"))):
        xlsx = os.path.splitext(tsv)[0] + ".xlsx"
        if write_xlsx(tsv, xlsx):
            converted += 1
    print(f"Exported {converted} Excel (.xlsx) table(s) in {args.dir}")


if __name__ == "__main__":
    main()
