#!/usr/bin/env python3
"""Resolve and download public ENA / SRA sequencing runs for ILRA v2.0 (-I, -c, -rlr).

Supports:
  --preview  : Read-only metadata lookup for -dry yes (prints run IDs, platform, layout, size).
  --download : Downloads FASTQs via fastq-dl (respecting --compression-level) or direct ENA HTTPS
               with MD5 verification, merging multi-run accessions into the expected target path.
"""

import argparse
import csv
import hashlib
import io
import os
import re
import shutil
import subprocess
import sys
import time
import urllib.parse
import urllib.request

ACC_RE = re.compile(
    r"^(SRR|ERR|DRR|SRS|ERS|DRS|SRX|ERX|DRX|SRP|ERP|DRP|SAMN|SAMEA|SAMD|PRJNA|PRJEB|PRJDB)[0-9]+$",
    re.IGNORECASE,
)

ENA_FIELDS = [
    "run_accession",
    "sample_accession",
    "experiment_accession",
    "study_accession",
    "scientific_name",
    "tax_id",
    "library_layout",
    "library_strategy",
    "instrument_platform",
    "instrument_model",
    "read_count",
    "base_count",
    "fastq_bytes",
    "fastq_md5",
    "fastq_ftp",
]


def parse_accessions(raw_spec):
    accs = [tok.strip() for tok in raw_spec.split(",") if tok.strip()]
    if not accs:
        raise ValueError("Empty accession specification.")
    for a in accs:
        if not ACC_RE.match(a):
            raise ValueError(f"Invalid ENA/SRA accession token: {a!r}")
    return accs


def fetch_ena_runs(acc, retries=3):
    q = urllib.parse.urlencode(
        {
            "accession": acc,
            "result": "read_run",
            "fields": ",".join(ENA_FIELDS),
            "format": "tsv",
            "limit": "0",
        }
    )
    url = f"https://www.ebi.ac.uk/ena/portal/api/filereport?{q}"
    last_err = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "ILRA/2.0 ena_download.py"})
            with urllib.request.urlopen(req, timeout=60) as resp:
                txt = resp.read().decode("utf-8", errors="replace")
            rows = [r for r in csv.DictReader(io.StringIO(txt), delimiter="\t") if r.get("run_accession")]
            return rows
        except Exception as exc:
            last_err = exc
            if attempt + 1 < retries:
                time.sleep(3 * (attempt + 1))
    raise RuntimeError(f"ENA Portal lookup failed for {acc}: {last_err}")


def resolve_all_runs(raw_spec, mode):
    accs = parse_accessions(raw_spec)
    seen = set()
    all_rows = []
    for a in accs:
        for r in fetch_ena_runs(a):
            run_id = r["run_accession"]
            if run_id in seen:
                continue
            # Filter by expected layout/platform when a study/sample mixes Illumina + PacBio/ONT
            plat = (r.get("instrument_platform") or "").upper()
            layout = (r.get("library_layout") or "").upper()
            if mode == "paired" and plat in ("PACBIO_SMRT", "OXFORD_NANOPORE"):
                continue
            if mode == "paired" and layout and layout != "PAIRED":
                continue
            if mode == "long" and plat == "ILLUMINA":
                continue
            seen.add(run_id)
            all_rows.append(r)
    return all_rows


def format_gb(byte_str):
    tot = sum(int(x) for x in (byte_str or "").split(";") if x.strip().isdigit())
    return tot


def print_preview(raw_spec, mode):
    rows = resolve_all_runs(raw_spec, mode)
    if not rows:
        print(f"ERROR: No matching ENA FASTQ runs resolved for {raw_spec!r} (mode={mode}).", file=sys.stderr)
        return 1
    tot_bytes = sum(format_gb(r.get("fastq_bytes", "")) for r in rows)
    with_fq = [r for r in rows if (r.get("fastq_ftp") or "").strip()]
    print(
        f"  ok: ENA resolved {raw_spec} -> {len(rows)} run(s) "
        f"({len(with_fq)} with direct FASTQ, {tot_bytes / 1e9:.2f} GB total):"
    )
    for r in rows[:10]:
        mb = format_gb(r.get("fastq_bytes", "")) / 1e6
        print(
            f"      - {r['run_accession']}: {r.get('instrument_model','-')} | "
            f"{r.get('library_layout','-')} | {mb:.1f} MB | {r.get('scientific_name','-')}"
        )
    if len(rows) > 10:
        print(f"      ... and {len(rows) - 10} additional run(s)")
    if not with_fq and not shutil.which("fastq-dl"):
        print(
            f"  WARNING: {raw_spec} has no pre-built ENA FASTQs and 'fastq-dl' is not in PATH.",
            file=sys.stderr,
        )
    return 0


def md5_file(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        while True:
            chunk = fh.read(1024 * 1024)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def https_download(ftp_entry, expected_md5, dest_path):
    url = ftp_entry if ftp_entry.startswith(("http://", "https://")) else f"https://{ftp_entry}"
    for attempt in range(4):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "ILRA/2.0 ena_download.py"})
            with urllib.request.urlopen(req, timeout=180) as resp, open(dest_path, "wb") as out:
                shutil.copyfileobj(resp, out, length=1024 * 1024)
            if expected_md5:
                got = md5_file(dest_path)
                if got.lower() != expected_md5.lower():
                    raise RuntimeError(f"MD5 mismatch on {os.path.basename(dest_path)}: got {got}, expected {expected_md5}")
            return
        except Exception as exc:
            if attempt == 3:
                raise RuntimeError(f"Failed downloading {url}: {exc}") from exc
            time.sleep(5 * (attempt + 1))


def recompress_or_concat(inputs, out_gz, threads, comp_level):
    if len(inputs) == 1 and comp_level == 6:
        shutil.move(inputs[0], out_gz)
        return
    pigz = shutil.which("pigz")
    if pigz and comp_level != 6:
        with open(out_gz, "wb") as out_fh:
            p1 = subprocess.Popen([pigz, "-dc", "-p", str(threads)] + inputs, stdout=subprocess.PIPE)
            p2 = subprocess.Popen([pigz, f"-{comp_level}", "-p", str(threads)], stdin=p1.stdout, stdout=out_fh)
            p1.stdout.close()
            rc2 = p2.wait()
            rc1 = p1.wait()
            if rc1 != 0 or rc2 != 0:
                raise RuntimeError("pigz recompression failed")
    else:
        with open(out_gz, "wb") as out_fh:
            for p in inputs:
                with open(p, "rb") as in_fh:
                    shutil.copyfileobj(in_fh, out_fh, length=1024 * 1024)
    for p in inputs:
        if os.path.exists(p):
            os.remove(p)


def download_runs(raw_spec, mode, dest_dir, out_name, threads, comp_level):
    os.makedirs(dest_dir, exist_ok=True)
    rows = resolve_all_runs(raw_spec, mode)
    if not rows:
        raise RuntimeError(f"No matching ENA/SRA runs found for {raw_spec!r} (mode={mode}).")

    fqdl = shutil.which("fastq-dl")
    r1_parts, r2_parts, single_parts = [], [], []

    for r in rows:
        run_id = r["run_accession"]
        run_sub = os.path.join(dest_dir, f"_tmp_{run_id}")
        os.makedirs(run_sub, exist_ok=True)
        ftps = [x.strip() for x in (r.get("fastq_ftp") or "").split(";") if x.strip()]
        md5s = [x.strip() for x in (r.get("fastq_md5") or "").split(";")]

        if fqdl:
            cmd = [
                fqdl,
                "--accession",
                run_id,
                "--outdir",
                run_sub,
                "--cpus",
                str(max(1, threads)),
                "--gzip-level",
                str(comp_level),
                "--max-attempts",
                "5",
                "--force",
            ]
            res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
            if res.returncode != 0 and not ftps:
                raise RuntimeError(f"fastq-dl failed for {run_id}:\n{res.stdout}")

        produced = sorted(
            os.path.join(run_sub, fn)
            for fn in os.listdir(run_sub)
            if fn.endswith((".fastq.gz", ".fq.gz"))
        )
        if not produced:
            if not ftps:
                raise RuntimeError(f"No ENA FASTQ links available for {run_id} and fastq-dl unavailable/failed.")
            for idx, f_url in enumerate(ftps):
                bname = os.path.basename(f_url)
                exp_md5 = md5s[idx] if idx < len(md5s) else ""
                dst = os.path.join(run_sub, bname)
                https_download(f_url, exp_md5, dst)
                produced.append(dst)

        if mode == "paired":
            p1 = [p for p in produced if re.search(r"_(R?1)\.(fastq|fq)\.gz$", p)]
            p2 = [p for p in produced if re.search(r"_(R?2)\.(fastq|fq)\.gz$", p)]
            if not p1 or not p2:
                raise RuntimeError(f"Run {run_id} did not yield paired _1/_2 FASTQ files: {produced}")
            dst1 = os.path.join(dest_dir, f"{run_id}_1.fastq.gz")
            dst2 = os.path.join(dest_dir, f"{run_id}_2.fastq.gz")
            shutil.move(p1[0], dst1)
            shutil.move(p2[0], dst2)
            r1_parts.append(dst1)
            r2_parts.append(dst2)
        else:
            for idx, p in enumerate(produced):
                dst = os.path.join(dest_dir, f"{run_id}_{idx}.fastq.gz")
                shutil.move(p, dst)
                single_parts.append(dst)
        shutil.rmtree(run_sub, ignore_errors=True)

    if mode == "paired":
        out_prefix = os.path.join(dest_dir, out_name)
        recompress_or_concat(r1_parts, f"{out_prefix}_1.fastq.gz", threads, comp_level)
        recompress_or_concat(r2_parts, f"{out_prefix}_2.fastq.gz", threads, comp_level)
        print(out_prefix)
    else:
        out_fq = os.path.join(dest_dir, f"{out_name}.fastq.gz")
        recompress_or_concat(single_parts, out_fq, threads, comp_level)
        print(out_fq)
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--accession", required=True, help="ENA/SRA accession(s), comma-separated")
    ap.add_argument("--mode", choices=["paired", "long"], default="paired")
    ap.add_argument("--preview", action="store_true")
    ap.add_argument("--download", action="store_true")
    ap.add_argument("--dest-dir", default="")
    ap.add_argument("--out-name", default="ena_reads")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--compression-level", type=int, default=6)
    args = ap.parse_args()

    try:
        if args.preview:
            sys.exit(print_preview(args.accession, args.mode))
        if args.download:
            if not args.dest_dir:
                ap.error("--dest-dir is required with --download")
            sys.exit(
                download_runs(
                    args.accession,
                    args.mode,
                    args.dest_dir,
                    args.out_name,
                    args.threads,
                    max(1, min(9, args.compression_level)),
                )
            )
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
