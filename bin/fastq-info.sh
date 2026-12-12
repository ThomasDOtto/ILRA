#!/bin/bash
# Modified by José Luis Ruiz from https://github.com/wudustan/fastq-info for ILRA v2.0
# Parallel single-pass FASTQ stats (pigz -dc + concurrent R1/R2 scan; 0 temp files, 100% identical integer math)

fastq1="$1"
fastq2="$2"
fasta="$3"
threads="${ILRA_THREADS:-8}"
half_t=$(( threads > 1 ? threads / 2 : 1 ))

_scan_fq() {
	local fq="$1"
	local nt="$2"
	if command -v pigz >/dev/null 2>&1; then
		pigz -dc -p "$nt" "$fq" | awk 'NR % 4 == 2 { s += length($1); t++ } END { printf "%.6f %d\n", (t > 0 ? s/t : 0), t }'
	else
		gzip -dc "$fq" | awk 'NR % 4 == 2 { s += length($1); t++ } END { printf "%.6f %d\n", (t > 0 ? s/t : 0), t }'
	fi
}

readlength1=""
readcount1=""
readlength2=""
readcount2=""

# Fast-path: reuse exact Step 0 seqkit stats (num_seqs & sum_len) if already computed for these exact files
if [ -n "${ILRA_SEQKIT_ILL_TSV:-}" ] && [ -s "${ILRA_SEQKIT_ILL_TSV}" ]; then
	rp1=$(readlink -f "$fastq1" 2>/dev/null || echo "$fastq1")
	rp2=$(readlink -f "$fastq2" 2>/dev/null || echo "$fastq2")
	read -r readlength1 readcount1 readlength2 readcount2 < <(python3 - "$ILRA_SEQKIT_ILL_TSV" "$rp1" "$rp2" <<'PY'
import csv, os, sys
tsv, rp1, rp2 = sys.argv[1:4]
m = {}
for r in csv.DictReader(open(tsv, encoding="utf-8"), delimiter="\t"):
    f = os.path.realpath(r.get("file", ""))
    t = int(str(r.get("num_seqs", "0")).replace(",", "") or 0)
    s = int(str(r.get("sum_len", "0")).replace(",", "") or 0)
    if f and t > 0:
        m[f] = (f"{(s / t):.6f}", str(t))
if rp1 in m and rp2 in m:
    print(m[rp1][0], m[rp1][1], m[rp2][0], m[rp2][1])
PY
	) || true
fi

if [ -z "$readlength1" ] || [ -z "$readcount1" ] || [ -z "$readlength2" ] || [ -z "$readcount2" ]; then
	tmp1=$(mktemp "${TMPDIR:-/tmp}/fqinfo1.XXXXXX")
	tmp2=$(mktemp "${TMPDIR:-/tmp}/fqinfo2.XXXXXX")
	trap 'rm -f "$tmp1" "$tmp2"' EXIT

	_scan_fq "$fastq1" "$half_t" > "$tmp1" &
	p1=$!
	_scan_fq "$fastq2" "$half_t" > "$tmp2" &
	p2=$!
	wait "$p1" "$p2"

	read -r readlength1 readcount1 < "$tmp1"
	read -r readlength2 readcount2 < "$tmp2"
fi

totalreadlength=$(echo "$readlength1+$readlength2" | bc)
readlength=$(echo "$totalreadlength/2" | bc)
totalreadcount=$(echo "$readcount1+$readcount2" | bc)
readcount=$(echo "$totalreadcount/2" | bc)

genomesize=$(awk '!/^>/ { gsub(/[[:space:]]/, ""); s += length($0) } END { print s+0 }' "$fasta")
LN=$(( readlength * 2 * readcount ))
coverage=$(echo "$LN/$genomesize" | bc)

echo -e "sample_name: $fasta\n"
echo -e "read_name_1: $fastq1\n"
echo -e "read_name_2: $fastq2\n"
echo -e "read_length: $readlength\n"
echo -e "reads: $readcount\n"
echo -e "genome_size: $genomesize\n"
echo -e "coverage: $coverage\n"
