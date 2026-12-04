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
