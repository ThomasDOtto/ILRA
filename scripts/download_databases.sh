#!/bin/bash
# ILRA v2.0 Decontamination Database Installer
# Downloads official Kraken2 pre-built indexes from Ben Langmead's AWS S3 collection
# (https://benlangmead.github.io/aws-indexes/k2) and NCBI FCS / GenBank BLAST & taxdump DBs.

set -euo pipefail

DB_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)/databases"
PRESET="pluspfp_16gb"
MODE="both"
THREADS=8

usage() {
	cat <<EOF
Usage: bash scripts/download_databases.sh [options]

Options:
  -D, --outdir <dir>       Destination database directory (default: $DB_DIR)
  -p, --preset <name>      Langmead AWS k2 index preset (https://benlangmead.github.io/aws-indexes/k2):
                             pluspfp        Standard + Protozoa + Fungi + Plant (~214 GB archive; universal)
                             pluspf         Standard + Protozoa + Fungi (~96 GB archive)
                             pluspfp_16gb   16 GB RAM-capped PlusPFP (~11 GB archive; default)
                             pluspfp_8gb    8 GB RAM-capped PlusPFP (~6 GB archive)
                             eupathdb48     Standard + EuPathDB48 eukaryotic pathogens (~9 GB archive)
                             core_nt        Comprehensive NCBI core_nt (~264 GB archive)
                             standard       Bacteria + Archaea + Viral + Human + UniVec_Core
                             skip           Skip Kraken2 index download (install NCBI BLAST/taxdump only)
  -m, --mode <both|taxon|blast>
                           Which database group(s) to stage (default: both)
  -t, --threads <int>      Decompression threads for pigz (default: 8)
  -h, --help               Show this help
EOF
}

while [ $# -gt 0 ]; do
	case "$1" in
		-D|--outdir)  DB_DIR="$2"; shift 2 ;;
		-p|--preset)  PRESET="$2"; shift 2 ;;
		-m|--mode)    MODE="$2"; shift 2 ;;
		-t|--threads) THREADS="$2"; shift 2 ;;
		-h|--help)    usage; exit 0 ;;
		*) echo "Unknown argument: $1" >&2; usage; exit 1 ;;
	esac
done

mkdir -p "$DB_DIR"
DB_DIR="$(cd "$DB_DIR" && pwd)"

resolve_aws_k2_url() {
	local preset="$1"
	python3 - "$preset" <<'PY'
import re, sys, urllib.request
preset = sys.argv[1]
pattern_map = {
    "pluspfp":      r"k2_pluspfp_(\d{8})\.tar\.gz$",
    "pluspf":       r"k2_pluspf_(\d{8})\.tar\.gz$",
    "pluspfp_16gb": r"k2_pluspfp_16_?GB_(\d{8})\.tar\.gz$",
    "pluspfp_8gb":  r"k2_pluspfp_08_?GB_(\d{8})\.tar\.gz$",
    "eupathdb48":   r"k2_eupathdb48_(\d{8})\.tar\.gz$",
    "core_nt":      r"k2_core_nt_(\d{8})\.tar\.gz$",
    "standard":     r"k2_standard_(\d{8})\.tar\.gz$",
}
pat = pattern_map.get(preset)
if not pat:
    sys.exit(f"Unsupported preset: {preset}")
html = urllib.request.urlopen("https://benlangmead.github.io/aws-indexes/k2", timeout=30).read().decode()
urls = set(re.findall(r"https://genome-idx\.s3\.amazonaws\.com/kraken/[^\s\"<>]+\.tar\.gz", html))
matches = []
for u in urls:
    m = re.search(pat, u, re.IGNORECASE)
    if m:
        matches.append((m.group(1), u))
if not matches:
    sys.exit(f"Could not resolve latest AWS k2 URL for preset '{preset}'")
matches.sort()
print(matches[-1][1])
PY
}

if [[ "$MODE" == "taxon" || "$MODE" == "both" ]]; then
	echo "=== Staging NCBI Taxonomy (taxdump) in $DB_DIR/taxdump ==="
	mkdir -p "$DB_DIR/taxdump"
	if [ ! -f "$DB_DIR/taxdump/names.dmp" ]; then
		curl -fSL --retry 5 -C - -o "$DB_DIR/taxdump/taxdmp.zip" "https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdmp.zip"
		unzip -o "$DB_DIR/taxdump/taxdmp.zip" -d "$DB_DIR/taxdump"
		rm -f "$DB_DIR/taxdump/taxdmp.zip"
	fi

	if [ "$PRESET" != "skip" ]; then
		K2_URL=$(resolve_aws_k2_url "$PRESET")
		K2_FOLDER="k2_${PRESET}"
		echo "=== Staging Kraken2 index ($PRESET) from $K2_URL -> $DB_DIR/$K2_FOLDER ==="
		mkdir -p "$DB_DIR/$K2_FOLDER"
		if [ ! -f "$DB_DIR/$K2_FOLDER/hash.k2d" ]; then
			curl -fSL --retry 8 -C - -o "$DB_DIR/${K2_FOLDER}.tar.gz" "$K2_URL"
			if command -v pigz >/dev/null 2>&1; then
				pigz -dc -p "$THREADS" "$DB_DIR/${K2_FOLDER}.tar.gz" | tar -xf - -C "$DB_DIR/$K2_FOLDER"
			else
				tar -xzf "$DB_DIR/${K2_FOLDER}.tar.gz" -C "$DB_DIR/$K2_FOLDER"
			fi
			rm -f "$DB_DIR/${K2_FOLDER}.tar.gz"
		fi
		[ ! -e "$DB_DIR/k2_pluspfp" ] && ln -s "$K2_FOLDER" "$DB_DIR/k2_pluspfp" || true
	fi
fi

if [[ "$MODE" == "blast" || "$MODE" == "both" ]]; then
	echo "=== Staging NCBI FCS / GenBank BLAST & VecScreen DBs in $DB_DIR ==="
	cd "$DB_DIR"
	if [ ! -f taxdb.btd ]; then
		curl -fSL --retry 5 -C - -o taxdb.tar.gz "https://ftp.ncbi.nlm.nih.gov/blast/db/taxdb.tar.gz"
		tar -xzf taxdb.tar.gz && rm -f taxdb.tar.gz
	fi
	if [ ! -f contam_in_euks.fa ]; then
		curl -fSL --retry 5 -C - -o contam_in_euks.fa.gz "https://ftp.ncbi.nlm.nih.gov/pub/kitts/contam_in_euks.fa.gz"
		pigz -df -p "$THREADS" contam_in_euks.fa.gz
		makeblastdb -in contam_in_euks.fa -dbtype nucl -out contam_in_euks.fa -title contam_in_euks.fa
	fi
	if [ ! -f contam_in_prok.fa ]; then
		curl -fSL --retry 5 -C - -o contam_in_prok.fa "https://ftp.ncbi.nlm.nih.gov/pub/kitts/contam_in_prok.fa"
		makeblastdb -in contam_in_prok.fa -dbtype nucl
	fi
	for ad in adaptors_for_screening_euks.fa adaptors_for_screening_proks.fa; do
		if [ ! -f "${ad}.nhr" ]; then
			curl -fSL --retry 5 -C - -o "$ad" "https://ftp.ncbi.nlm.nih.gov/pub/kitts/$ad"
			makeblastdb -in "$ad" -dbtype nucl -blastdb_version 4
		fi
	done
	if [ ! -f mito.ndb ] && [ ! -f mito.nhr ]; then
		curl -fSL --retry 5 -C - -o mito.tar.gz "https://ftp.ncbi.nlm.nih.gov/blast/db/mito.tar.gz"
		tar -xzf mito.tar.gz && rm -f mito.tar.gz
	fi
	if [ ! -f rrna ]; then
		curl -fSL --retry 5 -C - -o rrna.gz "https://ftp.ncbi.nlm.nih.gov/pub/kitts/rrna.gz"
		pigz -df -p "$THREADS" rrna.gz
		makeblastdb -in rrna -dbtype nucl -out rrna -title rrna
	fi
fi

echo "=== Database staging complete in $DB_DIR ==="
