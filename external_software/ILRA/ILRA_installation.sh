#!/bin/bash
# ILRA v2.0 Single-Environment Conda Fallback Installer
# Note: Apptainer (apptainer build ILRA.sif external_software/installation/ILRA.def) is the primary recommended deployment.

set -e
EXTERNAL_SOFTWARE_DIR=$(dirname "$( cd "$( dirname "${BASH_SOURCE[0]}" )" &> /dev/null && pwd )")
ILRA_ROOT=$(dirname "$EXTERNAL_SOFTWARE_DIR")
ENV_PREFIX="$EXTERNAL_SOFTWARE_DIR/ILRA/ILRA_env"
BWA3_PREFIX="$EXTERNAL_SOFTWARE_DIR/ILRA/ILRA_env_bwamem3"

echo -e "\n=== ILRA v2.0 Single-Environment Conda Fallback Installer ==="
echo -e "Target prefix: $ENV_PREFIX\n"

if command -v micromamba >/dev/null 2>&1; then
	CONDA_CMD="micromamba"
elif command -v mamba >/dev/null 2>&1; then
	CONDA_CMD="mamba"
elif command -v conda >/dev/null 2>&1; then
	CONDA_CMD="conda"
else
	echo "ERROR: None of 'micromamba', 'mamba', or 'conda' was found in PATH. Please install Miniforge/Mamba or use Apptainer (ILRA.def)." >&2
	exit 1
fi

echo "1. Creating unified ILRA_env from external_software/ILRA/ILRA_env.yml..."
if [ "$CONDA_CMD" = "micromamba" ]; then
	micromamba create -y -p "$ENV_PREFIX" -f "$EXTERNAL_SOFTWARE_DIR/ILRA/ILRA_env.yml"
	micromamba create -y -p "$BWA3_PREFIX" -c conda-forge -c bioconda \
		"bwa-mem3>=0.18.0" "samtools>=1.25" "bcftools>=1.25" "htslib>=1.25" "blast>=2.17.0"
	micromamba clean --all --yes || true
else
	"$CONDA_CMD" env create -y --prefix "$ENV_PREFIX" --file "$EXTERNAL_SOFTWARE_DIR/ILRA/ILRA_env.yml"
	"$CONDA_CMD" create -y --prefix "$BWA3_PREFIX" -c conda-forge -c bioconda \
		"bwa-mem3>=0.18.0" "samtools>=1.25" "bcftools>=1.25" "htslib>=1.25" "blast>=2.17.0"
	"$CONDA_CMD" clean -afyq || true
fi
for _ub in bwa-mem3 samtools bcftools bgzip tabix htsfile \
	blastn makeblastdb tblastx tblastn blastp blastx blastdbcmd \
	rpsblast rpstblastn makeprofiledb windowmasker dustmasker segmasker convert2blastmask blast_formatter; do
	[ -e "$BWA3_PREFIX/bin/$_ub" ] && ln -sf "$BWA3_PREFIX/bin/$_ub" "$ENV_PREFIX/bin/$_ub"
done

export PATH="$ENV_PREFIX/bin:$PATH"
export PYTHONNOUSERSITE=1
export R_LIBS_USER="-"

echo "2. Installing Python igv-reports and lightweight headless blobtoolkit into ILRA_env..."
"$ENV_PREFIX/bin/pip" install --no-cache-dir "setuptools<81" "igv-reports>=1.16.0" "blobtk>=0.5" \
	docopt fastjsonschema psutil tolkein tqdm ujson
"$ENV_PREFIX/bin/pip" install --no-cache-dir --no-deps "blobtoolkit>=4.3.0"
"$ENV_PREFIX/bin/python3" - <<'IGV_OFFLINE' || true
import glob, os, re, subprocess, igv_reports
tdir = os.path.join(os.path.dirname(igv_reports.__file__), "templates")
cache = {}
def fetch(u):
    if u not in cache:
        cache[u] = subprocess.check_output(["curl", "-fsSL", "--retry", "3", u], text=True)
    return cache[u]
for tf in glob.glob(os.path.join(tdir, "*.html")):
    with open(tf, "r", encoding="utf-8") as fh:
        lines = fh.readlines()
    out, changed = [], False
    for ln in lines:
        m_js = re.search(r'<script[^>]+src="(https://[^"]+\.js)"[^>]*>\s*</script>', ln)
        m_css = re.search(r'<link[^>]+href="(https://[^"]+\.css)"[^>]*/?>', ln)
        if m_js:
            out.append("<script>\n" + fetch(m_js.group(1)) + "\n</script>\n")
            changed = True
        elif m_css:
            out.append("<style>\n" + fetch(m_css.group(1)) + "\n</style>\n")
            changed = True
        else:
            out.append(ln)
    if changed:
        with open(tf, "w", encoding="utf-8") as fh:
            fh.writelines(out)
IGV_OFFLINE

for ep in $(find "$ENV_PREFIX" -name "external_progs.py"); do
	sed -i 's/Canu/[Cc]anu/g' "$ep" || true
	sed -i "s/'nucmer': '3.1'/'nucmer': '0.0'/g" "$ep" || true
done
if [ -f "$ENV_PREFIX/bin/promer" ]; then
	sed -i "s|@BIN_DIR|$ENV_PREFIX/bin|g; s|@LIBEXEC_DIR|$ENV_PREFIX/libexec/mummer|g; s|@LIB_DIR|$ENV_PREFIX/lib/mummer|g" "$ENV_PREFIX/bin/promer"
fi

# Index Tapestry SQLite alignments table (~3000x faster find_neighbours) & fix QUAST --ref-bam --no-sv .sam bypass
"$ENV_PREFIX/bin/python3" - "$ENV_PREFIX" <<'PY_PATCHES'
import glob, os, sys
prefix = sys.argv[1]
for ap in glob.glob(os.path.join(prefix, "lib", "python*", "site-packages", "tapestry", "alignments.py")):
    with open(ap, "r", encoding="utf-8") as fh:
        txt = fh.read()
    if "Column('id', Integer)," in txt:
        txt = txt.replace("Column('id', Integer),", "Column('id', Integer, index=True),")
        txt = txt.replace("Column('query', String),", "Column('query', String, index=True),")
        txt = txt.replace("Column('contig', String, ForeignKey('contigs.name')),", "Column('contig', String, ForeignKey('contigs.name'), index=True),")
        with open(ap, "w", encoding="utf-8") as fh:
            fh.write(txt)
for rp in glob.glob(os.path.join(prefix, "lib", "python*", "site-packages", "quast_libs", "reads_analyzer.py")):
    with open(rp, "r", encoding="utf-8") as fh:
        txt = fh.read()
    old_sv = "        if qconfig.no_sv:\n            logger.info('  Will not search Structural Variations (--fast or --no-sv is specified)')\n            bed_fpath = None"
    new_sv = old_sv + "\n            required_files = [f for f in required_files if f and not f.endswith('.bed')]"
    if old_sv in txt and "not f.endswith('.bed')" not in txt:
        txt = txt.replace(old_sv, new_sv, 1)
    old_cov = "            cov_fpath = None\n            physical_cov_fpath = None"
    new_cov = old_cov + "\n            required_files = [f for f in required_files if f and not f.endswith('.cov')]"
    if old_cov in txt and "not f.endswith('.cov')" not in txt:
        txt = txt.replace(old_cov, new_cov, 1)
    old_sview = "            sort_bam(bam_mapped_fpath, bam_sorted_fpath, err_fpath, logger)\n        sambamba_view(bam_sorted_fpath, sam_sorted_fpath, qconfig.max_threads, err_fpath, logger)"
    new_sview = "            sort_bam(bam_mapped_fpath, bam_sorted_fpath, err_fpath, logger)\n        if not qconfig.no_sv:\n            sambamba_view(bam_sorted_fpath, sam_sorted_fpath, qconfig.max_threads, err_fpath, logger)"
    if old_sview in txt:
        txt = txt.replace(old_sview, new_sview, 1)
    old_chk = "    if correct_chr_names and (not required_files or all(isfile(fpath) for fpath in required_files)):"
    new_chk = "    if correct_chr_names and (not required_files or all(isfile(fpath) for fpath in required_files) or (is_non_empty_file(bam_fpath) and sam_fpath not in required_files)):"
    if old_chk in txt:
        txt = txt.replace(old_chk, new_chk, 1)
    import py_compile, re
    fast_cov_fn = """def proceed_cov_file(raw_cov_fpath, cov_fpath, correct_chr_names):
    rem_cnt = defaultdict(int)
    rem_sum = defaultdict(int)
    used_chromosomes = dict()
    chr_index = 0
    cf = COVERAGE_FACTOR
    nl = chr(10)
    with open(raw_cov_fpath, 'r') as in_coverage:
        with open(cov_fpath, 'w') as out_coverage:
            for line in in_coverage:
                fs = line.split()
                name = fs[0]
                depth = int(float(fs[-1]))
                cid = used_chromosomes.get(name)
                if cid is None:
                    chr_index += 1
                    cid = str(chr_index)
                    used_chromosomes[name] = cid
                    correct_name = correct_chr_names[name] if correct_chr_names else name
                    out_coverage.write('#' + correct_name + ' ' + cid + nl)
                span = (int(fs[2]) - int(fs[1])) if len(fs) > 3 else 1
                if span <= 0:
                    continue
                rc = rem_cnt[name]
                if rc:
                    need = cf - rc
                    if span < need:
                        rem_cnt[name] = rc + span
                        rem_sum[name] += span * depth
                        continue
                    out_coverage.write(cid + ' ' + str((rem_sum[name] + need * depth) // cf) + nl)
                    span -= need
                    rem_cnt[name] = 0
                    rem_sum[name] = 0
                n_full = span // cf
                if n_full:
                    out_coverage.write((cid + ' ' + str(depth) + nl) * n_full)
                leftover = span - n_full * cf
                if leftover:
                    rem_cnt[name] = leftover
                    rem_sum[name] = leftover * depth
            if not qconfig.debug:
                os.remove(raw_cov_fpath)"""
    if "rem_cnt = defaultdict(int)" not in txt:
        txt, n_sub = re.subn(
            r"def proceed_cov_file\(raw_cov_fpath, cov_fpath, correct_chr_names\):.*?(?=\n\ndef get_max_min_is)",
            lambda _m: fast_cov_fn,
            txt,
            count=1,
            flags=re.S,
        )
        assert n_sub == 1, "Failed to patch proceed_cov_file in reads_analyzer.py"
    with open(rp, "w", encoding="utf-8") as fh:
        fh.write(txt)
    py_compile.compile(rp, doraise=True)
for ap in glob.glob(os.path.join(prefix, "lib", "python*", "site-packages", "tapestry", "alignments.py")):
    py_compile.compile(ap, doraise=True)
PY_PATCHES

echo "3. Building patched 64-bit zlib + OpenMP SNP-o-matic (findknownsnps)..."
make -C "$EXTERNAL_SOFTWARE_DIR/snpomatic" clean
make -C "$EXTERNAL_SOFTWARE_DIR/snpomatic" \
	CXX="${CXX:-$ENV_PREFIX/bin/x86_64-conda-linux-gnu-g++}" \
	CXXFLAGS="-O3 -fopenmp" \
	CPPFLAGS="-I$ENV_PREFIX/include" \
	LDFLAGS="-fopenmp -L$ENV_PREFIX/lib -Wl,-rpath,$ENV_PREFIX/lib" \
	findknownsnps
cp -f "$EXTERNAL_SOFTWARE_DIR/snpomatic/findknownsnps" "$EXTERNAL_SOFTWARE_DIR/iCORN2/findknownsnps"
cp -f "$EXTERNAL_SOFTWARE_DIR/snpomatic/findknownsnps" "$ENV_PREFIX/bin/findknownsnps"
make -C "$EXTERNAL_SOFTWARE_DIR/snpomatic" clean

echo "4. Installing assembly-stats graphical Perl helpers & NGenomeSyn..."
cd "$ENV_PREFIX/bin"
curl -fsSL --retry 5 https://github.com/rjchallis/assembly-stats/archive/refs/tags/17.02.tar.gz -o asm2stats.tar.gz
tar -xzf asm2stats.tar.gz && rm -f asm2stats.tar.gz
sed -i 's,/usr/bin/perl -w,/usr/bin/env perl,g' assembly-stats-17.02/pl/asm2stats.*
chmod +x assembly-stats-17.02/pl/asm2stats.*
ln -sf assembly-stats-17.02/pl/asm2stats.* .

curl -fsSL --retry 5 https://github.com/hewm2008/NGenomeSyn/archive/v1.41.tar.gz -o ngsyn.tar.gz
tar -xzf ngsyn.tar.gz && rm -f ngsyn.tar.gz
sed -i 's,/usr/bin/perl -w,/usr/bin/env perl,g' NGenomeSyn-1.41/bin/* || true
chmod -R +x NGenomeSyn-1.41/bin/*
ln -sf NGenomeSyn-1.41/bin/GetTwoGenomeSyn.pl .
ln -sf NGenomeSyn-1.41/bin/NGenomeSyn .

echo "5. Configuring iCORN2 links & minimal isolated JRE 7 runtime (Pilon/Artemis share ILRA_env OpenJDK)..."
cd "$EXTERNAL_SOFTWARE_DIR/iCORN2"
ln -sf "$ENV_PREFIX/bin/fasta-splitter" fasta-splitter

if [ ! -x "$EXTERNAL_SOFTWARE_DIR/iCORN2/jdk1.7.0_80/bin/java" ]; then
	mkdir -p "$EXTERNAL_SOFTWARE_DIR/iCORN2/.jdk7_tmp" "$EXTERNAL_SOFTWARE_DIR/iCORN2/jdk1.7.0_80"
	curl -fsSL --retry 5 https://repo.huaweicloud.com/java/jdk/7u80-b15/jdk-7u80-linux-x64.tar.gz -o jdk7.tar.gz
	tar -xzf jdk7.tar.gz -C "$EXTERNAL_SOFTWARE_DIR/iCORN2/.jdk7_tmp" --strip-components=1 && rm -f jdk7.tar.gz
	mv "$EXTERNAL_SOFTWARE_DIR/iCORN2/.jdk7_tmp/jre/"* "$EXTERNAL_SOFTWARE_DIR/iCORN2/jdk1.7.0_80/"
	rm -rf "$EXTERNAL_SOFTWARE_DIR/iCORN2/.jdk7_tmp" "$EXTERNAL_SOFTWARE_DIR/iCORN2/jdk1.7.0_80/plugin"
	chmod +x "$EXTERNAL_SOFTWARE_DIR/iCORN2/jdk1.7.0_80/bin/"*
fi

chmod +x "$ILRA_ROOT/ILRA.sh" "$ILRA_ROOT/bin/"* "$ILRA_ROOT/scripts/"* \
	"$EXTERNAL_SOFTWARE_DIR/gtool.py" "$EXTERNAL_SOFTWARE_DIR/vecscreen" "$EXTERNAL_SOFTWARE_DIR/VSlistTo1HitPerLine.sh" \
	"$EXTERNAL_SOFTWARE_DIR/ABACAS2/"*.sh "$EXTERNAL_SOFTWARE_DIR/ABACAS2/"*.pl \
	"$EXTERNAL_SOFTWARE_DIR/iCORN2/"*.sh "$EXTERNAL_SOFTWARE_DIR/iCORN2/"*.pl

echo -e "\n=== ILRA v2.0 Single-Env Conda Installation Complete ==="
echo -e "Activate with: source $EXTERNAL_SOFTWARE_DIR/ILRA/path_to_source\n"
