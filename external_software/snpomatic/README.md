# SNP-o-matic 1.0 (ILRA v2.0 patched edition)

Upstream source: https://github.com/magnusmanske/snpomatic (GPL-3.0).

## Patches applied for ILRA v2.0
1. **Native `.fastq.gz` & `.fasta.gz` streaming (`zlib`)**: Replaced `fopen`/`fgets`/`feof` in `TChromosomeAlign.cpp` and `global_functions.cpp` with `gzopen`/`gzgets`/`gzeof` (`1 MiB` `gzbuffer`), allowing `findknownsnps` to read compressed `.fastq.gz` and uncompressed `.fastq` transparently without temporary disk decompression.
2. **64-bit alignment buffer indexing (`size_t`)**: Upgraded `TAlignmentOutput::align_size` and the `twotoone` macro (`snpomatic.h`, `TAlignmentOutput.cpp`) from 32-bit `uint` to 64-bit `size_t` with end-of-contig guard padding, eliminating the integer-overflow segmentation fault at `2^32 / 70 = 61,356,675 bp` (~60 Mbp chromosomes).
3. **>255 contigs support**: Widened `chromosome` parameter in `TChromosomalIndices::add_index` from `uchar` to `uint`.
