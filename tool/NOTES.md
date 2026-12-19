# HaploLoom

HaploLoom (`version 0.1.0`) is an original, pure C++20 local-haplotype assembly and PairHMM diploid small-variant caller with zero external bioinformatics or compression library dependencies.

## Algorithm

HaploLoom calls germline diploid SNPs, MNPs, and small indels in five stages:

1. **Indexed BGZF/BAM and FASTA loading with strict platform validation.**
   A standalone RFC 1951/1952 DEFLATE inflater decodes BGZF blocks directly via POSIX `pread` without linking `zlib` or `htslib`. The adjacent `.fai` index loads the first reference contig (uppercased and validated), and the adjacent `.bai` index restricts BAM scanning to virtual-offset chunks overlapping each genomic macro-chunk. `@RG` header lines are validated per the task contract: if every read group omits `PL` (or no `@RG` lines exist), Illumina is assumed; if any read group declares `PL`, every read group must declare `ILLUMINA` (case-insensitive), and partial, conflicting, or undeclared platforms (`PACBIO`, `ONT`, `SOLID`, etc.) exit non-zero. Unmapped (`0x4`), secondary (`0x100`), QC-fail (`0x200`), duplicate (`0x400`), supplementary (`0x800`), and `MAPQ=0` alignments are excluded. Local pileup memory is guarded deterministically by capping stored reads at 2,500 reads per 1 kb bin.

2. **Active-region detection with separate core and assembly windows.**
   Each fixed 100 kb macro-chunk is scanned over an expanded margin for base-quality-weighted SNP log-likelihood ratios (het/hom-alt vs hom-ref with a 0.01 error floor), insertion/deletion fractions, and soft-clip clusters (`>= 5 bp` clips with `BQ >= 15`). Active events are merged using tight core padding (`active_pad = 35 bp`, widening for larger observed indels/clips) so unlinked variants do not fuse into combinatorially intractable windows. Core intervals are extended through overlapping homopolymers and period 1--4 tandem repeats and split at quiet non-repeat positions if longer than `340 bp`. Separate assembly flanks (`55 bp`, repeat-extended) are added around each core solely for graph anchoring and PairHMM alignment.

3. **Hybrid local haplotype reconstruction and canonical decomposition.**
   Dark-cycle Illumina burst reads (`>= 6` low-quality mismatches with `BQ <= 15` making up `>= 75%` of total mismatches) are filtered out. Candidate haplotypes (always keeping the reference at index 0) are assembled from three complementary sources:
   - Multi-k local De Bruijn graph assembly (`k = 19, 31, 45, 55`) incorporating high-quality read bases and breakpoint soft-clips, with dynamic error-edge pruning, non-repetitive dangling-head/tail stitching to recover larger indels, cycle-safe best-first path search, and length capping based on observed clips.
   - CIGAR-derived single-allele candidates, co-occurring phased allele sets observed on the same read, a local-coverage hom-alt backbone (`>= 3` reads and `>= 65%` local coverage) combined with each non-overlapping candidate allele, and backbone-minus-one haplotypes to preserve matched backgrounds for nearby heterozygous and homozygous variants.
   - Exact spanning-read haplotype clustering (`>= 2` identical spanning observations) to capture compound heterozygous tandem-repeat alleles.
   Each unique haplotype is aligned back to the active-region reference using common prefix/suffix trimming followed by Gotoh affine-gap global DP (`+2/-4/-6/-1`) and normalized to parsimonious left-aligned atomic alleles (Tan et al. 2015).

4. **Repeat-normalized banded forward PairHMM.**
   For each candidate haplotype, homopolymer runs and dinucleotide STR tracts are detected; for effective repeat length `rlen >= 4`, per-position gap-open probabilities are set to `p_tract(rlen) / rlen` (with total tract slippage Phred declining from `Q30` at `rlen = 4` by `0.7/bp` down to a `Q17` floor), compensating for the forward algorithm summing over all `rlen` equivalent gap placements. Outside repeats, gap-open Phred is `Q42` and gap-extend Phred is `Q10`. Base qualities are clamped to `[6, 37]`. Read-to-haplotype log-likelihoods use an exact ungapped substring-match fast path (via precomputed prefix sums of `log(m2m)`) when applicable, and otherwise a branchless rolling-buffer banded linear-space `double` forward DP with 11-mer anchor shift estimation, dynamic row rescaling (preventing underflow), unbanded fallback if a band misses, and a fixed `1 / ref_hap_len` start prior (preventing insertion-length bias). Per-read likelihood swings are floored by mapping quality and an outlier mixture (`1e-4`).

5. **Per-site haplotype-marginalized Bayesian diploid genotyping and filtering.**
   Discriminative reads (tie-split votes where `best - worst >= 0.25` nats) identify supported atomic events, which are grouped by strict span overlap or shared anchor position into genomic loci (keeping the reference plus up to 6 alt alleles per locus). For each locus and covering fragment (including indel-spanning soft-clipped fragments with `>= 0.15` nats allele separation), allele likelihoods are marginalized as `LL_site(r, a) = max_{h carrying a} LL(r, h)`. Overlapping paired-end mates sharing `qname` hash are deduplicated per locus by keeping the single mate with stronger allele discrimination rather than stitching sequences across repeats. Exact diploid genotype posteriors are computed across all allele pairs using human heterozygosity/indel priors (`-3.0` het SNP, `-3.3` hom SNP, `-3.9` het indel, `-4.2` hom indel, `-0.05/bp` length penalty, `+0.6` multi-allelic adjustment). The MAP non-ref genotype is normalized (handling bi-allelic and multi-allelic `1/2` sites), assigned Phred `QUAL`, `GQ`, informative `AD`, `DP`, RMS `MQ`, Fisher's exact strand bias (`FS`), Strand Odds Ratio (`SOR`), and read-edge fraction (`EF`), and filtered (`LowQual` at `QUAL < 20`, `LowDP`, `LowMQ` including alt-vs-ref paralog mismapping check, `LowAlt`, `LowAB`, `StrandBias`, `ReadEdge`).

Determinism: fixed 100 kb macro-chunk boundaries (independent of thread count), unique active-region core ownership by midpoint, deterministic sorting and tie-breaking throughout, and no RNG usage produce bit-for-bit identical VCF output across runs and thread counts.

## Workflow

- **Inputs**: `<reads.bam>` (coordinate-sorted, with adjacent `.bai`), `<ref.fa>` (with adjacent `.fai`), `<out.vcf>`, `<threads>` (`1..256`).
- **Build entrypoint**: `build.sh` compiles all C++20 source files with `-O3 -DNDEBUG -Wall -Wextra -Wpedantic -pthread` (4-way parallel object compilation with cleanup trap) into `bin/haploloom`.
- **Run entrypoint**: `run.sh` invokes `bin/haploloom <reads.bam> <ref.fa> <out.vcf> <threads>`.
- **Source files**:
  - `src/main.cpp`: CLI parsing and top-level error handling.
  - `src/types.hpp`: data structures and platform configuration defaults (`CallerConfig`).
  - `src/bgzf.hpp`, `src/bgzf.cpp`: pure C++20 RFC 1951/1952 DEFLATE inflater and thread-safe `pread` BGZF cursor.
  - `src/fasta.hpp`, `src/fasta.cpp`: `.fai`-indexed single-contig FASTA loader.
  - `src/bam.hpp`, `src/bam.cpp`: BAM header parser, strict `@RG PL` validation, `.bai` chunk query engine, BAM1 decoder, and per-kb pileup cap.
  - `src/active_region.hpp`, `src/active_region.cpp`: homopolymer helper and core/flank active-region detection.
  - `src/assembler.hpp`, `src/assembler.cpp`: region fragment slicing, dark-cycle read filter, multi-k DBG assembler with dangling-branch stitching, CIGAR/backbone/spanning candidate injection, Gotoh alignment, and allele normalization.
  - `src/pairhmm.hpp`, `src/pairhmm.cpp`: repeat-normalized haplotype HMM builder, exact-match fast path, reusable `PairHmmWorkspace`, and branchless banded forward PairHMM.
  - `src/genotyper.hpp`, `src/genotyper.cpp`: per-site haplotype-marginalized diploid genotyping, mate deduplication, multi-allelic normalization, annotations, and filters.
  - `src/caller.hpp`, `src/caller.cpp`: multithreaded macro-chunk scheduler, deterministic merge/dedup, and streaming plain VCF 4.2 writer.
- **Output**: plain UTF-8 VCF 4.2 with one sample column (`@RG SM` if unique and VCF-safe, else `SAMPLE`), `##fileformat=VCFv4.2`, contig header, declared `FILTER`/`INFO`/`FORMAT` fields, `FORMAT` starting with `GT`, and records on the supplied contig in nondecreasing position order.
- **Metadata**: `tool.json` declares `HaploLoom` version `0.1.0` with a single profile: `{"device": "cpu", "sequence_type": "dna", "read_technologies": ["illumina"]}`.

## References

- Pevzner, P. A., Tang, H., & Waterman, M. S. (2001). An Eulerian path approach to DNA fragment assembly. *PNAS*, 98(17), 9748--9753.
- Durbin, R., Eddy, S. R., Krogh, A., & Mitchison, G. (1998). *Biological Sequence Analysis: Probabilistic Models of Proteins and Nucleic Acids*. Cambridge University Press.
- Gotoh, O. (1982). An improved algorithm for matching biological sequences. *Journal of Molecular Biology*, 162(3), 705--708.
- Poplin, R., Ruano-Rubio, V., DePristo, M. A., et al. (2018). Scaling accurate genetic variant discovery to tens of thousands of samples. *bioRxiv* 201178.
- Garrison, E., & Marth, G. (2012). Haplotype-based variant detection from short-read sequencing. *arXiv:1207.3907*.
- Tan, A., Abecasis, G. R., & Kang, H. M. (2015). Unified representation of genetic variants. *Bioinformatics*, 31(13), 2202--2204.
- Li, H., Handsaker, B., Wysoker, A., et al. (2009). The Sequence Alignment/Map format and SAMtools. *Bioinformatics*, 25(16), 2078--2079.
- Deutsch, P. (1996). DEFLATE Compressed Data Format Specification version 1.3 (RFC 1951) and GZIP file format specification version 4.3 (RFC 1952).

## Development results

All development measurements below used only the supplied read-only Illumina development dataset `../dev/mini/` (`chr20:10,000,000-11,000,000`, 261,762 alignments, 64.4 Mb `chr20` reference, 1,588 truth variants inside `confident.bed`: 1,354 SNPs and 234 indels), scored with `../score.py` (`hap.py --engine=vcfeval`). Build and evaluation ran in a separate copy (`tmp_build/`) outside `variantcaller/`.

### Fresh build and evaluation commands

```bash
rm -rf tmp_build && cp -r variantcaller tmp_build && time bash tmp_build/build.sh
timeout 120 /opt/nbb-agent-env/bin/python tmp_eval/eval_mini.py tmp_build/run.sh 8 tmp_eval/run_v6
```

### Iteration summary on `../dev/mini/` (8 CPU threads)

| Version | Key change | Primary F1 | SNP F1 (P / R / FP / GT) | Indel F1 (P / R / FP / GT) | Wall (s) |
| --- | --- | ---: | --- | --- | ---: |
| v1 | Initial DBG + PairHMM + joint `(h1, h2)` projection (800 bp max active region) | 0.9542 | 0.9703 (0.9776 / 0.9631 / 30 / 29) | 0.9381 (0.9536 / 0.9231 / 11 / 11) | 3.78 |
| v2 | Tight core/flank active regions + per-site haplotype-marginalized genotyping | 0.9880 | 0.9971 (0.9956 / 0.9985 / 6 / 2) | 0.9789 (0.9835 / 0.9744 / 4 / 4) | 3.19 |
| v3 | Per-locus mate dedup (no repeat-crossing stitch), repeat-normalized PairHMM, burst-read & `QUAL`/`SOR`/`MQ` filters | 0.9945 | 0.9974 (0.9985 / 0.9963 / 2 / 1) | 0.9915 (0.9959 / 0.9872 / 1 / 1) | 3.25 |
| v4 | Tie-split discriminative alt voting, non-repetitive dangling probes, relaxed high-QUAL `StrandBias` | 0.9957 | 0.9978 (0.9978 / 0.9978 / 3 / 1) | 0.9937 (0.9959 / 0.9915 / 1 / 1) | 3.04 |
| v5 | Local-coverage hom-alt backbone + backbone-minus-one, observed-clip DBG length cap, reusable `PairHmmWorkspace`, 100 kb chunks | 0.9989 | 0.9978 (0.9978 / 0.9978 / 3 / 1) | 1.0000 (1.0000 / 1.0000 / 0 / 0) | 3.03 |
| v6 (final) | Branchless rolling-buffer PairHMM inner loop, tighter anchored band, exact ungapped substring fast path, strict `ILLUMINA` PL check, 2,500 reads/kb cap | 0.9989 | 0.9978 (0.9978 / 0.9978 / 3 / 1) | 1.0000 (1.0000 / 1.0000 / 0 / 0) | 1.85 |

Final v6 `../dev/mini/` exact metrics (8 threads): `f1=0.998894`, `snp_f1=0.997788` (1,351/1,354 truth TP, 1,355 query TP, 3 query FP, 1 `FP.gt`), `indel_f1=1.000000` (234/234 truth TP, 244 query TP, 0 query FP, 0 `FP.gt`), pooled `precision=0.998127`, `recall=0.998111`, `gt_err_rate=0.000631`, 1,785 total records (1,770 `PASS`), `wall_s=1.8546`, fresh build time `10.24s` real.

### Thread scaling, memory, and determinism on `../dev/mini/` (v6)

Command: looped `tmp_build/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa tmp_eval/v6_t$t.vcf $t` for `t in 1 2 4 8`, recording `resource.getrusage(RUSAGE_CHILDREN).ru_maxrss`, and verified `sha256sum`.

| Threads | Wall time (s) | Peak RSS (MiB) | SHA-256 prefix |
| ---: | ---: | ---: | --- |
| 1 | 7.8339 | 84.2 | `46987b42383b7146...` |
| 2 | 4.5458 | 100.1 | `46987b42383b7146...` |
| 4 | 2.8545 | 129.4 | `46987b42383b7146...` |
| 8 | 1.8565 | 183.6 | `46987b42383b7146...` |

All four thread counts produced bit-for-bit identical VCF output (`46987b42383b71463a1f50af95c9c2f38a9382e96d15961b854d744f9c865c4a`).

### Subsampled coverage sweep on `../dev/mini/` (v6, 8 threads)

Command: `timeout 240 /opt/nbb-agent-env/bin/python tmp_eval/test_depths.py` (subsampling `../dev/mini/reads.bam` with `samtools view -s` at fractions `0.29`, `0.43`, `0.57`, `0.71` for approximately 10x, 15x, 20x, 25x non-duplicate depth, scored via `../score.py`).

| Approx depth | Wall (s) | Primary F1 | SNP F1 (P / R / FP / GT) | Indel F1 (P / R / FP / GT) |
| --- | ---: | ---: | --- | --- |
| 10x | 0.878 | 0.9046 | 0.9566 (0.9882 / 0.9269 / 15 / 15) | 0.8526 (0.9310 / 0.7863 / 14 / 14) |
| 15x | 1.089 | 0.9600 | 0.9885 (0.9933 / 0.9838 / 9 / 8) | 0.9315 (0.9732 / 0.8932 / 6 / 6) |
| 20x | 1.329 | 0.9840 | 0.9982 (0.9985 / 0.9978 / 2 / 1) | 0.9698 (0.9872 / 0.9530 / 3 / 3) |
| 25x | 1.437 | 0.9962 | 0.9967 (0.9985 / 0.9948 / 2 / 1) | 0.9957 (1.0000 / 0.9915 / 0 / 0) |

Contract tests (`timeout 120 /opt/nbb-agent-env/bin/python tmp_eval/test_contract.py`) passed all 13 checks: no `@RG`, `@RG` omitting `PL`, multiple `@RG` omitting `PL`, lowercase and mixed-case `PL:ILLUMINA`, rejection of partial `PL`, rejection of conflicting `PL`, rejection of `SOLID`, `PACBIO`, and `ONT`, `=` CIGAR with missing `QUAL`, contig-length mismatch rejection, and lowercase reference FASTA.

### Unmeasured quantities

- **Real whole-chromosome and whole-genome Illumina runtime/accuracy**: not measured because only the 1 Mb `../dev/mini/` Illumina region was supplied. Extrapolated CPU time scales roughly linearly with active-region count, and memory stays bounded per chunk by the 2,500 reads/kb cap plus contig sequence size (~1 byte/bp).
- **Other Illumina samples, instruments, PCR-free vs PCR+ protocols, and aligners**: not measured because only one Illumina NovaSeq development dataset (`../dev/mini/`) was supplied.
- **PacBio HiFi and Oxford Nanopore real-data accuracy and runtime**: not measured because no real HiFi or ONT development datasets were supplied; `tool.json` therefore declares only `illumina` and `src/bam.cpp` rejects `PACBIO` and `ONT`.
- **GPU execution**: not measured; no GPU is allocated and HaploLoom is CPU-only.
- **Indels larger than ~50 bp and structural variants**: not measured on real data.

## Limits

- Supports CPU DNA Illumina inputs only (`read_technologies: ["illumina"]`). BAM files declaring `PACBIO`, `ONT`, or any other non-Illumina `PL`, or mixing/partially omitting `PL` across read groups, are rejected.
- Targets small germline diploid variants (SNPs, MNPs, and short indels up to ~50--80 bp); somatic mosaic calling, non-diploid ploidy, and large structural variants are out of scope.
- Residual Illumina error modes observed on `../dev/mini/` include 2-color poly-G/C single-strand substitution artifacts with weak strand odds ratios and occasional `0/1` vs `1/1` ambiguity in segmental duplications carrying multiple high-quality reference-like reads.
- Variant sites remain unphased (no `PS` phase-block output) because per-site allele-likelihood marginalization is used to prevent unlinked homozygous variants from splitting across diploid haplotype slots.
- Extremely deep pileups (> 2,500 reads per 1 kb bin) are capped deterministically during BAM loading, and active regions exceeding 120 fragments are strided deterministically to bound runtime and memory.
- Requires coordinate-sorted BGZF-compressed BAM with an adjacent `.bai` index (`.bam.bai` or `.bai`) and an uncompressed FASTA with an adjacent `.fai` index; non-BGZF gzip streams and CRAM files are not supported.
- Output VCF records are validated to match the first contig in the supplied FASTA; multi-contig simultaneous calling is not performed.
