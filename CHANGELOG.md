# Changelog

All notable changes to PlainMap will be documented here.

## v0.3.1 - 2026-12-17

### Added

- Added opt-in `--run-odam` to profile transversion mismatches on the final BAM with the external ODam executable. `--odam` selects the executable, and `--odam-max-reads` controls the random read cap. Results are checkpointed separately from mapping, and PDF output is produced when `Rscript` is available.

### Changed

- Chunked runs now map fastp output chunks directly instead of pooling and re-splitting trimmed reads. Adapters are inferred once per input unit when possible and reused across its chunks. Unchunked mapping retains the existing pooled workflow.

## v0.3.0 - 2026-11-09

### Added

- Added opt-in `--run-adaptclean` for residual adapter cleanup of true single-end reads after fastp, with `--adaptclean CMD` for the external executable. Each processed chunk records its cycle length, adapter prefix, shortened-read count, and post-cleanup minimum-length removals in `SAMPLE.adaptclean.tsv`. Paired-end and merged reads are unchanged.
- AdaptClean now infers one cycle length per original SE FASTQ from the longest supported raw read length, so pre-trimmed variable-length reads and pre-fastp chunking work together. If the maximum is insufficiently supported, it warns and skips AdaptClean for that file without skipping fastp.

### Fixed

- Resuming after an interruption during fastp preprocessing now rebuilds the complete pre-fastp chunk set before restarting preprocessing. Previously, delete-as-you-go could leave only unprocessed chunks, causing a resumed run to silently omit reads from chunks already trimmed before the interruption.

## v0.2.2 - 2026-11-01

### Added

- Added `--gap-opens INT` to control `bwa aln -o` in `ancient-fast` and `ancient-all` modes. The selected value is validated and recorded in logs and run configuration.

### Changed

- Ancient-mode mapping now explicitly uses `bwa aln -o 2` by default. Use `--gap-opens 1` to reproduce the implicit BWA default used by PlainMap v0.1.0-v0.2.1.

## v0.2.1 - 2026-10-07

### Added

- Added `--dedup-method hybrid|samtools`. The default `hybrid` policy retains v0.2.0 behavior, while `samtools` reproduces the combined-BAM duplicate-removal sequence used by v0.1.0.
- Recorded the selected duplicate-removal policy in run configuration, logs, and summary statistics.
- Added regression coverage for both duplicate-removal policies in all mapping modes and for resume rejection when the policy changes.

### Changed

- DeDup is required only for `--dedup-method hybrid`; samtools-only runs no longer require DeDup to be installed.

## v0.2.0 - 2026-09-24

### Added

- mapDamage is now automatically parallelized by splitting the final BAM by whole contig when `--threads` > 1 and more than one contig has mapped reads, running independent mapDamage scans in parallel and merging the resulting tables before a final plotting pass. mapDamage's own code is never modified, and the merged count tables are numerically equivalent to a single-process run. Added `--mapdamage-serial` to force the original single-process behavior.
- Added DeDup as a required dependency and `--dedup CMD` as an executable-path override.
- Added separate PE and SE-like pre/post-deduplication fragment counts, duplicate counts, duplication rates, and method fields to summary statistics.
- Added persistent DeDup log, histogram, JSON, and stdout reports under `SAMPLE/dedup_reports/`.

### Changed

- Duplicate removal now uses DeDup with `--merged` for all SE-like alignments (merged, unpaired, and true SE) and samtools `fixmate + markdup` for unmerged PE alignments. These classes are deduplicated separately and recombined before downstream processing.
- Updated the integration tests to exercise a known SE duplicate with the real DeDup interface and verify class-specific statistics.

## v0.1.0 - 2026-07-07

Initial public release.

### Added

- Modern, ancient-fast, and ancient-all mapping modes.
- Header-based single-end and paired-end FASTQ classification.
- SRA-export paired-end handling for FASTQs with identical R1/R2 headers.
- Optional pilot subsampling before trimming.
- Optional pre-fastp and post-fastp chunking for large datasets.
- Restartable per-chunk mapping.
- Optional unmapped-read FASTQ export.
- Optional mapDamage integration.
- Fragment-aware summary statistics.
- Toy example dataset for smoke testing.
- Citation metadata and MIT license.

### Changed

- Renamed mapping modes to `ancient-fast` and `ancient-all`.
- Final BAM generation explicitly excludes unmapped reads while preserving optional unmapped FASTQ export behavior.

### Fixed

- Improved handling of SRA paired-end FASTQ files with matching read names across R1 and R2.
- Added retry logic around merged BAM validation.
- Added strict resume configuration tracking. PlainMap now refuses to reuse outputs or checkpoints if any effective parameter, input identity, script, or tool command has changed, and reports the differences.
- Added the exact duplicate-fragment count to summary statistics for reproducibility checks.
- Directed fastp HTML reports to the sample report directory instead of the launch directory.
- Added the reproducible manuscript evaluation manifest, commands, validation protocol, and reported results.
