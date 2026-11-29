# Changelog

All notable changes to **SeqMat** are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the project adheres to
[Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [1.6.0] — 2026-11-29

### Added
- **genes.db format 2** (`seqmat.genes_db`): zlib-compressed JSON per gene instead of pickle,
  conservation vectors as raw float32 in their own table, and `chrm`/`gene_start`/`gene_end`/`rev`
  columns with a position index. hg38 shrinks from 602 MB to 315 MB (converted losslessly), the
  locator index builds in 0.16 s instead of 2.1 s, and loading no longer unpickles downloaded data.
  Format-1 files remain readable; `convert_legacy()` rewrites one. A `meta` table records the
  format version and build details.
- **Hugging Face mirror**: prebuilt data is fetched from `nicolasalynn/shared-assets` (dataset,
  `seqmat/{organism}/`), falling back to the S3 bucket. New `seqmat.config.get_prebuilt_mirrors()`.
- **Checksums**: when a mirror publishes `manifest.json`, every download is verified against its sha256
  while it streams.
- **bgzipped FASTA**: when the mirror ships `{organism}.fa.gz` with `.fai` and `.gzi`, it is kept
  compressed (~0.9 GB instead of 3.1 GB for hg38) and read directly by pysam.
- `scripts/publish_prebuilt.py`: builds all of the above from Ensembl/UCSC and uploads it.
- `seqmat.seqmat.clear_fasta_cache()`.

### Fixed — results may change (please read)
- **Proteins stop at the first stop codon.** `generate_protein()` used to translate from the
  annotated start to the annotated stop no matter what, so a frameshift or nonsense mutation gave a
  full-length "protein" with internal `*`. It now translates the (mutated) mature mRNA from the start
  codon to the first in-frame stop: nonsense and frameshift mutations truncate, and a stop-loss reads
  on into the 3' UTR. Known limitation: selenoproteins (internal UGA = Sec) come out truncated.
- **Prebuilt data rebuilt from Ensembl release 116** (hg38 and mm39; previously 111/112). Release
  116 has about 2.6x more transcripts per gene than 111 (long-read annotation), so loops over all
  transcripts of a gene do proportionally more work. Conservation covers the transcripts that existed
  before; new isoforms have none.
- **Minus-strand sequences.** `reverse_complement()` reversed the stored reference without
  complementing it. Any indel applied to a minus-strand `SeqMat` then marked almost every base as a
  SNP (`mutated_positions`, `mut_type`), and `reference_seq` / `alignment()` were wrong. `complement()`
  and `reverse_complement()` now complement `ref` as well.
- **VCF-style insertions** (`(pos, "T", "TGG")`) were placed one base too far right. They now match the
  SeqMat form `(pos, "-", "GG")` (insert after `pos`).
- **Deletions are reference-checked** like SNPs (`permissive_ref=False` by default). A deletion whose `ref`
  did not match the sequence used to be applied silently. Validation happens before any write, so a failing
  batch leaves the sequence untouched.
- **Primary transcript.** The GTF parser kept only the last `tag` attribute per line, so the shipped hg38
  `genes.db` flags a primary transcript for only 869 of 20,073 protein-coding genes; `Gene.transcript()`
  fell back to the first protein-coding transcript ID (e.g. not MANE Select for BRCA1). The parser now keeps
  all tags, and `Gene.primary_transcript` falls back to `MANE_Select`, then `Ensembl_canonical` tags, which
  fixes existing `genes.db` files too.
- **TIS/TTS** were dropped when the CDS started exactly at an exon acceptor or ended exactly at a donor, so
  the transcript looked non-coding. The shipped hg38 `genes.db` has 1,044 protein-coding transcripts without
  TIS/TTS (some MANE Select, e.g. CSDE1), which is what this bug produces. Needs a `genes.db` rebuild.

### Fixed
- Mitochondrial and unplaced-scaffold transcripts read all-N sequence from UCSC FASTAs: Ensembl
  `MT` is UCSC `chrM`, and `GL000194.1` is `chr14_GL000194v1_random`. Both now resolve.
- Mitochondrial transcripts translate with the vertebrate mitochondrial code (UGA = Trp, AUA = Met,
  AGA/AGG = stop); all 13 hg38 MT proteins now have their UniProt lengths.
- Upgrading an existing install: a stale `prebuilt_data_base_url` in `config.json` (older versions
  saved the legacy S3 URL) no longer replaces the mirror list, and a bare 3xx from a mirror falls
  through to the next one. In `SEQMAT_DATA_DIR` mode, setup no longer refuses because the unused
  config file lists the organism.
- `seqmat setup --organism` accepts every supported organism (not only ones already present), and
  `--path` defaults to `SEQMAT_DATA_DIR` when it is set.
- `read_meta()` opens genes.db read-only instead of creating an empty file at a wrong path.
- Packaging: SPDX `license = "MIT"` (setuptools ≥ 77), absolute README links so the PyPI page renders.
- `protein_id` was always empty: Ensembl puts it on CDS rows, not the transcript row.
- `save_seqmat()` always failed (NumPy appended `.npz` to the temp file name); `read_seqmat()` now restores
  `predicted_splicing`.
- `mut_type` was `'snp'` for inserted bases and lost `'del'` for deleted ones after indel batches.
- `SeqMat == SeqMat` raised `ValueError`; `seq[np.int64(5)]` raised `TypeError`.
- `Transcript` no longer falls back to chromosome `"17"` when `chrm` is empty, and logs a warning when it
  substitutes an all-N pre-mRNA because the FASTA could not be read.
- `Gene.get` raises `DataUnavailableError` (not `GeneNotFoundError`) when `genes.db` is missing; corrupt
  databases raise instead of looking like "gene not found".
- `list_available_organisms()` / `seqmat organisms` / `seqmat summary` reported hg38 and mm39 as configured
  on a fresh install. New `seqmat.config.get_configured_organisms()`.
- `available_genes()` defaulted to `hg38` instead of the configured default organism.
- `seqmat test` complemented its test sequence in place before checking a mutation.
- Downloads go to a `.part` file first (an interrupted download no longer passes as complete under
  `--pickup`), have a 60 s timeout, and `.gz` suffixes are removed with `removesuffix`, not `rstrip`.
- `genes.db` and `gene_locations.npz` are written atomically; the sidecar is rebuilt when `genes.db` is newer
  and stores names without pickle.
- `from_fasta*` honour a caller-supplied `name` and handle reads truncated at contig ends.

### Changed (performance)
- FASTA handles are cached per (file, process, thread). Opening a bgzipped hg38 FASTA parses a ~1 MB
  block index, which dominated per-exon fetches.
- `SeqMat` records are 20 bytes per base instead of 27 (`mut_type` is `S3`, not `S10`); copies,
  reverse-complement and splicing move 26% less memory.
- Gene lookup by name uses the `genes.db` indexes: ~0.02 ms instead of ~47 ms per lookup on hg38.
- SNP-only batches on minus-strand sequences no longer reverse-complement the array twice (~3x faster).
- Indel batches insert all new bases with one `np.insert` (~2x faster for 50 indels on 50 kb).
- `reverse_complement` (one slab copy, ~1.5-2x) and `remove_regions` (one boolean index, ~12x on 1 Mb).
- GTF build drops unused feature rows before parsing attributes.

### Removed
- LMDB backend (`seqmat build-lmdb`, `build_lmdb`, `gene_lmdb_*` config keys, `[lmdb]` extra) and the
  per-gene `.pkl` fallback in `Gene.get`. `genes.db` is the only gene store.
- `seqmat.utils` re-export shim — import from `seqmat`, `seqmat.download`, `seqmat.gtf`,
  `seqmat.conservation`, `seqmat.data_setup` or `seqmat.discovery` instead.
  `test_installation` moved to `seqmat.cli`; `generate_random_sequence` dropped.
- `seqmat._io`, `split_fasta`, per-chromosome FASTA (`CHROM_SOURCE`) lookup,
  `write_location_index_from_rows`, `list_supported_organisms`, `get_directory_config`.
- `seqmat setup` no longer appends `SEQMAT_DATA_DIR` to your shell rc file.
- `requests` and `tqdm` dependencies (downloads use `urllib`).

## [1.5.1] — 2026-05-15

### Fixed
- Infinite loop in `SeqMat.apply_mutations` when a no-op SNP (`ref == alt`) was
  in the batch. The left-normalization loop spun indefinitely once both operands
  shrank to the `'-'` sentinel. The loop now bails cleanly and no-ops are dropped.
  Regression test added.

### Changed (performance)
- Vectorize the single-base SNP path in `apply_mutations`. One `np.searchsorted`
  across all positions, vectorized ref-check, single slice assignment for `nt`
  and `mut_type`. 1,000 SNPs on a 45 kb sequence drop from ~120 ms to ~0.5 ms
  while still recording the full mutation history.
- `_validate_mutation_batch` was O(N²). Replaced with an O(N) hash check on the
  pure-SNP fast path and an O(N log N) sweep-line on the general path.
- `mutated_positions` is now updated incrementally inside the batch path; the
  full O(seq length) refresh is skipped on SNP-only batches.
- `reverse_complement` / `complement` use `bytes.translate` instead of NumPy
  fancy indexing, and reverse the structured array column-by-column. ~2× faster
  on a 1 Mb sequence.
- `remove_regions` builds its survivor array directly instead of cloning and
  applying a structured-mask copy. ~30% faster on a 50 kb / 10-intron splice.

### Added
- `Gene.get(name)` — same lookup as `from_file` but raises typed exceptions
  (`GeneNotFoundError`, `OrganismNotConfiguredError`) instead of returning `None`.
  `Gene.from_file` is unchanged.
- Comparative benchmark scripts under `benchmarks/`: `bench_position_lookup.py`
  vs PyRanges / pandas / handrolled `dict + bisect`, and `bench_sequence_ops.py`
  vs Biopython / `bytearray` / `str`.
- KRAS G12D end-to-end notebook (`examples/kras_g12d_analysis.ipynb`).
- `pdoc`-rendered API reference auto-deployed to GitHub Pages on every push.
- Repo logo, CI badge, Codecov badge.
- Regression tests covering the no-op-SNP infinite-loop fix and the agreement
  between the vectorized SNP batch path and the per-mutation path.

## [1.5.0] — 2026-05-15

### Added
- Typed exception hierarchy in `seqmat.errors`: `SeqMatError` → `GeneNotFoundError`,
  `OrganismNotConfiguredError`, `DataUnavailableError`
  (`PrebuiltDataUnavailableError` kept as a backward-compatible alias).
- `CHANGELOG.md`, GitHub Actions CI (pytest on 3.10/3.11/3.12 + sdist/wheel build).
- `pyproject.toml` (PEP 621); `setup.py` removed.

### Changed
- `utils.py` (1,603 lines) split into focused modules: `_io.py`, `download.py`,
  `gtf.py`, `conservation.py`, `data_setup.py`, `discovery.py`. `utils.py` remains
  a re-export shim so every previous import path keeps working.
- Library code now uses `logging.getLogger(__name__)` instead of bare `print()`.
  CLI keeps user-facing prints. Callers control verbosity.

### Fixed
- `list_gene_biotypes`, `count_genes`, `get_gene_list`, `search_genes`,
  `available_genes`, and `seqmat summary` previously scanned a legacy `*.pkl`
  directory tree that doesn't exist on modern SQLite-backed installs and
  silently returned empty results. They now query `genes.db` directly and
  correctly report (e.g.) 42 biotypes / 120k genes across hg38 + mm39.

## [1.4.0] — 2026-05-15

### Added
- `Gene.from_position(chrm, pos, organism=None) → list[Gene]` for point and range
  position queries. Backed by a per-chromosome sorted NumPy index persisted as
  `gene_locations.npz` next to `genes.db`. ~17 µs per hot lookup.
- `gene_names_at_position()` and `build_location_index()` module-level helpers.
- Build pipeline now emits `gene_locations.npz` alongside `genes.db` automatically.

### Changed
- `sqlite_store.load_gene_from_sqlite` now matches on `gene_name` **or** `gene_id`,
  so Ensembl entries with empty gene symbols (lncRNAs/pseudogenes) resolve correctly
  from position queries.

## [1.3.1] — 2026-03-09

### Fixed
- File-handle leak in FASTA reader.
- Removed broken `Gene.__deepcopy__`.
- Dead code cleanup.

## [1.3.0] — 2026-03-09

### Changed
- Pre-mRNA generation is now lazy.
- Mature mRNA is assembled directly from exon spans instead of subtracting introns.

## [1.2.2] — 2026-03-09

### Fixed
- `clone()` on reverse-strand genes when `TIS > TTS`.

## [1.2.1] — 2026-03-09

### Changed
- Hot-path optimizations: `np.frombuffer`, LUT-based complement, `np.searchsorted`
  on sorted exon coordinates, ORF clone reuse.

## [1.2.0] — 2026-03-09

### Added
- FASTA caching layer for repeated range reads.
- Range-scoped reads (only the requested bytes are pulled).
- Copy-on-write `SeqMat.clone()`.

## [1.1.1] — 2026-02-28

### Changed
- Rebuilt wheel without `biopython` dependency.

## [1.1.0] — 2026-02-28

### Added
- `SeqMat.alignment()` — gapped reference/mutant sequence pair output.

### Removed
- `biopython` dependency. Standard codon translation table is now inlined.

## [1.0.0] — 2026-02-21

### Added
- First Production/Stable release.

## [0.x] — pre-1.0

Selected highlights from the pre-1.0 development history:

- **0.1.55** — Prebuilt S3 download default, config-less setup, build-from-sources path.
- **0.1.47** — `cons_vector` fallback, optional flanking, clearer ref-mismatch message.
- **0.1.45** — Pre-LMDB stable line; baseline for the production releases.

[Unreleased]: https://github.com/nicolasalynn/seqmat/compare/v1.6.0...HEAD
[1.6.0]: https://github.com/nicolasalynn/seqmat/compare/v1.5.1...v1.6.0
[1.5.1]: https://github.com/nicolasalynn/seqmat/releases/tag/v1.5.1
[1.5.0]: https://github.com/nicolasalynn/seqmat/releases/tag/v1.5.0
[1.4.0]: https://github.com/nicolasalynn/seqmat/releases/tag/v1.4.0
[1.3.1]: https://github.com/nicolasalynn/seqmat/releases/tag/v1.3.1
[1.3.0]: https://github.com/nicolasalynn/seqmat/releases/tag/v1.3.0
[1.2.2]: https://github.com/nicolasalynn/seqmat/releases/tag/v1.2.2
[1.2.1]: https://github.com/nicolasalynn/seqmat/releases/tag/v1.2.1
[1.2.0]: https://github.com/nicolasalynn/seqmat/releases/tag/v1.2.0
[1.1.1]: https://github.com/nicolasalynn/seqmat/releases/tag/v1.1.1
[1.1.0]: https://github.com/nicolasalynn/seqmat/releases/tag/v1.1.0
[1.0.0]: https://github.com/nicolasalynn/seqmat/releases/tag/v1.0.0
