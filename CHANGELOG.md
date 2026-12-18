# Changelog

All notable user-visible changes are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and releases use
[Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [1.2.0] — 2026-12-18

### Configurable origin panel

- Choose read lengths for `chimera origin-panel` by repeating
  `--fragment-length`. Set `--fragments-per-genome` to the exact number of
  reads to export from each selected genome across all requested lengths.
  The candidate bundle can contain additional draws for deduplication.
- Control sampling with `--seed`, `--strand` and `--max-ambiguous-fraction`.
  Set the test proportion with `--test-fraction` and optionally specify the
  panel's genome holdout explicitly with `--split genome`.
- The default panel still exports 36,000 reads from 120 genomes. Each genome
  contributes 100 reads at each of 150, 250 and 500 nt.

## [1.1.0] — 2026-12-17

### Host and viral taxonomic origin

- Reproduce a 36,000-read, six-group bacterial and phage comparison with
  `chimera origin-panel`. The release includes the versioned public reference
  windows. Each length has a label-free FASTA and a matching truth CSV.
- Select whole genomes with `--host-origin` and `--virus-origin` or TOML
  `host_origins` and `virus_origins`. Preview the selection with `inspect`.
  Viral taxonomic holdout runs on the selected viral pool.
- Recognize `domain`, legacy cellular `superkingdom`, multiple named clades,
  source TaxIDs and ancestor TaxIDs. These metadata fields now appear in
  `taxonomy` and participate in consistency checks across contigs and duplicates.
- Reject conflicting cellular and viral annotations, including those on
  different contigs. Check the normalized selectors and missing-data policy.
- Add `source_taxonomy` and `source_input_ids` to root `excluded.tsv`.
  Check FASTA receipts by input label even when every genome in a file
  was excluded. Per-protocol table headers stay unchanged.

### Benchmark integrity review

- Reject ambiguous TOML overrides, unreadable input trees, conflicting
  taxonomy aliases, invalid calendar dates and unknown duplicate policies.
  Resolve TOML paths consistently through symlinks. Missing accessions remain
  blank, including grouped accessions when only some segments supply them.
- Warn on same-class sequence matches across topology declarations. Compare
  rank names case-insensitively while preserving segment spellings.
- Distinguish `no_detectable_match` from measured similarity in assignment
  reasons. Report exclusions, source counts, cross-partition sequence overlap,
  shared intervals and structurally empty similarity bands.
- Preserve external evidence bytes, check their input receipts, detect input
  changes during planning and capture Git provenance before staging.
- Tighten bundle checks for headers, group metadata, exclusions, evidence,
  JSON types, coordinate descriptions, checksums and safe replacement.
  Accept large grouped inventories. Treat nonviable generation requests as
  configuration errors.
- Reuse schema validators and split membership sets. Accumulate date counts
  once during cutoff selection. Preserve the existing scoring and tie breaks.
- Keep the v1 file layout and defaults. Archive the original implementation
  to validate earlier bundles. See the [review](docs/REVIEW.md) for evidence
  and scientific limitations.

### Maintenance

- Simplify configuration normalization, share JSON/directory utilities, use
  standard-library stream contexts, remove obsolete private wrappers, and
  shorten split/exclusion serialization without changing generated data.

### Fixed

- Require Twine 7 in development, Conda, and CI so distribution checks support
  the metadata version emitted by current Hatchling builds.
- Reject fractional/boolean integer settings, incorrectly typed numbers and
  overwrite flags, non-calendar cutoff dates, invalid policies, empty taxon
  names, and multiple paths for single-file inputs before generation. Invalid
  settings now raise actionable configuration errors instead of being silently
  coerced or producing a traceback.
- Reject malformed quoting, duplicate similarity-table headers, and rows with
  extra or missing fields. Metadata and similarity-table read failures include
  the input path.
- Report truncated or corrupt gzip FASTA and truth tables through the documented
  input/integrity error paths, including corrupt empty similarity strata.
- Preserve a bundle created by another publisher while generation is in
  progress when `--force` was not requested.
- Include origin-spanning k-mers in circular-contig similarity sketches, making
  the sketches invariant to the declared origin and strand. Similarity evidence
  and strict-test membership for circular inputs may consequently change;
  regenerate affected benchmarks and retain the previous software receipt.

### Performance

- Reuse source digests during fragment generation and truth serialization,
  avoiding whole-genome hashing for every emitted record while preserving
  fragment identities and sampling decisions.
- Use linear-time duplicate-ID checks and group source records once during
  bundle reconstruction instead of rescanning all records for each genome.

## [1.0.0] — 2026-08-08

This is the first publication-ready release of the rewritten CHIMERA engine.
It replaces the historical MetagenomeGenerator workflow with a schema-versioned,
leakage-aware benchmark bundle with descriptive protocol names and
purpose-first end-user documentation.

### Added

- One-command `chimera suite` orchestration of all five protocols, plus selected
  `chimera generate` runs and TOML/CLI override support.
- Strict recursive plain/gzip IUPAC DNA FASTA loading, mandatory metadata for
  multi-record FASTA, rejection of ambiguous legacy date columns, exhaustive
  sequence-level joins, multi-contig `genome_id` grouping, and normalized
  inventory inspection.
- Exact/reverse-complement-aware content hashing, cross-class conflict failure,
  and audited same-class duplicate handling.
- Deterministic uniform-coordinate fragment sampling with replacement,
  balanced requested lengths, both/forward strand modes, bounded ambiguity
  rejection, opaque label-free identifiers, and explicit linear/circular
  0-based half-open truth.
- Deterministic per-genome random-fragment diagnostic with non-empty
  partitions and interleaved semantic output order.
- Label-stratified whole-genome/content holdout.
- Genome-disjoint similarity candidate proposal, complete candidate view, strict
  identity/coverage gate, five candidate similarity strata, dependency-free
  canonical k-mer bottom-k MinHash/Mash-style estimates, and external
  all-candidate-vs-train similarity-table support.
- Inclusive first-public-release-date holdout with explicit missing-data
  accounting, stable viable auto-cutoff, and retrospective provenance wording.
- Explicit or stable automatic viral taxon holdout with independently
  genome-disjoint host partitions.
- Atomic bundle publication and guarded `--force`, deterministic JSON/TSV/gzip,
  semantic BLAKE2b seed derivation, content-addressed input receipts without
  absolute local paths, resolved configuration, per-sequence source inventory,
  assignments, exclusions, manifests, truth, embedded schemas, checksums, and
  human report. Manifests include a software-content SHA-256 receipt that stays
  available for installed wheels even when Git metadata is absent.
- Independent `chimera validate`, `chimera inspect`, and table/JSON
  `chimera schema` discovery commands with documented exit statuses.
- Typed Python package, automated tests and coverage threshold, Ruff, strict
  mypy, required CI across Python 3.11–3.14, wheel/sdist inspection,
  pre-commit, Make targets, bounded Conda development environment, non-root OCI
  container, and
  security policy.
- Scientific methodology and user documentation, dataset datasheet,
  citation/CodeMeta records, contributor governance, and a runnable network-free
  tiny fixture.

### Changed

- The maintained executable is now `chimera`.
- Generated FASTA headers no longer expose source or class; downstream tools
  must join opaque IDs to truth tables.
- Split assignment is explicit at the biological unit required by each claim,
  rather than relying on one implicit random record split.
- Output is a versioned directory bundle rather than a legacy flat/ad-hoc
  layout. Existing unrecognized directories are never replaced.

### Deprecated

- `metagenome-generator` remains as a compatibility console entry point and
  prints a deprecation warning before delegating to the new CLI. It may be
  removed in a future major release.

### Known limitations

- Generated records are exact synthetic substrings, not empirical read/error,
  paired-end, abundance, or community simulations.
- Built-in similarity is a Mash-style MinHash identity estimate, not
  alignment-derived ANI; a versioned external table is recommended for
  publication analyses requiring ANI/coverage semantics.
- Temporal filtering of current references is retrospective unless the user
  supplies an authentic immutable historical reference and taxonomy snapshot.
- Taxonomic matching is case-insensitive exact-string comparison and does not
  resolve taxonomy IDs, lineages, synonyms, or renamed taxa.
- CHIMERA validates bundle mechanics and declared invariants, not the biological
  correctness of user-supplied labels, dates, taxonomy, or model pretraining
  provenance.

[Unreleased]: https://github.com/Alexander-Mitrofanov/CHIMERA/compare/v1.2.0...HEAD
[1.2.0]: https://github.com/Alexander-Mitrofanov/CHIMERA/compare/v1.1.0...v1.2.0
[1.1.0]: https://github.com/Alexander-Mitrofanov/CHIMERA/compare/v1.0.0...v1.1.0
[1.0.0]: https://github.com/Alexander-Mitrofanov/CHIMERA/tree/v1.0.0
