# CHIMERA engineering and bioinformatics review

Reviewed on 17 December 2026 against [the starting revision](https://github.com/Alexander-Mitrofanov/CHIMERA/commit/f33cbbfb2366af6f101fbcf0091d5ba273f991d8).
Two AI reviewers took the software engineering and bioinformatics roles.
They compared each implementation decision with the evaluation claim,
exchanged findings, and reviewed the fixes. A separate reviewer checked the
bundle validator. All empirical checks used fictional data.

## What the benchmark can establish

CHIMERA is useful for controlled tests of whether labels assigned to source
genomes can be recovered from exact fragments, under a stated split design.
The experimental unit changes with the question. A thousand fragments from
two sources still provide only two sampled sources for an unseen-genome claim.
Labels are inherited from the input channel. Local biological origin,
database accuracy and performance on actual sequencing runs remain unverified.

The tiny example illustrates why the distinction matters. With the provided
seed, the random diagnostic has **zero shared fragment IDs and zero shared
canonical fragment sequences**, yet **14 of 16 test fragments overlap a
training interval** on the same source. The genome holdout has only two test
genomes, one per class. These counts describe the fixture and cannot estimate
real-world accuracy. Dependence between observations is a known source of
evaluation bias in biological datasets, discussed in the
[DataSAIL study](https://www.nature.com/articles/s41467-025-58606-8).

## Component review

| Component | Engineering finding and resolution | Interpretation or residual risk |
|---|---|---|
| CLI and configuration | Normalize aliases before applying overrides. Reject ambiguous settings. Resolve relative paths beside the actual TOML file. Check declared files in dry runs. | A dry run checks feasibility of plans. It does not sample fragments or test publication. |
| FASTA and metadata | Reject incomplete directory scans, conflicting rank aliases and non-calendar date formats. Preserve original segment spelling. | CHIMERA checks consistency, while submitters must verify labels, accession versions, topology and dates. |
| Sequence models and grouping | Checked IUPAC reverse complementation, rotation invariance against exhaustive rotations, and duplicate handling. Unknown duplicate policies now fail. Never synthesize accessions or promote partially supplied accessions. | Whole-genome hashing permits shared contigs. Same-class raw matches with differing topology can still cross partitions and now produce a warning. |
| Sampling and coordinates | Checked linear and wrapped intervals against a separate reconstruction in property tests. Removed redundant hashing in sorts and full-contig copying on a wrap. | Counts are balanced per genome. Sampling with replacement can repeat observations. Error profiles and abundance are outside this model. |
| Random fragment | Each genome and length contributes to both sides. The report now shows how many test intervals overlap training. | Useful for diagnostics. Sources are deliberately shared. |
| Genome holdout | Checked deterministic, label-stratified grouping and disjoint source digests. The report exposes exact fragment overlap. | Unseen sources can still be homologous or share exact fragments. |
| Similarity holdout | Separate nondetection from numeric zero. Check the maximum and exclusion-triggering pair separately. Preserve the full external table byte for byte and verify its receipt. | A finite sample can miss overlap. An external row can be structurally valid but scientifically incomparable. See the [Mash model](https://doi.org/10.1186/s13059-016-0997-x) and [band limits](METHODOLOGY.md#novelty-strata). |
| Temporal holdout | Replaced repeated full scans with cumulative counts by date. Compared selected cutoffs against exhaustive scoring including duplicate and missing dates. | [First release](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/reference-docs/data-reports/virus/) does not establish that the current [sequence version](https://www.ncbi.nlm.nih.gov/genbank/sequenceids/) existed at the cutoff. |
| Taxonomic holdout | Reconciled case folding across aliases, segments, duplicates and holdout selection. A single taxon name supplied to the library is treated as one name. | The unit is a supplied rank string. Synonyms, lineages and taxonomic revisions require upstream review. |
| Output and provenance | Check files before and after planning, collect Git state before staging, reject unexpected TSV columns, and fail on incomplete checksum inventories or unsafe replacement targets. | Hashes check consistency. They cannot authenticate the original collection against a trusted third party. Keep an external record of original inputs. |
| Validation and schemas | Check opaque FASTA headers, evidence fields, source and exclusion metadata, manifest semantics and offline schema references. Cache compiled validators. Reject impossible record counts before replay. | Replay uses the same sampling and planning functions. Property tests and direct fixture checks supply independent checks of selected invariants. Dropped segments cannot be fully reconstructed. |
| Distribution and operations | Reviewed packaging, entry points, schemas, CI, container recipe and the installed-wheel smoke workflow. | Archive the actual build. The validator checks its software digest even if two builds report the same version. The container recipe was reviewed statically. |

## Decisions and limits

- Keep the v1 layout, default thresholds, split seeds and fragment IDs.
  The new `no_detectable_match` assignment reason fits the existing string
  field. Consumers matching literal reasons should recognize it.
- Evaluate protocols separately. Each uses the same underlying fragment
  library. The candidate, stratum and strict test files also reuse observations.
  Record class counts, excluded sources and the fraction retained.
- The default built-in screen cannot populate `distant_detectable`.
  The report flags this when the sketch and thresholds imply it. An empty
  band is insufficient evidence for an absence of distant relationships.
- Resource use still grows with the retained sequences and generated records.
  The external table requires a row per pair. This review did not measure
  production-scale memory use or run a classifier.
- File checks compare snapshots without locking inputs. Publish from stable
  sources in a trusted parent directory. Forced replacement uses a backup and
  separate rename operations. It cannot guarantee uninterrupted visibility
  across a process crash. Preserve independent backups.

## Verification

The starting revision passed 556 tests. The reviewed implementation passed
656 tests and 31 subtests on Python 3.12 with 96.81% combined statement and
branch coverage. The complete tiny suite retained byte-identical FASTA and
truth files across both revisions. Changes to assignment reasons, the report,
software provenance and their checksums are expected.

From a development checkout with the dependencies in
[CONTRIBUTING.md](../CONTRIBUTING.md), run the following checks.

```sh
make ci
make smoke
workdir="$(mktemp -d)"
chimera suite --config examples/tiny/chimera.toml --outdir "$workdir/bundle"
chimera validate "$workdir/bundle" --json
cat "$workdir/bundle/REPORT.md"
```
