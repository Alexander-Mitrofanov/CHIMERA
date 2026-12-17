# Bacterial and phage origin panel

This example contains windows from 120 public reference genomes, one per
species. Each group contributes 20 species. Origin means the bacterial
phylum or phage family of the source genome. The two panels were selected
independently and imply no infection relationships.

| File | Source groups |
|---|---|
| [hosts.fna.gz](hosts.fna.gz) | Actinomycetota, Bacillota, Pseudomonadota |
| [viruses.fna.gz](viruses.fna.gz) | Casidaviridae, Kyanoviridae, Stanwilliamsviridae |

## Sources and attribution

**Bacteria.** We selected complete [NCBI RefSeq](https://www.ncbi.nlm.nih.gov/refseq/)
assemblies from a 4 September 2026 catalog, favoring food, fermentation,
plant-associated and environmental taxa. Only the longest record of each
assembly contributed windows. [NCBI Taxonomy](https://www.ncbi.nlm.nih.gov/datasets/taxonomy/)
supplied the ranks on 17 December 2026. The assembly's TaxID can refer to
a strain or subspecies.

**Phages.** Taxonomy is adapted from the International Committee on Taxonomy
of Viruses (ICTV), [Virus Metadata Resource](https://ictv.global/vmr),
release [VMR_MSL41.v1.20260729](https://ictv.global/sites/default/files/VMR/VMR_MSL41.v1.20260729.xlsx),
under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We selected
and reformatted records for complete double-stranded DNA phage exemplars
with a single GenBank accession. Within each family, selection cycled through
genera, taking one species per genus each round. Genus and accession order
followed ascending SHA-256 of `origin-bias:42:` plus the respective name or
accession. Sequences came from [NCBI Nucleotide](https://www.ncbi.nlm.nih.gov/nuccore/).

## Tracing a window

[sources.csv](sources.csv) gives each full record's versioned accession,
title, length and SHA-256 of its uppercase sequence. Match by accession
because taxonomy and record titles can differ.

Each record was divided into 20 nearly equal intervals. One uniformly sampled
2,000-nt window per interval gives 40,000 nt per genome. Join FASTA IDs to
`sequence_id` in [metadata.tsv](metadata.tsv). On the original forward record,
`window_start` is zero-based and inclusive and `window_end` is exclusive.
Add `window_start` to both window-relative fragment coordinates to recover
the original interval. Keep windows sharing a `genome_id` together for genome
holdout.

These are convenience samples. GC content, uneven genus representation and
training data overlap can affect comparisons. Labels identify the source
record. Bacterial windows may contain integrated phage DNA.
