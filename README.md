# plasgenomicsutilsR

<!-- badges: start -->
[![Lifecycle: experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![R-CMD-check](https://github.com/nickjhathaway/plasgenomicsutilsR/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/nickjhathaway/plasgenomicsutilsR/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

> **Version 0.5.2.9000** — early development; APIs, defaults, and outputs may change
> between versions.

R utilities for **visualizing and analyzing Plasmodium genomics data** — the
R-side companion to the Python package
[`plasgenomicsutils`](https://github.com/nickjhathaway/plasgenomicsutils), which
does the heavy post-processing compute (VCF filtering/harmonization, IBD
analysis) and writes plain tables that this package reads and plots.

Reference-genome facts are namespaced by species (see `get_reference()`), so the
tools generalize beyond *Plasmodium falciparum*.

## Install

```r
# install.packages("remotes")
remotes::install_github("nickjhathaway/plasgenomicsutilsR")
```

That base install pulls only the required (CRAN) dependencies. Every plotting and
analysis dependency is a **`Suggests`** — so it is optional and *not* installed
automatically — and each function checks for what it needs and prints an install hint if
it is missing. You only install what you actually use:

- **CRAN** — the plots use `ggplot2`, `scales`, `patchwork`, `ggnewscale`, `ggtext`; the
  UMAP uses `uwot`.
- **Bioconductor** — the population-structure tools use **`SeqArray`** and **`gdsfmt`**
  (reading a VCF → genotypes), **`SNPRelate`** (LD-pruning them) and **`LEA`** (sNMF
  admixture).

Because these come from two repositories, install them Bioconductor-aware. The simplest
one-liner uses `pak`, which reads this package's `biocViews` and resolves CRAN **and**
Bioconductor deps together:

```r
# install.packages("pak")
pak::pak("nickjhathaway/plasgenomicsutilsR", dependencies = TRUE)
```

A release is pinned with its tag: `pak::pak("nickjhathaway/plasgenomicsutilsR@v0.5.1", ...)`.
Leave `dependencies` out to install the hard dependencies only (dplyr, tibble, rlang, R6 --
nothing from Bioconductor); `dependencies = FALSE` installs *no* dependencies at all and the
build fails.
pak chooses the Bioconductor version from your R version using a table inside pak itself,
so an out-of-date pak -- typical on a shared server running an older R -- can fail with
`source packages are missing from Bioconductor: Not Found (HTTP 404)` and
`Can't find package called SNPRelate, gdsfmt, LEA`. Update pak first (`install.packages("pak")`)
and retry. If it still fails, tell it which release to use -- `BiocManager::version()`
reports the right one for your R -- and retry:

```r
Sys.setenv(R_BIOC_VERSION = "3.18")   # whatever BiocManager::version() says
pak::pak("nickjhathaway/plasgenomicsutilsR", dependencies = TRUE)
```

Or add the Bioconductor repositories first (your usual `setRepositories` trick), then let
`remotes` install the suggested packages:

```r
setRepositories(ind = 1:3)   # CRAN + Bioconductor software + annotation
remotes::install_github("nickjhathaway/plasgenomicsutilsR", dependencies = TRUE)
```

Or install the Bioconductor packages explicitly and the CRAN ones normally:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("SeqArray", "SNPRelate", "gdsfmt", "LEA"))
install.packages(c("ggplot2", "scales", "patchwork", "ggnewscale", "ggtext", "uwot"))
```

(CI installs the full set the same way — `setup-r-dependencies` is `biocViews`-aware — so
`R CMD check` exercises the SeqArray/SNPRelate/LEA code paths, not just the CRAN ones.)

## What's here

- **`IbdResults` + `plot_*()`** — an R6 container over the tables the Python
  `plasgenomicsutils ibd` tools emit, and genome-wide plots reading from it:
  - `plot_ibd_sharing_manhattan()` — per-SNP fraction of pairs IBD along the genome
  - `plot_selection_manhattan()` — the IBD selection statistic, with a
    `draw_threshold =` line: `"bonferroni"`, `"fdr"`, `"permutation"`, `"empirical"`
    (whichever the Python side wrote), or `"all"`
  - `plot_ibd_pairwise_group_heatmap()` — group × group IBD as tiles along the genome
  - `plot_ibd_tugofwar()` — selection (top) vs IBD (bottom) mirror for one group. `top =`
    hangs a different per-SNP scan from the upper half (an `run_ihs()` result, say), so the
    mirror can ask whether the IBD signal coincides with a *haplotype* signal rather than
    with a statistic derived from the same segments
  - `plot_ibd_locus()` — one window on two axes: IBD sharing as a step curve on the left, a
    selection scan as points on the right, genes underneath
  - `plot_pairwise_ibd_for_genes()` — group × group IBD-sharing triangles, per gene. With
    IBD blocks loaded (`ibd_results(blocks=, meta=)`) or a precomputed overlap table
    (`gene_overlap=`, from `plasgenomicsutils ibd_gene_overlap`), a gene's cell is the
    fraction of pairs whose IBD **block overlaps the gene** (`gene_ibd_overlap()`), so a
    pair counts when it shares a segment spanning the gene even with no genotyped SNP
    inside it. Without blocks it falls back to aggregating the pairwise IBD of SNPs inside
    the gene; `within` widens the window on either path, which matters because gene spans
    are CDS and can be short relative to a sparse panel. `snps = "Pf3D7_07_v3:403222"`
    draws a specific locus. Returns a faceted grid, or `individual = TRUE` for
    one-per-feature plots — pair that with `limits = "shared"` so the pages are
    colour-comparable.
  - `plot_ibd_network()` — a sample-level IBD network at one gene/locus: nodes are
    samples, an edge joins two whose pair shares an IBD block over the interval. Nodes take
    their colour from `color_group` and their **shape** from `shape_group` — two independent
    metadata columns, so two variables read off one plot; `colors` / `shapes` accept a named
    `level -> value` vector (mapped by name, may be partial) or an unnamed one (positional).
    `sharing` decides what an edge requires: `"overlap"` (default) if the pair's segment
    touches the gene/locus anywhere, or `"complete"` if it must span the whole thing — the
    same gene can give very different graphs (on one real cohort 90% of pfcrt-sharing pairs
    share it completely but only 45% for pfdhps).
    Isolated (unconnected) nodes are optionally kept (to show the total N) or dropped.
    `spread` (default 1.5) weights edge attraction by `(1 - J)^spread`, `J` being the
    Jaccard overlap of two samples' IBD neighbourhoods, so a densely inter-connected group
    opens into a readable disc instead of collapsing to a blob while genuinely separate
    clusters keep their separation. Needs `igraph` + `ggraph`.
  - `gene_ibd_pairs()` — the adjacency list behind the triangles: one row per sample pair ×
    IBD block × gene, with whether the block covers the gene `"complete"`ly or
    `"partial"`ly, the covered span, and `percent_covered`. Pairs with no IBD over a gene
    are simply absent. Mirrors `plasgenomicsutils ibd_gene_pairs`, which writes the same
    table as a TSV.
  - `ibd_block_extension_test()` — whether IBD segments spanning a locus are **longer**
    than the pairs sharing it carry elsewhere. Raw segment length is not comparable between
    groups (a group with less outcrossing carries longer segments everywhere), so each pair
    is measured against its own median segment on every **other** chromosome and the pair,
    not the segment, is the unit of the signed-rank test. Reports both `naive_ratio`
    (locus median over the group's genome-wide median, descriptive only) and
    `paired_ratio` (the statistic); a `ref_median` well above `gw_median` means the sharing
    pairs are unusually related and the naive figure was counting that. Takes many loci at
    once — pass the full `PF3D7_GENES` track to scan every gene, with
    `adjust = "per_group"` — so a locus can be read against the genome-wide distribution
    rather than a hand-picked control. `sharing` picks what a pair's segment must do at the
    locus, as in `plot_ibd_network()`: `"overlap"` (default) to touch it anywhere, or
    `"complete"` to span the whole thing. The choice is not cosmetic — under `"complete"` a
    segment cannot be shorter than the locus is wide, so locus width becomes a floor under
    the numerator and wider loci score higher for no biological reason. Compare like widths
    there, or stay with `"overlap"` when ranking genes against each other. This is the
    length statistic; the count statistic (XiR,s) is usually better powered and should lead.
  - `ibd_block_extension_scan()` — the genome-wide background for that statistic, and the
    thing to reach for first. A `paired_ratio` of 1 is **not** the null: a locus is a fixed
    target and a segment covers it with probability rising in the segment's own length, so
    every locus is inflated whether or not anything happened there. The scan tiles fixed-width
    windows over the core regions (500 bp stepped 2 kb by default) and reports where each
    window, and each locus you name, falls in its group's distribution as a `percentile`.
    Windows beat genes as the background because they are all the same width and owe nothing
    to annotation. Do **not** read a window as localising selection to its own width — the
    value at a point is set by segments running tens of kb either side, so neighbouring
    windows repeat each other and there is no q-value across them. Use `run_ihs()` for
    SNP-resolution questions.
  - `ibd_block_extension_by_allele()` — the allele-level form, and the IBD analogue of iHS.
    Splits the pairs by their state at a core variant into carrier, reference and discordant,
    runs the same statistic in each stratum, and contrasts them. Reports both the **length**
    comparison and the **fraction** of all possible pairs that share at all — the fraction is
    usually better powered, since it uses every pair rather than only the sharing ones. A
    large discordant count is a QC signal, not a result: a pair sharing an interval by descent
    shares the allele in it.
  - `pos_selection_genes()` — the genes hit by an above-threshold selection signal:
    intersects the significant SNPs with the `genes` track, counting a SNP for a gene
    when it lands within `within` bp of it (default 2 kb, since filtering can push the
    peak just outside a gene). Pass the full `PF3D7_GENES` track to scan every gene.

  Blocks are filtered on ingest: segments with fewer than **15 SNPs** or shorter than
  **15 kb** are discarded (`min_block_snp` / `min_block_kb`, `0` to disable), since small
  IBD blocks are commonly spurious and this filter is conventionally applied before any
  summary. Only the IBD evidence is filtered — the analyzed-sample set behind every
  denominator still comes from every row, so a pair whose only segment was short still
  counts as compared. `print()` reports how many segments went.

  The gene track (`highlight_genes` / the `genes =` argument) defaults to every gene in
  the object's track; naming a gene that is not in the track is an error (not a silent
  no-op), and passing `highlight_genes` labels those genes by default. ggplot2 / scales
  are optional (Suggests); each plot returns a ggplot object. Every `plot_*()` and
  `pos_selection_genes()` is also a method, so `ibd$plot_selection_manhattan()` and
  `plot_selection_manhattan(ibd)` are interchangeable.
- **`zoom =` on every genome-wide plot** (both Manhattans, the tug-of-war, `plot_ihs()`,
  `plot_beta()`, `plot_diversity()`) crops to one interval — a chromosome, a
  `"chr:start-end"` range, a gene name, or a data frame — keeping the same data and the same
  coordinates, so a locus sits at the same x as in the whole-genome figure. `zoom_pad` adds
  context, one value for both sides or two for the left and the right. Inside a window every
  gene in view is drawn at its real extent and named in a track underneath;
  `genes_for_track =` fills that track from a separate table (e.g. `PF3D7_GENES`) while the
  plot's own short track still supplies the marked positions, and `gene_label_angle` turns
  long systematic ids out of each other's way.
- **`add_ibd_clusters()`** writes the single-linkage IBD clusters at a gene or locus into the
  object's metadata as `<gene>_cluster_id`, so any plot that colours or shapes by a metadata
  column can name the blobs `plot_ibd_network()` draws.
- **`annotate_snps()`** labels any table with a `snp_id` (or chr/pos) with the intervals it
  falls in — genes, core regions, anything BED-shaped — with `within =` for a flanking
  window.
- **`aa_intervals()`** turns "codon 76 of *pfcrt*" into a genomic interval, walking the protein
  back through the transcript's coding exons from a GFF (`read_gff_cds()` parses it once).
  Resistance markers are named by amino acid while every plot here works in genomic
  coordinates, and the conversion depends on the exon structure, the strand and the CDS
  phase — so it is not something to do by eye. The result is shaped like the package's other
  interval tables (`chr`, `start`, `end`, `name = <transcript>-AA<pos>`), so it drops straight
  into `genes =`, `mark_snps =`, `annotate_snps()` or `bed_intersect()`. A codon straddling an
  intron is flagged (`spans_intron`) since its interval then spans the intron too.
- **`snp_aa_positions()`** is the other direction: given SNP positions, which codon of which
  transcript each one sits in — `aa_position` 1-based as the literature numbers residues,
  `codon_base` 1/2/3 in transcript orientation (so on a minus-strand gene base 1 is the highest
  coordinate), `NA` for anything non-coding. Take the genotyped SNPs in a gene and get the
  residues they cover, without leaving R.
- **Population structure** — `PopStructure` is an R6 workspace bundling a genotype
  matrix, its PCA (full `prcomp`), an optional UMAP, per-sample metadata, a **shared
  colour map**, and an sNMF admixture fit, so PCA / UMAP / admixture colour and order
  consistently and the whole thing can be `saveRDS`-ed and re-plotted without
  recomputing. It offers `run_umap()` (PC count *or* a fraction of variance to capture,
  via `n_pcs_for_variance()`), `run_snmf()` (**cached and quiet** — sNMF is slow and
  noisy), `subset()` (down to given samples or a metadata match), `best_k()` / `q()`,
  and `plot_pca()` / `plot_umap()` / `plot_admixture()` (bars ordered once via
  `admixture_order()`, per-sample borders so near-identical neighbours stay distinct, and
  a group strip coloured to match the UMAP). `cross_entropy()` summarises the sNMF
  replicates per K (`min` / `mean` / `max`, plus the `best_run` index that `q()` returns)
  and `plot_cross_entropy()` draws the elbow with the replicate spread as a band — a flat
  stretch or a wide band means the data do not pin K down, whatever `best_k()` says.
  `plot_admixture_multi_k()` returns the elbow plus one page per K, sharing one sample
  order taken from the best K, ready for `save_plot()` as a multi-page PDF. A long cluster
  legend wraps into columns (or a shallow row block under `legend_position = "bottom"`) and
  the suggested canvas grows to hold it, so a K of 15 keys does not run off the page.
  `set_levels()` fixes a metadata column's
  order once and it flows through every legend, facet, and strip; `save()` /
  `load_pop_structure()` persist the whole workspace. `load_genotypes()` builds the genotype
  matrix from a VCF (read with SeqArray, LD-pruned with SNPRelate by default), and records the
  two facts a matrix cannot carry: which allele its dosages count and whether it was pruned.
  SeqArray / SNPRelate / uwot / LEA / ggnewscale / patchwork are optional (Suggests).
- **Both SNP panels in one object** — LD pruning keeps one SNP out of each correlated run,
  which is right for PCA / UMAP / admixture and the opposite of what you want wherever that
  correlation *is* the signal: differentiation, diversity, LD, haplotype scans, haplotype
  plots. Register both with `ps$add_panel("full", load_genotypes(vcf, prune = FALSE))` and
  each analysis takes the one it needs — `ps$plot_pca()` the pruned SNPs, `pop_diff(ps)` the
  full set — instead of building a second object each time. `$genotype(panel =)` requires a
  panel by name, `$genotype(prefer =)` takes one if it exists, and any other name works too.
  Without a full panel the analyses that want one say so once rather than quietly using
  pruned SNPs.
- **`plot_structure_figure()`** — the UMAP and sNMF admixture as **one** figure: a shared
  theme (matching fonts), one region colour map (UMAP points match the admixture colour
  strips), collected legends, region-faceted bars (colour strip, no text) laid out over
  configurable `rows`, and `orientation = "vertical"`/`"horizontal"`, auto-sized.
  `example_pop_structure()` ships two **public** demos: `"ghana_cambodia"` (minimal) and
  `"africa"` (258 East-African samples across DRC / Kenya / Tanzania / Uganda sites).
- **Population differentiation** — `pop_diff()` computes a per-SNP differentiation
  statistic for every pair of metadata groups: **Jost's D** (`jost_d()`), **Hedrick's
  standardized G′st**, and **Hudson's Fst**. It wants the **full, unpruned** genotypes
  (LD-pruning removes the differentiating SNPs), which a `PopStructure` supplies when it
  holds a full panel alongside the pruned one — `ps$add_panel("full", load_genotypes(vcf,
  prune = FALSE))` — and every analysis whose signal is SNP-to-SNP correlation then reads it
  automatically. Only one Gst is offered: plain Nei's Gst is
  strongly deflated when within-group diversity is high (typical in *P. falciparum*), so
  its standardized form G′st is kept. `pop_diff_matrix()` collapses to a group × group
  summary; `plot_diff_heatmap()` draws a triangle heatmap (legend in the empty corner,
  optional clustering **dendrogram** with leaf tips coloured to match the UMAP/admixture,
  and metadata **annotation** strips); `pop_diff_table()` returns every statistic ×
  summary per group-pair; `pop_diff_snps()` unpacks the per-SNP values (with `chr:pos`
  coordinates) and `plot_diff_manhattan()` draws them along the genome. Because most of the
  genome is barely differentiated, a genome-wide **mean looks near-zero** — use
  `stat = "top_mean"`, `"max"`, or a `trans = "sqrt"` fill to see the signal.
  `top_differentiating_snps()` picks the most differentiating markers (round-robin across
  pairs); the `"africa"` example fixture is itself built from them. Estimators follow Jost
  (2008), Nei & Chesser (1983), Hedrick (2005), and Hudson et al. (1992) / Bhatia et al.
  (2013).
- **Within-population diversity** — `pop_diversity()` reports, for each metadata group and
  genome-wide / per gene / per window: nucleotide diversity, expected heterozygosity,
  Watterson's theta, Tajima's D, segregating sites, and the haplotype / multilocus-genotype
  summaries (`hap_div`, Shannon `H`, Simpson's `lambda`, evenness). **`pi` is per accessible
  base pair** — the denominator is `accessible` callable sites (e.g. `PF3D7_CORE_REGIONS`),
  not the SNP count, so windows of different SNP density stay comparable; the per-SNP
  average is reported separately as `he` and the two are never interchangeable. The
  parasite is haploid, so a heterozygous call is read as a mixed infection and dropped at
  that site by default (`het = "dosage"` splits it instead). Tajima's D keeps every site and
  uses the mean number of calls as *n* rather than discarding samples with gaps.
  `plot_diversity()` draws a windowed track. Tajima's D, haplotype diversity and pi are
  verified against \pkg{pegas} to floating-point.
- **Linkage disequilibrium** — `ld_index()` gives the multilocus index of association `Ia`
  and its standardized `rbarD` (verified against \pkg{poppr}), the genome-wide read on
  clonality. The r² **decay** curve is quadratic in SNP count and so runs in the Python
  package (`plasgenomicsutils ld_decay`, ~7 s on a 249-sample callset against ~2 min here);
  `read_ld_decay()` reads it back — half-decay distance and scan settings attached — and
  `plot_ld_decay()` draws it.
- **Selection scans** — `parasite_haplotypes()` builds the complete, phased 0/1 haplotypes
  \pkg{rehh} needs from a callset that has neither: gate to monoclonal infections on Fws,
  resolve remaining mixed calls by drawing at the population frequency, filter, impute —
  reporting every sample and SNP it removed, because how the haplotypes were made
  determines what the scan can claim. Then `run_ihs()` (within a population),
  `run_rsb()` / `run_xpehh()` (between two), `ihs_genes()` for the per-gene peak, and
  `plot_ihs()`. Without an outgroup the scan is unpolarised, so read `abs(ihs)`, not its
  sign. `beta_score()` covers the other half: long-term **balancing** selection from allele
  frequencies clustered around an intermediate-frequency core (Siewert & Voight's folded
  Beta1), with `beta_genes()` and `plot_beta()` — the antigen counterpart to iHS's sweeps.
  `subset_haplotypes(hap, region = c("North", "Southwest"))` keeps only some of the haplotypes —
  by sample or by metadata group, several values allowed — for a mutation that segregates in one
  part of the cohort and is buried by pooling. The SNP panel is left as built, so subsets stay
  comparable with each other and with the whole.
  `plot_ehh()` is the picture behind one point on a scan: the haplotype homozygosity decaying
  either side of a focal SNP, one curve per allele **at that SNP** — the mutant-versus-
  reference comparison without needing the SNPs annotated.
- **`selection_peaks()`** turns any per-SNP scan into a peak list: contiguous runs of
  above-threshold SNPs, with every gene the peak interval covers (`peak_interval_genes`, a
  list-column in genomic order), the gene at the peak SNP itself, and the nearest gene and its
  distance for a peak in an intergenic stretch. `criterion` picks the bar —
  `"bonferroni"`, `"fdr"`, `"permutation"`, `"empirical"`, `"top"` or `"value"` — so the list
  is built at a threshold the run actually supports.
- **`plot_region_haplotypes()`** shows the genotypes themselves over a window: one row per
  sample, one column per SNP, samples clustered with a dendrogram beside them, coloured
  metadata strips down the right and a gene track underneath. `split =` blocks the rows by a
  metadata column and clusters *within* each block (`ComplexHeatmap`'s `row_split` semantics),
  so a haplotype shared across a group reads as a solid band rather than being scattered by
  one global ordering; several columns (`split = c("region", "PIN_variant")`) nest the blocks
  in the order given, each keeping its own factor levels. `spacing = "genomic"` moves every mark to its real coordinate, keeping
  them all the same width, so the gaps between SNPs are what you see; `spacing = "gapped"`
  sits between the two, keeping every SNP a full readable column and spending blank columns
  on empty stretches of genome, so a desert is visible without the SNPs shrinking into it.
- **Coverage QC** — `read_coverage()`, `coverage_qc()`, `plot_coverage_summary()`,
  `plot_coverage_by_chrom()` and `plot_coverage_dropout()` read and plot the depth tables
  from `plasgenomicsutils coverage_depth_stats` / `coverage_dropout_regions`. Breadth
  matters more than mean depth: sWGA can give a respectable average while leaving much of
  the genome at zero, and only the breadth column shows it.
- **Within-host mixtures** — `plot_wsaf()` draws the per-sample heterozygous allele
  fractions written by `plasgenomicsutils wsaf_profile --sites-out`, one small histogram per
  sample, coloured by whether the sample is monoclonal, has a dominant clone worth filtering
  to, or carries a strain too large to remove. Mass against zero is one dominant strain, a
  band near 0.5 is a co-dominant one. `scales = "fixed"` shares one y axis so panel heights
  compare how *many* heterozygous sites each sample has.
- **Genomic intervals** — `bed_intersect()` overlaps two BED-style interval tables
  (configurable `chr`/`start`/`end` columns, chromosome spellings reconciled) and returns
  `overlap` / `only1` / `only2`. Bundled region tracks `PF3D7_CORE_REGIONS` (core vs.
  subtelomeric/hypervariable) and `PF3D7_PARALOG_GENES` let you classify genes, e.g.
  `bed_intersect(PF3D7_GENES, PF3D7_CORE_REGIONS)$only1` are the subtelomeric genes.
- **Tandem repeats** — `pf3d7_tandem_repeats()` is every short tandem repeat in the Pf3D7
  reference (Tandem Repeats Finder plus an exhaustive simple-repeat search, bundled so
  nobody re-runs them); `tandem_repeats()` reads the same kind of BED for any genome.
  `tandem_repeats_to_avoid()` flags runs by the *period* of their unit and their length
  (homopolymers from 11 bp, dinucleotides from 12, trinucleotides from 21, anything from
  50 — all adjustable), merges runs that flow into one another (an `A` homopolymer into an
  `AT` run), and `bed_subtract(genes, mask, pad = 10)` then cuts the repeats plus 10 bp of
  clearance out of a set of target genes for `write_bed()`. `read_gff_features()` reads a
  gene's exons, introns, CDS or span out of a GFF as 0-based intervals, for the
  gene-to-exons-to-subtraction flow when the intronic repeats are not wanted at all.
  `write_bed6()` writes the six-column form with an optional `[field=value;]` metadata
  column. `genomic_range_aa_positions()` then says which residues of which transcript
  each remaining piece covers. `bed_merge()` is the plain interval merge underneath.
- **Coordinates are 0-based throughout** (`?"plasgenomicsutilsR-coordinates"`) — intervals
  half-open `[start, end)` as in BED, and variant positions 0-based too, so there is one
  rule and no part of the package to remember an exception for. Sources that number
  differently are converted once at the boundary: the PlasmoDB GFF where the gene datasets
  are built, `hmmibd-rs` block ends when an `IbdResults` reads them, and VCF `POS` in the
  Python package before any table reaches R. `PF3D7_GENES` gives each gene's **CDS** span
  (the translated extent, introns included, UTRs excluded).
- Reference registry: `get_reference()`, `available_references()`,
  `normalise_chr()`, `PF3D7_CORE_CHROM_LENGTHS_BP`.

Fws is computed by the companion Python package (`plasgenomicsutils calculate_fws`),
a reimplementation of `moimix::getFws`.

A small **public** example dataset (five African countries) ships with the package:

```r
library(plasgenomicsutilsR)

ibd <- example_ibd_results()          # bundled public example
plot_ibd_sharing_manhattan(ibd)
plot_selection_manhattan(ibd, metric = "neg_log10_p")
plot_ibd_tugofwar(ibd, group = "Tanzania")
plot_ibd_pairwise_group_heatmap(ibd, trans = "log2")   # log2 fill reads best for IBD
```

The genome-wide plots share a few options:

- **Colour scale** (`plot_ibd_pairwise_group_heatmap`, `plot_pairwise_ibd_for_genes`):
  `trans` (`"log2"`, `"sqrt"`, …), a custom `colors` ramp, `limits = c(lo, hi)`
  (extremes squished so a few high values don't crush the scale), or a full
  `fill_scale` override. The default is a light single-hue ramp.
- **Skip chromosomes**: `chroms = c("7", "13")` keeps only those, or
  `skip_chr = "1"` drops them — the rest are re-laid-out contiguously.
- **Highlight genes**: gene positions *and* display names come from the `genes`
  track you pass to `ibd_results()` — a data frame of `name`, `chr`, `start`, `end`
  (the bundled [`PF_EXAMPLE_DRUG_GENES`] is one). The Manhattan, tug-of-war, and region
  heatmap draw a reference line at each gene; `highlight_genes = c("pfcrt", "pfdhps")`
  selects which to show (case-insensitive) and `label_genes = TRUE` labels them (top
  panel only, just outside the plot). The label text is the track's `name`, so set it
  to whatever you want displayed (`"CRT"` vs `"pfcrt"`) by passing your own track:

```r
my_genes <- data.frame(name = c("CRT", "DHPS"), chr = c("7", "8"),
                       start = c(403222, 548200), end = c(406317, 550616))
ibd <- ibd_results(per_snp_group = "...", selection = "...", genes = my_genes)
plot_selection_manhattan(ibd, chroms = c("7", "8"),
                         highlight_genes = c("CRT", "DHPS"), label_genes = TRUE)
```

On your own data, point `ibd_results()` at the tables the Python `plasgenomicsutils
ibd` tools write:

```r
ibd <- ibd_results(
  per_snp_group  = "ibd_analysis.per_snp_per_group.tsv.gz",
  pairwise_group = "ibd_analysis.per_snp_pairwise_group.tsv.gz",
  selection       = "ibd_selection.per_group.selection_stats.tsv.gz",
  threshold       = "ibd_selection.per_group.threshold.txt",
  reference       = "pf3d7"
)
save_plot("ibd_manhattan.pdf", plot_ibd_sharing_manhattan(ibd), width = 9, height = 4)
```

`save_plot()` wraps `ggplot2::ggsave()` and, for `.pdf` output, defaults to the cairo
PDF device (better font embedding), falling back to the standard `pdf` device where
cairo is unavailable or unreliable (e.g. Windows). Force a device with `device =`, or
use `pdf_device()` directly with `ggsave()`.

It also **sizes the canvas to the drawing**. Plots with a locked panel shape — the IBD
networks and the gene triangles both use `coord_fixed()` — only fill a canvas of one
particular aspect ratio, and on any other shape the remainder becomes blank margin. Supply
one of `width` / `height` and the other is computed from the built plot's panel ratio plus
the inches its titles, legends and margins actually need; supply neither and both are worked
out; supply both and they are used verbatim. `fit = FALSE` disables it. Plots with a free
coordinate system (the Manhattans, tug-of-war, group heatmap) are unaffected — any canvas
shape is legitimate for them, so their attached sizes stand.

Drug-gene triangles read a `genes` track (`name`, `chr`, `start`, `end`) passed
to `ibd_results()`; a SNP belongs to a gene when its position falls in the gene
interval:

```r
ibd <- ibd_results(pairwise_group = "...pairwise_group.tsv.gz",
                   genes = "drug_resistance_genes.tsv")
plot_pairwise_ibd_for_genes(ibd)
```

## Development

```r
devtools::load_all()
devtools::test()
devtools::document()
```

`scripts/check.sh` runs everything CI runs, so a pull request does not have to be the thing
that tells you `_pkgdown.yml` names a topic that no longer exists or that `man/` is behind
the roxygen comments:

```bash
scripts/check.sh          # + R CMD check, a couple of minutes
scripts/check.sh --fast   # roxygen freshness, pkgdown config and testthat, under a minute
```

`--fast` is the loop between edits. It checks that `man/` and `NAMESPACE` match the roxygen
comments (CI checks whatever was *pushed*, so a forgotten `document()` fails there and
nowhere else), runs `pkgdown::check_pkgdown()`, and runs the test suite — leaving only
`R CMD check` for the full run.

## License

GPL-3.
