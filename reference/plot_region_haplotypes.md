# Genotypes over one region, clustered by sample

A genotype heatmap for a single interval: one row per sample, one column
per SNP, with the samples clustered and a dendrogram beside them, and a
gene track underneath. Splitting the rows by a metadata column fixes the
blocks and clusters *within* each one, so a haplotype shared across a
group shows up as a solid band rather than being scattered by a
genome-wide ordering.

## Usage

``` r
plot_region_haplotypes(
  x,
  region,
  split = NULL,
  annotations = NULL,
  genotypes = NULL,
  samples = NULL,
  prefer = c("index", "full"),
  spacing = c("even", "genomic", "gapped"),
  cluster = TRUE,
  dendrogram = TRUE,
  dend_width = 0.15,
  border = TRUE,
  border_colour = "grey45",
  allele = NULL,
  mark_snps = NULL,
  mark_colour = "#B2182B",
  genes = NULL,
  gene_track = NULL,
  gene_label_angle = 0,
  pad = 0,
  min_span = 0,
  max_snps = 2000,
  snp_width = NULL,
  gap_unit = NULL,
  gap_max = 10,
  colours = NULL,
  na_colour = "grey85",
  show_sample_names = NULL,
  reference = DEFAULT_REFERENCE,
  annotation_colours = NULL,
  additional_genotypes = NULL,
  border_color = NULL,
  colors = NULL,
  na_color = NULL,
  annotation_colors = NULL,
  gene_colours = NULL,
  gene_colors = NULL
)
```

## Arguments

- x:

  A
  [PopStructure](https://nickjhathaway.github.io/plasgenomicsutilsR/reference/PopStructure.md)
  object (its genotypes supply the calls, its metadata the split).

- region:

  The interval to draw: a gene name from `genes`, a range
  (`"13:1,720,000-1,730,000"`), a whole chromosome, or a one-row data
  frame with chr/start/end.

- split:

  Optional metadata column(s) whose levels block the rows. Samples are
  clustered inside each block, and the blocks keep the column's level
  order – a factor's levels are honoured, so a `region` ordered
  geographically stays geographic. More than one column nests the blocks
  in the order given: `split = c("region", "PIN_variant")` makes one
  block per region, each divided by variant, with a strip per column and
  only the combinations that hold a sample drawn. Samples missing any of
  the columns are dropped with a message.

- annotations:

  Optional metadata columns to draw as coloured strips down the right,
  one column each, sharing the object's colour maps (see
  [`meta_colors()`](https://nickjhathaway.github.io/plasgenomicsutilsR/reference/meta_colors.md))
  so a level keeps the colour it has in the other plots. Each gets its
  own legend.

- genotypes:

  Optional alternative calls to draw: a genotype matrix (samples x SNPs
  with `chr:pos` column names), a
  [`load_genotypes()`](https://nickjhathaway.github.io/plasgenomicsutilsR/reference/load_genotypes.md)
  list, or another
  [PopStructure](https://nickjhathaway.github.io/plasgenomicsutilsR/reference/PopStructure.md).
  `NULL` (default) uses `x`'s own matrix. Metadata, grouping and the
  active sample set always come from `x`, so one pruned object can
  supply the annotations while the full panel supplies the calls – which
  is the combination this plot wants.

- samples:

  Optional sample ids to keep.

- prefer:

  Which of `x`'s panels to draw when `genotypes` is `NULL`. `"index"`
  (default) prefers an `allele_set` panel, then an `allele_index` one,
  so a multiallelic site keeps one state per allele and a mixed call
  keeps its identity, falling back to the full biallelic dosage panel.
  `"full"` forces that dosage panel, which shows a mix only as a generic
  "mixed" and collapses multiallelic identity.

- spacing:

  `"even"` (default) gives every SNP equal width; `"genomic"` places
  each at its real coordinate; `"gapped"` keeps the equal widths and
  inserts blank columns for empty stretches of genome, so distance is
  visible without the SNPs shrinking.

- cluster:

  Cluster the samples (default `TRUE`). `FALSE` keeps them in the order
  they arrive, which is worth doing when the metadata order is the
  point.

- dendrogram:

  Draw the dendrogram beside the rows (needs `cluster`).

- dend_width:

  Width of the dendrogram panel, as a fraction of the heatmap's.

- border:

  Outline every call (default `TRUE`), which is what makes single SNPs
  readable as cells rather than a wash of colour.

- border_colour, border_color:

  Colour of that outline.

- allele:

  Which allele the dosages count, `"alt"` or `"ref"`. `NULL` (default)
  asks the object; if it does not record it, alt is assumed and a
  message says so. The two are indistinguishable from the matrix, and
  getting it backwards mislabels every call.

- mark_snps:

  Optional SNPs to mark with a vertical line: `chr:pos` ids, bare
  positions, a gene name from `genes`, or an interval table with
  `start`/`end` (and `chr`) – every SNP inside each interval is marked,
  so an
  [`aa_intervals()`](https://nickjhathaway.github.io/plasgenomicsutilsR/reference/aa_intervals.md)
  codon table can be passed straight in without converting its
  coordinates.

- mark_colour:

  Colour for those lines.

- genes:

  Gene table for the track and for resolving names (e.g.
  [PF3D7_GENES](https://nickjhathaway.github.io/plasgenomicsutilsR/reference/PF3D7_GENES.md)).

- gene_track:

  Draw the gene track under the heatmap (default `TRUE` when `genes` is
  given). Under `"even"` spacing the boxes are mapped onto the SNP
  columns they cover, so the track still says which columns sit in which
  gene.

- gene_label_angle:

  Rotation for the gene names, in degrees; `45` or `90` keeps long
  systematic ids from colliding.

- pad, min_span:

  Context around `region`, as in
  [`plot_ibd_locus()`](https://nickjhathaway.github.io/plasgenomicsutilsR/reference/plot_ibd_locus.md):
  one value pads both sides, two the left and the right (named `left` /
  `right` if you like).

- max_snps:

  Refuse to draw more than this many columns (default 2000). A window
  with thousands of SNPs is unreadable as tiles; narrow it rather than
  have it silently thinned.

- snp_width:

  Width of each mark under `"genomic"` spacing, in base pairs. `NULL`
  (default) uses 0.5% of the window, wide enough to see and narrow
  enough to leave the gaps between SNPs visible.

- gap_unit, gap_max:

  Under `"gapped"` spacing, base pairs of empty genome per blank column
  and the most blank columns any one gap may claim (default `10`).
  `gap_unit` defaults to `NULL`, a fiftieth of the window; lower it to
  exaggerate distance, raise it to play it down. `gap_max` stops a
  single desert from squeezing every SNP into the margin.

- colours, colors:

  Named fill colours for `reference` / `mixed` / `alternate`, and for
  any state an `additional_genotypes` marker contributes.

- na_colour, na_color:

  Fill for missing calls.

- show_sample_names:

  Label the rows. `NULL` (default) labels them when there are at most 40
  samples.

- reference:

  Reference id, used when `region` names a whole chromosome.

- annotation_colours, annotation_colors:

  Per-annotation palettes, as a named list
  (`list(region = c(north = "#1B9E77", south = "grey60"))`). Named
  colours override those levels and leave the rest of that annotation's
  shared map alone, so recolouring one level does not mean respelling
  all of them; an unnamed vector is taken in level order. Only this plot
  changes – `PopStructure$set_colors()` is still the way to move a
  colour everywhere at once, which is what keeps a level looking the
  same across figures.

- additional_genotypes:

  Optional VCF/BCF path(s) holding markers the genotype matrix cannot
  express. A dosage counts copies of one allele, so a site with three
  alleles collapses every non-reference call to the same number – which
  is why such sites are usually dropped from a callset in the first
  place. Markers given here are read as the **set of alleles** each
  sample carries, so `reference`, `alternate 1`, `alternate 2` and the
  mixed states between them stay distinct. Needs `bcftools` on `PATH`;
  samples are matched by name, and a position already in the genotypes
  is replaced with the richer allele-set form read here (a dosage column
  cannot keep two alternates apart). Only the states that actually occur
  are added to the legend: the full enumeration of a triallelic site is
  seven, and most of them are ordinarily empty.

- gene_colours, gene_colors:

  Fill colours for chosen genes in the track, as a named vector
  (`c(pfcrt = "red")`). A name is matched to `genes`' `name` column
  ignoring case, or to its `gene_id` column, so
  `c(PF3D7_0709000 = "red")` works too. Genes not named stay the usual
  dark grey. A name that is in `genes` but outside the window is ignored
  quietly; one that is not in `genes` at all is reported, since that is
  usually a typo.

## Value

A patchwork of the dendrogram, heatmap and gene track, or a plain ggplot
when neither of those two is drawn.

## Details

The genotypes should be the **full** panel, not an LD-pruned one.
Pruning keeps one SNP out of each correlated run, and a correlated run
is what a shared haplotype is – so a pruned panel shows fewer SNPs,
chosen to be as uncorrelated as possible, and the blocks come out
thinner than they are. Build the object with
`load_genotypes(prune = FALSE)` for this plot and keep the pruned one
for PCA / UMAP / admixture, where pruning is what you want; the plot
says so when the object records that it was pruned.

`spacing` decides what the horizontal axis means, and the three answers
show different things. `"even"` gives every SNP the same width, which is
how the haplotype structure is easiest to read but says nothing about
distance. `"genomic"` puts each SNP at its real coordinate, so a dense
cluster of SNPs looks dense – correct about position, but sparse
stretches become wide empty bands, and SNPs closer together than one
mark width merge into a single block that cannot be told from one wide
SNP.

`"gapped"` is the middle ground: every SNP keeps a full readable column
as under `"even"`, and an empty stretch of genome buys blank columns –
one per `gap_unit`, up to `gap_max` for any single gap. A desert then
reads as a visible gap instead of vanishing, without a long one taking
over the panel. `gap_unit` defaults to a fiftieth of the window, so
ordinary spacing between SNPs costs nothing and only a stretch
noticeably emptier than the rest opens up. The cap is what keeps it a
compression rather than a coordinate: distances come out ordered and
roughly proportional, not to scale, so read it for "there is a lot of
nothing here", not for how much.

It also gives the gene track somewhere to draw. Under `"even"` a gene
with no genotyped SNP has no columns and is dropped from the track with
a message; under `"gapped"` the blank columns are real space, so a gene
sitting in a desert still appears, in about the right place.

Either way a SNP is only ever drawn over the genes it really falls in.
Under `"even"` the axis counts SNPs, so a gene's box is exactly the
columns it holds: its width says how many SNPs are in it, **not** how
long it is, and a gene with no genotyped SNP in the window has no width
at all and is left off the track with a message. (Interpolating genomic
bounds onto a SNP-index axis instead puts each gene edge at a fractional
column, and since a tile occupies a whole column, a SNP just outside a
gene ends up drawn over it.) Under `"genomic"` the boxes are true
extents and it is the fixed-width SNP marks that are clipped, so a mark
near a gene edge stops there rather than reaching into its neighbour.

## Examples

``` r
ps <- example_pop_structure(umap = FALSE)
plot_region_haplotypes(ps, "pfcrt", split = "country", pad = 20000,
                       genes = PF_EXAMPLE_DRUG_GENES)
```
