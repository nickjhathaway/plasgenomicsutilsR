# Sample pairs sharing IBD over each gene

An adjacency list of the pairs that are IBD across one or more genes:
one row per sample pair x IBD block x gene, saying how much of the gene
the block covers. Pairs with no IBD over a gene are simply absent – use
[`gene_ibd_overlap()`](https://nickjhathaway.github.io/plasgenomicsutilsR/reference/gene_ibd_overlap.md)
when you need the denominator (all pairs compared) rather than just the
sharing ones.

## Usage

``` r
gene_ibd_pairs(
  x,
  genes = NULL,
  within = 0,
  sharing = c("overlap", "complete"),
  add_meta_cols = NULL,
  meta = NULL
)
```

## Arguments

- x:

  An
  [IbdResults](https://nickjhathaway.github.io/plasgenomicsutilsR/reference/IbdResults.md)
  built with `blocks =`.

- genes:

  Gene names from the object's track (default all), or a gene-interval
  data frame (`name`, `chr`/`chrom`, `start`, `end`). Several genes come
  back in one table.

- within:

  Pad each gene interval by this many bp on both sides when deciding
  whether a block overlaps it (default `0`). Coverage is always measured
  against the gene's own span, so a block that reaches only into the
  padding covers `0`.

- sharing:

  Which blocks make it into the table, and so which edges the clusters
  are built from – the same choice
  [`plot_ibd_network()`](https://nickjhathaway.github.io/plasgenomicsutilsR/reference/plot_ibd_network.md)
  and
  [`add_ibd_clusters()`](https://nickjhathaway.github.io/plasgenomicsutilsR/reference/add_ibd_clusters.md)
  offer:

  `"overlap"`

  :   (default) every block that touches the gene, whether it spans the
      whole of it or only part – so the table holds both `coverage`
      values.

  `"complete"`

  :   only blocks that span the whole gene, so every row has
      `coverage == "complete"` and `gene_cluster_id` is the
      complete-sharing clustering.

  Filtering here is not the same as filtering the returned table: the
  clusters are recomputed over the blocks that survive, whereas
  `subset(pairs, coverage == "complete")` keeps cluster ids that partial
  blocks helped merge. With `within > 0` `"complete"` asks the block to
  span the *padded* interval, matching
  [`plot_ibd_network()`](https://nickjhathaway.github.io/plasgenomicsutilsR/reference/plot_ibd_network.md);
  `coverage` is still measured against the gene alone, so a few
  `coverage == "complete"` rows can fall outside it. The two rules
  coincide at the default `within = 0`.

- add_meta_cols:

  Metadata columns to attach to both ends of each pair. Each `col`
  becomes `sample1_col` and `sample2_col`, in the order asked for – so a
  sharing pair can be read as within- or between-group without a second
  join. A sample missing from `meta` gets `NA`; factor columns keep
  their level order.

- meta:

  Sample metadata for `add_meta_cols`; taken from `x` when it carries
  one.

## Value

A tibble with one row per pair x block x gene:

- `sample1`, `sample2`:

  the IBD pair, ordered so `sample1 < sample2`.

- `chr`:

  chromosome of the block and gene.

- `block_start`, `block_end`:

  the IBD segment, 0-based half-open.

- `gene`, `name`, `gene_id`:

  gene labels (`gene` is unique, see
  [`gene_ibd_overlap()`](https://nickjhathaway.github.io/plasgenomicsutilsR/reference/gene_ibd_overlap.md)).

- `gene_start`, `gene_end`:

  the gene interval, 0-based half-open.

- `coverage`:

  `"complete"` when the block spans the whole gene, else `"partial"`.

- `covered_start`, `covered_end`:

  the covered portion of the gene – the gene's own bounds when
  `coverage` is `"complete"`.

- `gene_cluster_id`, `gene_cluster_size`:

  single-linkage cluster of samples sharing at this gene, and how many
  samples are in it. A sample joins a cluster if it shares with **any**
  member, so a chain of pairs is one cluster even where its ends never
  share directly. The edges are exactly the rows in the table, i.e.
  whichever blocks `sharing` selected: under the default `"overlap"`
  partial blocks merge clusters too, so the ids match the components
  `plot_ibd_network(sharing = "overlap")` draws and **not** those of
  `sharing = "complete"`. Filtering the returned table by `coverage`
  does not recompute them – ask for `sharing = "complete"` (or
  re-cluster the filtered pairs yourself) rather than reading these
  columns off a filtered subset. Ids run largest first, so `1` is the
  biggest group at that gene; they are per gene, so cluster 1 at `pfcrt`
  and cluster 1 at `pfdhps` are unrelated.

- `covered_bp`, `percent_covered`:

  width of that portion, and it as a percentage of the gene's length.

plus a pair of columns for each of `add_meta_cols`.

## Details

A pair appears more than once for a gene only if it has several separate
IBD segments spanning it.

## See also

[`gene_ibd_overlap()`](https://nickjhathaway.github.io/plasgenomicsutilsR/reference/gene_ibd_overlap.md)
for the per-group-pair fractions,
[plasgenomicsutilsR-coordinates](https://nickjhathaway.github.io/plasgenomicsutilsR/reference/plasgenomicsutilsR-coordinates.md)
for the interval convention.

## Examples

``` r
if (FALSE) { # \dontrun{
ibd <- ibd_results(blocks = "hmm.txt", genes = PF_EXAMPLE_DRUG_GENES)
pairs <- gene_ibd_pairs(ibd, genes = c("pfcrt", "pfdhps"))
subset(pairs, coverage == "complete")   # rows only: gene_cluster_id still the overlap one

# the whole-gene sharers, with clusters built from just those blocks
whole <- gene_ibd_pairs(ibd, genes = "pfcrt", sharing = "complete")

# labelled with where each end came from, to split sharing within a site from between
p <- gene_ibd_pairs(ibd, genes = "pfcrt", add_meta_cols = "region")
table(within_region = p$sample1_region == p$sample2_region)
} # }
```
