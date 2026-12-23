# UMAP scatter plot

UMAP scatter plot

## Usage

``` r
plot_umap(
  x,
  colour = NULL,
  colors = NULL,
  point_size = 1.6,
  point_alpha = 0.8,
  legend_point_size = 3,
  point_border = NULL,
  point_stroke = 0.3,
  legend_title = NULL,
  shape = NULL,
  shapes = NULL,
  na_shape = .NA_SHAPE,
  color = NULL,
  colours = NULL
)
```

## Arguments

- x:

  A `pop_structure` object (built with `umap = TRUE`) or a
  [PopStructure](https://nickjhathaway.github.io/plasgenomicsutilsR/reference/PopStructure.md).

- colour, color:

  Metadata column to colour points by (needs `meta`).

- colors, colours:

  Optional named `level -> colour` vector for the colour scale (e.g.
  from
  [`meta_colors()`](https://nickjhathaway.github.io/plasgenomicsutilsR/reference/meta_colors.md));
  a `PopStructure` supplies its stored map.

- point_size, point_alpha:

  Point aesthetics.

- legend_point_size:

  Size of the coloured dots in the legend (default `3`, larger than the
  plotted points so the key is easy to read); `NULL` leaves it as-is.

- point_border:

  Outline colour for each point (e.g. `"black"`), or `NULL` (default)
  for unoutlined points. Outlined points use shape 21, so the categories
  drive `fill` rather than `colour`.

- point_stroke:

  Outline width (default `0.3`); ignored when `point_border` is `NULL`.

- legend_title:

  Title for the colour legend (default: the `colour` column name).

- shape:

  Metadata column to give points a shape by, independent of `colour`, so
  two groupings (say region and collection year) can be read off one
  embedding.

- shapes:

  Values for the shape scale, named (`level -> shape`, any subset) or
  positional; levels left out take the default palette, solid marks
  first.

- na_shape:

  Shape for a sample with no value in `shape` (default `1`, a hollow
  circle, which no palette level uses).

  With `point_border` set, the colour moves to the fill and only shapes
  21-25 have one, so `shapes` must then be given from 21-25 (and
  `na_shape` too, if any sample has no value) – the same rule as
  [`plot_ibd_pair_network()`](https://nickjhathaway.github.io/plasgenomicsutilsR/reference/plot_ibd_pair_network.md)'s
  `border`.

## Value

A ggplot object.

## Examples

``` r
ps <- example_pop_structure(umap = FALSE)
ps$run_umap(pca_components = 5)
plot_umap(ps, colour = "country")

plot_umap(ps, colour = "country", shape = "country")
```
