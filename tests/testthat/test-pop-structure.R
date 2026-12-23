# Population structure: the PopStructure R6 workspace (PCA/UMAP/admixture), the
# shared colour map, variance-based PC selection, sNMF caching, and the plots.
# The heavy analysis packages are optional, so each test skips when they're absent.

test_that("example_pop_structure returns a PopStructure over the public fixture", {
  ps <- example_pop_structure(umap = FALSE)
  expect_s3_class(ps, "PopStructure")
  expect_length(ps$get_samples(), 60)
  expect_true(nrow(ps$pca_variance()) > 0)
  expect_s3_class(ps$prcomp(), "prcomp")
  expect_true(all(c("sample", "country") %in% names(ps$get_meta())))
  expect_setequal(unique(ps$get_meta()$country), c("Ghana", "Cambodia"))
})

test_that("colour maps are shared and stable across metadata levels", {
  cols <- meta_colors(data.frame(sample = 1:4, region = c("B", "A", "A", "B")))
  expect_named(cols, "region")
  expect_named(cols$region, c("A", "B"))            # sorted level order
  ps <- example_pop_structure(umap = FALSE)
  cc <- ps$get_colors()$country
  expect_setequal(names(cc), c("Cambodia", "Ghana"))
  # overrides win
  ov <- meta_colors(data.frame(sample = 1:2, region = c("A", "B")),
                    overrides = list(region = c(A = "#123456")))
  expect_equal(unname(ov$region["A"]), "#123456")
})

test_that("n_pcs_for_variance accepts proportion and percent", {
  ps <- example_pop_structure(umap = FALSE)
  p50 <- n_pcs_for_variance(ps$prcomp(), 0.5)
  expect_identical(p50, n_pcs_for_variance(ps$prcomp(), 50))   # percent == proportion
  expect_true(p50 >= 1 && p50 <= nrow(ps$pca_variance()))
  # fewer PCs for a smaller target
  expect_true(n_pcs_for_variance(ps$prcomp(), 0.1) <= p50)
})

test_that("run_umap accepts a variance fraction and the scatter plots build", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("uwot")
  ps <- example_pop_structure(umap = FALSE)
  ps$run_umap(pca_components = 0.5)        # PCs covering 50% of variance
  expect_equal(nrow(ps$umap_df()), 60)
  expect_s3_class(ps$plot_pca(colour = "country"), "ggplot")
  expect_s3_class(ps$plot_umap(colour = "country"), "ggplot")
  g <- ggplot2::ggplot_build(ps$plot_pca(colour = "country"))
  expect_true(length(g$data) >= 1)
})

test_that("subset by samples and by metadata narrows the active set", {
  ps <- example_pop_structure(umap = FALSE)
  gh <- ps$subset(country = "Ghana")
  expect_length(gh$get_samples(), 30)
  expect_setequal(unique(gh$get_meta()$country), "Ghana")
  expect_length(ps$get_samples(), 60)     # original untouched
  two <- ps$subset(samples = ps$get_samples()[1:2])
  expect_length(two$get_samples(), 2)
  expect_equal(nrow(two$pca_scores()), 2)
})

test_that("drop_samples removes named samples, after the other filters", {
  ps <- example_pop_structure(umap = FALSE)
  ids <- ps$get_samples()

  less <- ps$subset(drop_samples = ids[1:2])
  expect_length(less$get_samples(), length(ids) - 2)
  expect_false(any(ids[1:2] %in% less$get_samples()))
  expect_equal(nrow(less$genotype()), length(ids) - 2)
  expect_length(ps$get_samples(), length(ids))    # original untouched

  # applied to what the metadata filter left, not to the whole object
  gh <- ps$subset(country = "Ghana")$get_samples()
  expect_length(ps$subset(country = "Ghana", drop_samples = gh[1])$get_samples(),
                length(gh) - 1L)
  # a sample the filter already excluded is a no-op
  expect_length(ps$subset(country = "Ghana",
                          drop_samples = setdiff(ids, gh)[1])$get_samples(),
                length(gh))

  expect_warning(ps$subset(drop_samples = "not-a-sample"), "not in this object")
  expect_error(ps$subset(drop_samples = ids), "no samples")
})

test_that("a refit after subsetting is fit on the kept samples only", {
  ps_all <- example_pop_structure("africa", umap = FALSE)
  m <- ps_all$get_meta()
  victim <- m$sample[m$region == "East Africa"][3]

  out <- ps_all$subset(region = "East Africa", drop_samples = victim)$run_umap(
    pca_components = 0.1)
  n <- length(out$get_samples())
  expect_false(victim %in% out$get_samples())

  # PCA and UMAP are joint fits: the excluded samples must not be in them at all,
  # otherwise the kept samples are placed by reference to samples the caller dropped
  g <- out$genotype()
  scores <- out$pca_scores()
  expect_equal(nrow(scores), n)
  expect_identical(rownames(scores), out$get_samples())
  expect_equal(nrow(out$umap_df()), n)
  expect_setequal(out$umap_df()$sample, out$get_samples())
  expect_setequal(unique(as.character(out$get_meta()$region)), "East Africa")

  refit <- pop_structure(g, samples = rownames(g), n_pcs = ncol(scores), umap = FALSE)
  expect_equal(unname(scores[, 1]), unname(refit$pca[, 1]))

  # the object subsetted from keeps its own samples and its own (absent) embedding
  expect_length(ps_all$get_samples(), 258)
  expect_null(ps_all$umap_df())
})

test_that("plot_umap errors without a UMAP embedding", {
  testthat::skip_if_not_installed("ggplot2")
  mat <- matrix(stats::rbinom(20 * 40, 2, 0.4), nrow = 20)
  ps <- pop_structure(mat, umap = FALSE)
  expect_null(ps$umap)
  expect_error(plot_umap(ps), "no UMAP")
})

test_that("plot_umap shapes points by a second metadata column", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("uwot")
  ps <- example_pop_structure(umap = FALSE)
  ps$run_umap(pca_components = 5)
  meta <- ps$get_meta()
  meta$batch <- rep(c("b2", "b10", NA), length.out = nrow(meta))
  ps$add_meta(meta)
  shape_of <- function(p) {
    sc <- p$scales$get_scales("shape")
    list(name = sc$name, limits = sc$get_limits(), na = sc$na.value)
  }

  # levels in natural order, the network palette, the network's NA shape
  p <- ps$plot_umap(colour = "country", shape = "batch")
  s <- shape_of(p)
  expect_equal(s$name, "batch")
  expect_equal(s$limits, c("b2", "b10"))
  expect_equal(s$na, 1L)
  pts <- ggplot2::layer_data(p)
  expect_setequal(unique(pts$shape), c(16, 17, 1))
  expect_setequal(unique(pts$colour[pts$shape == 1]), unique(pts$colour))   # still coloured

  # shape without colour; named partial shapes; a shape-only plot keeps a single colour
  expect_s3_class(plot_umap(ps, shape = "batch"), "ggplot")
  pts <- ggplot2::layer_data(plot_umap(ps, shape = "batch", shapes = c(b10 = 15)))
  expect_setequal(unique(pts$shape), c(16, 15, 1))

  # a clashing na_shape is flagged, as in the networks
  expect_warning(plot_umap(ps, shape = "batch", na_shape = 16), "also used by b2")

  # border: 21-25 only, na_shape included when something is NA
  expect_error(plot_umap(ps, colour = "country", shape = "batch", point_border = "black"),
               "needs `shapes` given as values from 21-25")
  expect_error(plot_umap(ps, colour = "country", shape = "batch", point_border = "black",
                         shapes = c(21, 22)), "`na_shape` in 21-25")
  p <- plot_umap(ps, colour = "country", shape = "batch", point_border = "black",
                 shapes = c(21, 22), na_shape = 24)
  pts <- ggplot2::layer_data(p)
  expect_setequal(unique(pts$shape), c(21, 22, 24))
  expect_setequal(unique(pts$colour), "black")
  expect_length(unique(pts$fill), 2)                                  # the country fill

  expect_error(plot_umap(ps, shape = "nope"), "columns available: .*batch")
})

test_that("admixture_order is a stable within-group ordering", {
  q <- matrix(c(0.9, 0.1, 0.85, 0.15, 0.2, 0.8, 0.1, 0.9), ncol = 2, byrow = TRUE)
  rownames(q) <- paste0("s", 1:4)
  meta <- data.frame(sample = paste0("s", 1:4), pop = c("A", "A", "B", "B"))
  ord <- admixture_order(q, meta = meta, group = "pop")
  expect_setequal(ord, rownames(q))
  expect_identical(admixture_order(q, meta = meta, group = "pop"), ord)   # deterministic
})

test_that("plot_admixture builds from a bare Q, with grouping and a group strip", {
  testthat::skip_if_not_installed("ggplot2")
  q <- matrix(c(0.8, 0.2, 0.3, 0.7, 0.9, 0.1, 0.4, 0.6), ncol = 2, byrow = TRUE)
  rownames(q) <- paste0("s", 1:4)
  expect_s3_class(plot_admixture(q), "ggplot")
  meta <- data.frame(sample = paste0("s", 1:4), pop = c("A", "A", "B", "B"))
  expect_s3_class(plot_admixture(q, meta = meta, group = "pop"), "ggplot")
  testthat::skip_if_not_installed("ggnewscale")
  cols <- meta_colors(meta)$pop
  p <- plot_admixture(q, meta = meta, group = "pop", group_bar = TRUE,
                      group_colours = cols)
  expect_s3_class(p, "ggplot")
})

test_that("the group strip is one colour per facet (not repeated across facets)", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("ggnewscale")
  set.seed(1)
  q <- matrix(stats::runif(60), ncol = 3); rownames(q) <- paste0("s", 1:20)
  meta <- data.frame(sample = rownames(q), region = rep(c("A", "B"), each = 10))
  p <- plot_admixture(q, meta = meta, group = "region", group_bar = TRUE, border = FALSE)
  b <- ggplot2::ggplot_build(p)
  strip <- Filter(function(d) "fill" %in% names(d) && any(abs(d$y - 1.06) < 1e-6), b$data)[[1]]
  per_panel <- tapply(strip$fill, strip$PANEL, function(f) length(unique(f)))
  expect_true(all(per_panel == 1))                    # each facet shows only its own colour
})

test_that("admixture bars are bordered by default and the border toggles off", {
  testthat::skip_if_not_installed("ggplot2")
  q <- matrix(stats::runif(2 * 10), ncol = 2); rownames(q) <- paste0("s", 1:10)
  bar_colour <- function(p) {
    d <- ggplot2::ggplot_build(p)$data[[which(vapply(ggplot2::ggplot_build(p)$data,
      function(x) "ymin" %in% names(x), logical(1)))[1]]]
    unique(d$colour)
  }
  expect_equal(bar_colour(plot_admixture(q)), "black")               # default: black borders
  expect_equal(bar_colour(plot_admixture(q, border_colour = "grey30")), "grey30")
  expect_true(all(is.na(bar_colour(plot_admixture(q, border = FALSE)))))   # toggled off
})

test_that("run_snmf caches: a second identical call reuses the project", {
  testthat::skip_if_not_installed("LEA")
  cache <- tempfile("snmf_cache_")
  dir.create(cache)
  geno <- list(genotype = readRDS(system.file("extdata",
    "pop_structure_ghana_cambodia.rds", package = "plasgenomicsutilsR"))$genotype)
  geno$sample.id <- rownames(geno$genotype)
  fit1 <- run_snmf(geno, K = 1:3, rep = 2, cpu = 1, cache_dir = cache)
  proj_files <- list.files(cache, pattern = "\\.snmfProject$")
  fit2 <- run_snmf(geno, K = 1:3, rep = 2, cpu = 1, cache_dir = cache)
  # no new project created on the cached re-run
  expect_equal(list.files(cache, pattern = "\\.snmfProject$"), proj_files)
  expect_s3_class(fit1, "snmf_fit")
  expect_true(snmf_best_k(fit2) %in% 1:3)
})

test_that("the PopStructure sNMF path recovers structure across the two countries", {
  testthat::skip_if_not_installed("LEA")
  ps <- example_pop_structure(umap = FALSE)
  ps$run_snmf(K = 1:4, rep = 3, cpu = 1)
  bk <- ps$best_k()
  expect_true(bk %in% 1:4)
  q <- ps$q(bk)
  expect_equal(nrow(q), 60)
  expect_equal(rownames(q), ps$get_samples())
  testthat::skip_if_not_installed("ggplot2")
  ord <- admixture_order(q, meta = ps$get_meta(), group = "country")
  expect_s3_class(ps$plot_admixture(K = bk, group = "country", sample_order = ord),
                  "ggplot")
})

test_that("the richer 'africa' example loads with multi-region metadata", {
  ps <- example_pop_structure("africa", umap = FALSE)
  expect_s3_class(ps, "PopStructure")
  expect_length(ps$get_samples(), 258)
  m <- ps$get_meta()
  expect_true(all(c("sample", "country", "site", "region") %in% names(m)))
  expect_setequal(unique(m$country), c("DRC", "Kenya", "Tanzania", "Uganda"))
  expect_true(length(unique(m$site)) >= 6)
  expect_false(any(grepl("-Past", m$site)))     # the "-Past" tag was dropped
})

test_that("set_levels controls the order used across metadata and plots", {
  ps <- example_pop_structure("africa", umap = FALSE)
  ord <- c("Uganda_North", "Uganda_East", "Kenya_West", "Kenya_East",
           "Tanzania_West", "Tanzania_East", "Uganda_Northeast", "DRC")
  ps$set_levels("site", ord)
  expect_identical(levels(ps$get_meta()$site), ord)
  # colours are re-ordered to the new level order (same colour per level)
  expect_identical(names(ps$get_colors()$site), ord)
})

test_that("save() / load_pop_structure() round-trips the workspace", {
  ps <- example_pop_structure(umap = FALSE)
  f <- tempfile(fileext = ".rds")
  ps$save(f)
  ps2 <- load_pop_structure(f)
  expect_s3_class(ps2, "PopStructure")
  expect_equal(ps2$get_samples(), ps$get_samples())
  expect_equal(ps2$pca_scores(), ps$pca_scores())
  expect_equal(ps2$get_colors(), ps$get_colors())
  # loading a non-PopStructure object errors clearly
  g <- tempfile(fileext = ".rds"); saveRDS(list(1, 2), g)
  expect_error(load_pop_structure(g), "does not contain a PopStructure")
})

test_that("plot_structure_figure composes UMAP + admixture in one object", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("patchwork")
  testthat::skip_if_not_installed("uwot")
  testthat::skip_if_not_installed("LEA")
  ps <- example_pop_structure(umap = TRUE)          # ghana/cambodia, fast
  ps$run_snmf(K = 1:3, rep = 2, cpu = 1)
  fig <- plot_structure_figure(ps, group = "country", orientation = "vertical")
  expect_s3_class(fig, "patchwork")
  expect_true(is.numeric(attr(fig, "width")) && is.numeric(attr(fig, "height")))
  # horizontal orientation and a custom row layout both build
  figh <- ps$plot_figure(group = "country", orientation = "horizontal",
                         rows = list("Ghana", "Cambodia"))
  expect_s3_class(figh, "patchwork")
})

test_that("the old run_ld_prune() name still reaches load_genotypes(), with a warning", {
  testthat::skip_if_not_installed("SNPRelate")
  testthat::skip_if_not_installed("gdsfmt")
  set.seed(11)
  hdr <- c("##fileformat=VCFv4.2", "##contig=<ID=chr1,length=100000>",
           '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">',
           paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
                   "FORMAT", sprintf("s%d", 1:6)), collapse = "\t"))
  body <- vapply(1:40, function(i) paste(c("chr1", i * 100, ".", "A", "T", ".", ".", ".",
    "GT", sample(c("0/0", "0/1", "1/1"), 6, replace = TRUE)), collapse = "\t"), character(1))
  vcf <- tempfile(fileext = ".vcf")
  writeLines(c(hdr, body), vcf)

  expect_warning(old <- run_ld_prune(vcf, gds = tempfile(fileext = ".gds"), prune = FALSE),
                 "renamed to `load_genotypes\\(\\)`")
  new <- load_genotypes(vcf, gds = tempfile(fileext = ".gds"), prune = FALSE)
  expect_equal(old$genotype, new$genotype)         # the deprecation is name-only
  expect_equal(old$sample.id, new$sample.id)
})

test_that("load_genotypes converts a VCF and returns a genotype matrix", {
  testthat::skip_if_not_installed("SNPRelate")
  testthat::skip_if_not_installed("gdsfmt")
  set.seed(9)
  n_s <- 8; n_v <- 60
  hdr <- c("##fileformat=VCFv4.2", "##contig=<ID=chr1,length=100000>",
           '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">',
           paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
                   "FORMAT", sprintf("s%d", seq_len(n_s))), collapse = "\t"))
  gts <- c("0/0", "0/1", "1/1")
  body <- vapply(seq_len(n_v), function(i) {
    g <- sample(gts, n_s, replace = TRUE)
    paste(c("chr1", i * 100, ".", "A", "T", ".", ".", ".", "GT", g), collapse = "\t")
  }, character(1))
  vcf <- tempfile(fileext = ".vcf")
  writeLines(c(hdr, body), vcf)
  res <- load_genotypes(vcf, gds = tempfile(fileext = ".gds"))
  expect_true(is.matrix(res$genotype))
  expect_equal(nrow(res$genotype), n_s)
  expect_length(res$sample.id, n_s)
})

test_that("group factor levels drive the order of every output", {
  testthat::skip_if_not_installed("ggplot2")
  set.seed(3)
  n <- 24
  meta <- data.frame(sample = paste0("s", 1:n),
                     site = rep(c("Delta", "Alpha", "Charlie"), each = n / 3),
                     stringsAsFactors = FALSE)
  want <- c("Delta", "Charlie", "Alpha")            # deliberately not alphabetical
  meta$site <- factor(meta$site, levels = want)
  q <- matrix(runif(n * 3), nrow = n, dimnames = list(meta$sample, paste0("K", 1:3)))
  q <- q / rowSums(q)

  facets <- function(p) as.character(ggplot2::ggplot_build(p)$layout$layout$site)
  # the group colour bar used to force alphabetical facets by carrying a character column
  expect_equal(facets(plot_admixture(q, meta$sample, meta, "site")), want)
  expect_equal(facets(plot_admixture(q, meta$sample, meta, "site", group_bar = TRUE)), want)

  # sample sweep follows the levels too
  ord <- admixture_order(q, meta$sample, meta, "site")
  site_of <- stats::setNames(as.character(meta$site), meta$sample)
  expect_equal(unique(site_of[ord]), want)

  # samples outside the declared levels are dropped, but not silently
  meta2 <- meta
  meta2$site <- factor(as.character(meta2$site), levels = c("Delta", "Charlie"))
  expect_warning(admixture_order(q, meta2$sample, meta2, "site"), "no level")
})

test_that("diff heatmap follows group levels, exactly when unclustered", {
  testthat::skip_if_not_installed("ggplot2")
  set.seed(5)
  n <- 30
  meta <- data.frame(sample = paste0("s", 1:n),
                     site = factor(rep(c("Delta", "Alpha", "Charlie"), each = n / 3),
                                   levels = c("Delta", "Charlie", "Alpha")),
                     stringsAsFactors = FALSE)
  g <- matrix(rbinom(n * 40, 2, 0.4), nrow = n, dimnames = list(meta$sample, NULL))
  pd <- pop_diff(g, group = "site", meta = meta)
  expect_equal(rownames(pop_diff_matrix(pd)), levels(meta$site))
  # the axis positions, not the printed labels: the triangle blanks the label of its empty
  # last column (tested in test-jost-d.R), but every group keeps its place on the axis
  xo <- function(p) ggplot2::ggplot_build(p)$layout$panel_params[[1]]$x$get_limits()
  # unclustered follows the levels; clustered follows the clustering, which is the point
  expect_equal(xo(plot_diff_heatmap(pd, cluster = FALSE)), levels(meta$site))
  expect_setequal(xo(plot_diff_heatmap(pd)), levels(meta$site))
})

test_that("annotation colours follow the annotation's levels, not the axis order", {
  testthat::skip_if_not_installed("ggplot2")
  meta <- data.frame(site = c("S_a", "S_b", "S_c", "S_d"),
                     country = factor(c("Zed", "Alpha", "Zed", "Alpha"),
                                      levels = c("Zed", "Alpha")),
                     stringsAsFactors = FALSE)
  ord <- c("S_b", "S_d", "S_a", "S_c")          # as a clustering would order them
  ann <- .resolve_annotations("country", ord, "site", meta)
  expect_true(is.factor(ann$country))           # the column's factor must survive
  p <- .annotation_panel("country", ann$country, ord, NULL, 11)
  expect_equal(levels(p$data$value), c("Zed", "Alpha"))   # not the axis order Alpha, Zed

  meta$country <- c("c10", "c2", "c10", "c2")   # no factor -> natural sort
  a2 <- .resolve_annotations("country", ord, "site", meta)
  expect_equal(levels(.annotation_panel("country", a2$country, ord, NULL, 11)$data$value),
               c("c2", "c10"))
})

test_that("without a factor, group order is a natural sort", {
  expect_equal(.natural_sort(c("site10", "site2", "site1")), c("site1", "site2", "site10"))
  expect_equal(.levels_of(c("s10", "s2", "s1")), c("s1", "s2", "s10"))
  # a factor keeps its own order untouched
  expect_equal(.levels_of(factor(c("b", "a"), levels = c("b", "a"))), c("b", "a"))
  expect_equal(.natural_sort(c("chr10", "chrX", "chr2")), c("chr2", "chr10", "chrX"))
})

test_that("plot_snmf_cross_entropy reads an elbow table and marks the best K", {
  testthat::skip_if_not_installed("ggplot2")
  # min and mean deliberately disagree here: min bottoms out at K = 3, mean at K = 4
  ce <- tibble::tibble(K = 1:5, n_runs = 3L,
                       min  = c(0.70, 0.66, 0.640, 0.645, 0.65),
                       mean = c(0.71, 0.67, 0.652, 0.650, 0.66),
                       max  = c(0.72, 0.68, 0.665, 0.663, 0.67),
                       best_run = 1L)
  p <- plot_snmf_cross_entropy(ce)                       # a table is accepted directly
  b <- ggplot2::ggplot_build(p)
  # the line follows `min` by default, so the marked K is the one snmf_best_k() returns
  expect_equal(p$data$.y, ce$min)
  expect_equal(p$data$K[p$data$.best], 3L)               # lowest min
  labels <- vapply(b$plot$layers,
                   function(l) paste0(l$aes_params$label %||% "", collapse = ""), character(1))
  expect_true(any(grepl("best K = 3", labels)))
  # stat = "mean" follows the other column, and here picks a different K
  mean_p <- plot_snmf_cross_entropy(ce, stat = "mean")
  expect_equal(mean_p$data$.y, ce$mean)
  expect_equal(mean_p$data$K[mean_p$data$.best], 4L)
  # best_k is overridable, and NA marks none
  expect_equal(plot_snmf_cross_entropy(ce, best_k = 5)$data$K[
    plot_snmf_cross_entropy(ce, best_k = 5)$data$.best], 5L)
  expect_false(any(plot_snmf_cross_entropy(ce, best_k = NA)$data$.best))
  # the min-max band is what shows a flat / unreproducible K
  ribbons <- vapply(b$plot$layers, function(l) inherits(l$geom, "GeomRibbon"), logical(1))
  expect_true(any(ribbons))
  expect_false(any(vapply(ggplot2::ggplot_build(plot_snmf_cross_entropy(ce, show_range = FALSE))$plot$layers,
                          function(l) inherits(l$geom, "GeomRibbon"), logical(1))))
})

test_that("every entry point summarises cross-entropy replicates the same way", {
  # a plot marking one best K while best_k() returns another is the failure this guards.
  # `min` is LEA's own convention and the replicate snmf_q() returns -- see snmf_best_k().
  stat_default <- function(f) eval(formals(f)$stat)[1]
  expect_equal(stat_default(snmf_best_k), "min")
  expect_equal(stat_default(plot_snmf_cross_entropy), "min")
  expect_equal(stat_default(plot_admixture_multi_k), "min")
  expect_equal(stat_default(PopStructure$public_methods$best_k), "min")
})

test_that("snmf_cross_entropy summarises replicates per K", {
  testthat::skip_if_not_installed("LEA")
  set.seed(2)
  g <- matrix(rbinom(40 * 60, 2, rep(c(0.2, 0.8), each = 20 * 60)), nrow = 40,
              dimnames = list(paste0("s", 1:40), NULL))
  fit <- run_snmf(g, K = 1:3, rep = 3, cache = FALSE)
  ce <- snmf_cross_entropy(fit)
  expect_equal(ce$K, 1:3)
  expect_true(all(ce$n_runs == 3))
  expect_true(all(ce$min <= ce$mean & ce$mean <= ce$max))
  # best_run is the replicate index snmf_q() defaults to
  k <- ce$K[which.min(ce$min)]
  expect_equal(ce$best_run[ce$K == k],
               which.min(LEA::cross.entropy(fit$project, K = k)))
})

test_that("plot_admixture_multi_k pages every K, best K first-page-marked", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("LEA")
  set.seed(4)
  n <- 40
  g <- matrix(rbinom(n * 60, 2, rep(c(0.2, 0.8), each = (n / 2) * 60)), nrow = n,
              dimnames = list(paste0("s", 1:n), NULL))
  meta <- data.frame(sample = rownames(g), pop = rep(c("A", "B"), each = n / 2),
                     stringsAsFactors = FALSE)
  ps <- PopStructure$new(g, meta = meta)
  ps$run_snmf(K = 1:4, rep = 2, cpu = 1)

  # pin best_k so the assertion does not depend on which K this tiny fit prefers
  pages <- ps$plot_admixture_multi_k(group = "pop", best_k = 3)
  # elbow first, then one page per K >= 2 (K = 1 carries no structure)
  expect_equal(names(pages), c("cross_entropy", paste0("K=", 2:4)))
  expect_true(all(vapply(pages, function(p) inherits(p, "ggplot"), logical(1))))
  expect_match(pages[["K=3"]]$labels$title, "best by")
  expect_equal(pages[["K=2"]]$labels$title, "K = 2")          # the others are plain
  expect_equal(pages$cross_entropy$labels$title, "sNMF cross-entropy by K")

  # every page carries the ancestry legend title, and `...` can retitle them all at once
  expect_false(any(grepl("cluster", vapply(pages[-1], function(p) p$labels$fill,
                                           character(1)), fixed = TRUE)))
  expect_equal(ps$plot_admixture_multi_k(K = 2, cross_entropy_first = FALSE,
                                         cluster_label = "K")[["K=2"]]$labels$fill, "K")

  # one shared sample order keeps a sample at the same x on every page
  ords <- lapply(pages[-1], function(p) levels(p$data$sample))
  expect_length(unique(ords), 1)

  # turning it off lets each page cluster its own samples
  free <- ps$plot_admixture_multi_k(group = "pop", sample_order_best_k = FALSE)
  expect_true(length(unique(lapply(free[-1], function(p) levels(p$data$sample)))) >= 1)

  # an explicit order wins, and the elbow page can be dropped
  want <- rev(rownames(g))
  ex <- ps$plot_admixture_multi_k(group = "pop", sample_order = want,
                                  cross_entropy_first = FALSE)
  expect_false("cross_entropy" %in% names(ex))
  expect_equal(levels(ex[[1]]$data$sample), want)

  # K can be narrowed, and best_k overridden
  two <- ps$plot_admixture_multi_k(K = 3:4, best_k = 4, cross_entropy_first = FALSE)
  expect_equal(names(two), c("K=3", "K=4"))
  expect_match(two[["K=4"]]$labels$title, "best by")

  # the pages go straight into a multi-page PDF
  f <- tempfile(fileext = ".pdf")
  save_plot(f, pages)
  expect_true(file.exists(f) && file.size(f) > 0)
})

test_that("the diff heatmap has no dendrogram tip dots and keeps legends inside", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("patchwork")
  testthat::skip_if_not_installed("ggnewscale")
  set.seed(7)
  n <- 40
  meta <- data.frame(sample = paste0("s", 1:n),
                     site = rep(c("a", "b", "c", "d", "e"), each = n / 5),
                     country = rep(c("X", "Y"), each = n / 2), stringsAsFactors = FALSE)
  g <- matrix(rbinom(n * 60, 2, 0.4), nrow = n, dimnames = list(meta$sample, NULL))
  pd <- pop_diff(g, group = "site", meta = meta)

  p <- plot_diff_heatmap(pd, annotate = "country", meta = meta)
  panels <- Filter(function(z) inherits(z, "ggplot"), p$patches$plots)
  geoms <- unlist(lapply(panels, function(pl) vapply(pl$layers,
                    function(l) class(l$geom)[1], character(1))))
  # the dendrogram used to carry a coloured dot per group at each leaf
  expect_false("GeomPoint" %in% geoms)
  expect_true("GeomSegment" %in% geoms)

  # legends live on the heatmap panel (inside the empty triangle), so nothing is collected
  scale_names <- function(pl) {
    out <- lapply(pl$scales$scales, function(s) s$name)
    unlist(Filter(function(z) is.character(z) && length(z) == 1, out))
  }
  hm <- p[[length(p)]]
  expect_true("country" %in% scale_names(hm))       # annotation legend moved onto the matrix
  expect_null(p$patches$layout$guides)              # not collected to a margin column

  # the fallback keeps working, and puts them back in the margin
  m <- plot_diff_heatmap(pd, annotate = "country", meta = meta, legend_inside = FALSE)
  expect_s3_class(m, "patchwork")
  expect_equal(m$patches$layout$guides, "collect")
  expect_false("country" %in% scale_names(m[[length(m)]]))
})

test_that("inside legends are anchored top-left so a stack grows downward", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if(utils::packageVersion("ggplot2") < "3.5.0")
  th <- .legend_upper_triangle()
  # centre-anchoring let a tall stack of legends ride up over the panel above
  expect_equal(th$legend.justification.inside, c(0, 1))
  expect_equal(th$legend.position, "inside")
})

test_that("admixture clusters read K1..K15, not K1 K10 K11 K2", {
  testthat::skip_if_not_installed("ggplot2")
  q <- matrix(stats::runif(12 * 12), 12, 12,
              dimnames = list(paste0("s", 1:12), paste0("K", 1:12)))
  q <- q / rowSums(q)
  p <- plot_admixture(q)
  # reshape() leaves `cluster` a character, which ggplot would sort as K1, K10, K11, K12, K2...
  expect_equal(levels(p$data$cluster), paste0("K", 1:12))
})

test_that("the ancestry legend is not titled `cluster`, which a UMAP also has", {
  testthat::skip_if_not_installed("ggplot2")
  q <- matrix(stats::runif(8 * 3), 8, 3,
              dimnames = list(paste0("s", 1:8), paste0("K", 1:3)))
  q <- q / rowSums(q)
  ttl <- function(p) ggplot2::ggplot_build(p)$plot$labels$fill
  expect_false(grepl("cluster", ttl(plot_admixture(q)), fixed = TRUE))
  expect_equal(ttl(plot_admixture(q, cluster_label = "K")), "K")
})

test_that("legends wrap and the suggested height clears them", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("ggnewscale")
  set.seed(2)
  n <- 60; K <- 15
  q <- matrix(stats::runif(n * K), n, K,
              dimnames = list(paste0("s", 1:n), paste0("K", 1:K)))
  q <- q / rowSums(q)
  meta <- data.frame(sample = rownames(q),
                     region = rep(c("a", "b", "c", "d", "e", "f"), length.out = n),
                     stringsAsFactors = FALSE)
  h <- function(p) unname(attr(p, "plasgenomics_dims")[["height"]])
  legend_h <- function(p) .guide_box_height(ggplot2::ggplotGrob(p))

  side <- plot_admixture(q, meta = meta, group = "region", group_bar = TRUE)
  # 15 keys wrap into columns of 10, and the canvas is tall enough for the whole stack
  expect_gt(h(side), 4)
  expect_gte(h(side), legend_h(side))

  # along the bottom the legend is a layout row, so it adds to the height
  bottom <- plot_admixture(q, meta = meta, group = "region", group_bar = TRUE,
                           legend_position = "bottom")
  expect_gt(h(bottom), 4)
  expect_equal(.guide_box_height(ggplot2::ggplotGrob(bottom)), 0)   # nothing on the side

  # no legend at all -> back to the bare panel height
  expect_equal(h(plot_admixture(q, meta = meta, group = "region", group_bar = TRUE,
                                legend_position = "none")), 4)

  # legend_rows controls the wrap: fewer per column -> more columns -> a shorter legend
  wide <- plot_admixture(q, meta = meta, group = "region", group_bar = TRUE, legend_rows = 4)
  expect_lt(legend_h(wide), legend_h(side))
})

test_that("guide order is fixed, so the legends do not swap between plots", {
  testthat::skip_if_not_installed("ggplot2")
  testthat::skip_if_not_installed("ggnewscale")
  q <- matrix(stats::runif(8 * 3), 8, 3, dimnames = list(paste0("s", 1:8), paste0("K", 1:3)))
  q <- q / rowSums(q)
  meta <- data.frame(sample = rownames(q), region = rep(c("a", "b"), 4),
                     stringsAsFactors = FALSE)
  orders <- replicate(4, {
    p <- plot_admixture(q, meta = meta, group = "region", group_bar = TRUE)
    paste(vapply(p$scales$scales, function(s) {
      o <- s$guide$params$order %||% s$guide$order %||% NA
      paste0(s$aesthetics[1], ":", o)
    }, character(1)), collapse = "|")
  })
  expect_length(unique(orders), 1)
})

test_that("a saved workspace is re-bound to the installed class", {
  ps <- example_pop_structure(umap = FALSE)
  ps$set_levels("country", c("Ghana", "Cambodia"))
  f <- tempfile(fileext = ".rds")
  ps$save(f)
  back <- load_pop_structure(f)
  expect_equal(back$get_samples(), ps$get_samples())
  expect_equal(levels(back$get_meta()$country), c("Ghana", "Cambodia"))
  expect_equal(dim(back$pca_scores()), dim(ps$pca_scores()))
  # an .rds written before a method existed still gets it: an R6 object serialises its own
  # methods, so the loader has to take them from the class as it stands now
  expect_true(all(names(PopStructure$public_methods) %in% ls(back)))
  expect_identical(body(back$plot_admixture),
                   body(PopStructure$public_methods$plot_admixture))
})

test_that("a PopStructure can hold both a pruned and a full SNP panel", {
  m <- matrix(c(0L, 1L, 2L, 0L, 1L, 2L), 3,
              dimnames = list(c("a", "b", "c"), c("1:10", "1:20")))
  big <- cbind(m, matrix(1L, 3, 2, dimnames = list(c("a", "b", "c"), c("1:30", "1:40"))))

  ps <- PopStructure$new(m, allele = "alt", pruned = TRUE)
  # the primary panel is named for what it is, so `$genotype("full")` finds an unpruned object
  expect_identical(ps$panels(), "pruned")
  expect_identical(PopStructure$new(m, pruned = FALSE)$panels(), "full")
  expect_identical(PopStructure$new(m)$panels(), "genotypes")

  ps$add_panel("full", big, allele = "alt", pruned = FALSE)
  expect_setequal(ps$panels(), c("pruned", "full"))
  expect_equal(ncol(ps$genotype()), 2L)              # primary is still primary
  expect_equal(ncol(ps$genotype("full")), 4L)
  expect_equal(ncol(ps$genotype(prefer = "full")), 4L)
  # `prefer` is a wish, `panel` a requirement
  expect_equal(ncol(ps$genotype(prefer = "nope")), 2L)
  expect_error(ps$genotype("nope"), "no panel called")
  # facts are per panel
  expect_true(ps$pruned("pruned"))
  expect_false(ps$pruned("full"))

  expect_setequal(PopStructure$new(m, full = big, pruned = TRUE)$panels(),
                  c("pruned", "full"))
  # a panel that does not cover the samples is refused rather than silently recycled
  expect_error(ps$add_panel("short", big[1:2, , drop = FALSE]), "missing 1 of")
  expect_error(ps$add_panel("bad", unname(big)), "needs sample row names")
})

test_that("asking for the full panel says so when only a pruned one is there", {
  m <- matrix(c(0L, 1L, 2L, 0L, 1L, 2L), 3,
              dimnames = list(c("a", "b", "c"), c("1:10", "1:20")))
  ps <- PopStructure$new(m, pruned = TRUE)
  expect_message(ps$genotype(prefer = "full"), "only holds a pruned panel")
  # said once, not on every call
  expect_silent(ps$genotype(prefer = "full"))
  # and never when the object does not claim to be pruned
  expect_silent(PopStructure$new(m)$genotype(prefer = "full"))
})

test_that("the analyses whose signal is SNP correlation read the full panel", {
  skip_if_not_installed("ggplot2")
  ps <- example_pop_structure(umap = FALSE)
  G <- ps$genotype()
  # a "full" panel with an extra SNP, so which panel was read is visible in the output
  extra <- cbind(G, matrix(G[, 1], ncol = 1,
                           dimnames = list(rownames(G), "14:12345")))
  ps$add_panel("full", extra, allele = "alt", pruned = FALSE)
  expect_equal(ncol(.geno_for(ps)), ncol(extra))
  expect_equal(ncol(.geno_for(ps, prefer = "pruned")), ncol(G))
  # an explicit matrix still wins over either panel
  expect_equal(ncol(.geno_for(ps, genotype = G[, 1:3, drop = FALSE])), 3L)
})

test_that("a saved object without panels rebuilds them from its genotypes", {
  m <- matrix(c(0L, 1L, 2L, 0L, 1L, 2L), 3,
              dimnames = list(c("a", "b", "c"), c("1:10", "1:20")))
  ps <- PopStructure$new(m)
  # simulate an object saved before panels existed: the fields simply are not there
  e <- ps$.__enclos_env__$private
  e$panel_list <- NULL
  e$primary <- NULL
  f <- tempfile(fileext = ".rds")
  saveRDS(ps, f)

  back <- load_pop_structure(f)
  # .refresh_pop_structure() copies onto a two-sample placeholder and skips NULL fields, so a
  # stale panel list would still describe that placeholder rather than these genotypes
  expect_identical(back$panels(), "genotypes")
  expect_equal(dim(back$genotype()), dim(m))
  expect_setequal(rownames(back$genotype()), rownames(m))
  expect_equal(unname(back$genotype()), unname(m))
})

test_that("load_genotypes drops no-ALT/indel/multiallelic records and keeps invariant sites", {
  testthat::skip_if_not_installed("SNPRelate")
  testthat::skip_if_not_installed("gdsfmt")
  # one record of every kind that shows up in a real callset. ALT="." is the one that
  # surprises people: `bcftools view --exclude-types indels` keeps every one of them.
  vcf <- tempfile(fileext = ".vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "##contig=<ID=Pf3D7_01_v3,length=640851>",
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\ts3",
    "Pf3D7_01_v3\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/0\t1/1\t0/1",  # polymorphic SNV
    "Pf3D7_01_v3\t200\t.\tT\t.\t.\tPASS\t.\tGT\t0/0\t0/0\t0/0",  # no ALT      -> skipped
    "Pf3D7_01_v3\t300\t.\tAT\tA\t.\tPASS\t.\tGT\t0/0\t1/1\t0/0", # indel       -> skipped
    "Pf3D7_01_v3\t400\t.\tC\tT,G\t.\tPASS\t.\tGT\t0/0\t1/1\t2/2",# multiallelic-> skipped
    "Pf3D7_01_v3\t500\t.\tG\tA\t.\tPASS\t.\tGT\t1/1\t1/1\t1/1",  # invariant, all alt
    "Pf3D7_01_v3\t600\t.\tG\tA\t.\tPASS\t.\tGT\t0/0\t0/0\t0/0"), # invariant, no carrier
    vcf)

  expect_message(g <- load_genotypes(vcf, gds = tempfile(fileext = ".gds"), prune = FALSE),
                 "3 biallelic SNVs")
  expect_equal(colnames(g$genotype),
               c("Pf3D7_01_v3:99", "Pf3D7_01_v3:499", "Pf3D7_01_v3:599"))
  # both invariant sites survive -- the filter is about the record's alleles, not the samples'
  expect_true(all(g$genotype[, "Pf3D7_01_v3:499"] == 2L))   # alt dosage, every sample 1/1
  expect_true(all(g$genotype[, "Pf3D7_01_v3:599"] == 0L))   # alt dosage, every sample 0/0
  expect_equal(g$variants, "biallelic_snvs")
})

test_that("variants = 'all' keeps every record, warns, and does not reuse the other GDS", {
  testthat::skip_if_not_installed("SNPRelate")
  testthat::skip_if_not_installed("gdsfmt")
  vcf <- tempfile(fileext = ".vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "##contig=<ID=Pf3D7_01_v3,length=640851>",
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\ts3",
    "Pf3D7_01_v3\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/0\t1/1\t0/1",
    "Pf3D7_01_v3\t200\t.\tT\t.\t.\tPASS\t.\tGT\t0/0\t0/0\t0/0",
    "Pf3D7_01_v3\t300\t.\tAT\tA\t.\tPASS\t.\tGT\t0/0\t1/1\t0/0",
    "Pf3D7_01_v3\t400\t.\tC\tT,G\t.\tPASS\t.\tGT\t0/0\t1/1\t2/2",
    "Pf3D7_01_v3\t500\t.\tG\tA\t.\tPASS\t.\tGT\t1/1\t1/1\t1/1"), vcf)
  gds <- tempfile(fileext = ".gds")

  bi <- load_genotypes(vcf, gds = gds, prune = FALSE)
  expect_equal(ncol(bi$genotype), 2L)

  # One GDS now serves every reading: SeqArray stores every record and the selection happens
  # in R, so `variants` is no longer a property of the cached file. Under the SNPRelate
  # backend the same path had to be *rebuilt* or "all" would hand back the biallelic panel.
  expect_warning(all_v <- load_genotypes(vcf, gds = gds, prune = FALSE, variants = "all"),
                 "a dosage cannot say which one")
  expect_equal(ncol(all_v$genotype), 5L)
  expect_equal(all_v$variants, "all")
  # the indel and the ALT="." site are there now
  expect_true(all(c("Pf3D7_01_v3:199", "Pf3D7_01_v3:299") %in% colnames(all_v$genotype)))
  # and the reason a dosage cannot carry them: at C -> T,G, 1/1 and 2/2 land on one number
  expect_equal(unname(all_v$genotype[c("s2", "s3"), "Pf3D7_01_v3:399"]), c(2L, 2L))

  # which is what `encoding = "allele_index"` is for, off the very same GDS
  idx <- load_genotypes(vcf, gds = gds, prune = FALSE, variants = "all",
                        encoding = "allele_index")
  expect_equal(unname(idx$genotype[c("s2", "s3"), "Pf3D7_01_v3:399"]), c(1L, 2L))

  # and back again
  expect_equal(ncol(load_genotypes(vcf, gds = gds, prune = FALSE)$genotype), 2L)
})

test_that("a palette passed as `colour` is named as the mistake it is", {
  skip_if_not_installed("ggplot2")
  ps <- example_pop_structure("africa", umap = FALSE)
  ps$run_umap(pca_components = 5)
  ps$run_snmf(K = 1:3, rep = 2, cache = FALSE)
  pal <- c("#A6CEE3", "#1F78B4", "#B2DF8A", "#33A02C")

  # `colour` names a metadata column; `colours` is the cluster palette, one letter away
  expect_error(ps$plot_admixture(K = 3, group = "region", colour = pal), "not a palette")
  expect_error(ps$plot_admixture(K = 3, group = "region", colour = pal), "`colours = `")
  expect_error(ps$plot_admixture(K = 3, colour = stats::setNames(pal, paste0("K", 1:4))),
               "not a palette")
  expect_error(ps$plot_umap(colour = pal), "not a palette")
  expect_error(ps$plot_pca(colour = pal), "not a palette")
  # an unknown column says which ones exist
  expect_error(ps$plot_umap(colour = "nope"), "no metadata column `nope`")
  expect_error(ps$plot_umap(colour = "nope"), "country, site, region")

  # and the working spellings still work
  expect_s3_class(ps$plot_admixture(K = 3, group = "region", colours = pal), "ggplot")
  expect_s3_class(ps$plot_admixture(K = 3, group = "region", colour = "region"), "ggplot")
  expect_s3_class(ps$plot_umap(colour = "region"), "ggplot")
  expect_s3_class(ps$plot_pca(), "ggplot")
})


# A BCF and the text VCF beside it, with the VCF made to look older -- the state you are in
# after replacing the input and re-running.
.stale_pair <- function(n_snps) {
  hdr <- c("##fileformat=VCFv4.2", "##contig=<ID=chr1,length=100000>",
           '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">',
           paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
                   "FORMAT", sprintf("s%d", 1:6)), collapse = "\t"))
  body <- vapply(seq_len(n_snps), function(i)
    paste(c("chr1", i * 100, ".", "A", "T", ".", ".", ".", "GT",
            rep(c("0/0", "0/1", "1/1"), length.out = 6)), collapse = "\t"), character(1))
  d <- tempfile(); dir.create(d)
  txt <- file.path(d, "x.vcf")
  writeLines(c(hdr, body), txt)
  bcf <- file.path(d, "x.bcf")
  system2("bcftools", c("view", "-Ob", "-o", shQuote(bcf), shQuote(txt)),
          stdout = FALSE, stderr = FALSE)
  list(dir = d, bcf = bcf, vcf = file.path(d, "x.vcf.gz"))
}

test_that("a VCF older than the BCF beside it is reconverted, not quietly reused", {
  testthat::skip_if_not(nzchar(Sys.which("bcftools")))
  # convert once from a 5-SNP BCF, then replace the BCF with a 40-SNP one. This is the
  # situation that bites: the derived VCF still holds the old records, and everything after
  # it -- the GDS, the panel, every analysis -- would be built from those.
  a <- .stale_pair(5)
  suppressMessages(plasgenomicsutilsR:::.as_text_vcf(a$bcf))
  expect_true(file.exists(a$vcf))
  n_lines <- function(p) length(readLines(gzfile(p)))
  old_n <- n_lines(a$vcf)

  b <- .stale_pair(40)
  file.copy(b$bcf, a$bcf, overwrite = TRUE)        # the input moved on
  Sys.setFileTime(a$vcf, Sys.time() - 3600)        # ...and the VCF beside it did not

  suppressMessages(out <- plasgenomicsutilsR:::.as_text_vcf(a$bcf))
  expect_equal(out, a$vcf)
  expect_gt(n_lines(out), old_n)                   # the new records, not the cached ones

  # and `never` is the way to ask for the old behaviour, which now says what it costs
  Sys.setFileTime(a$vcf, Sys.time() - 3600)
  expect_warning(suppressMessages(plasgenomicsutilsR:::.as_text_vcf(a$bcf, refresh = "never")),
                 "built from the older records")
})

test_that("a VCF newer than its BCF is reused whatever refresh says", {
  testthat::skip_if_not(nzchar(Sys.which("bcftools")))
  a <- .stale_pair(5)
  suppressMessages(plasgenomicsutilsR:::.as_text_vcf(a$bcf))
  before <- file.mtime(a$vcf)
  for (mode in c("stale", "never")) {
    suppressMessages(out <- plasgenomicsutilsR:::.as_text_vcf(a$bcf, refresh = mode))
    expect_equal(out, a$vcf)
    expect_equal(file.mtime(out), before)           # untouched: no needless reconversion
  }
  # `always` reconverts a VCF that is not stale at all, for when the timestamps cannot be
  # trusted -- a copied tree, a restored backup
  suppressMessages(plasgenomicsutilsR:::.as_text_vcf(a$bcf, refresh = "always"))
  expect_gt(file.mtime(a$vcf), before)
})


.geno_from <- function(positions, chrom = "chr1", samps = sprintf("s%d", 1:6), seed = 1) {
  set.seed(seed)
  hdr <- c("##fileformat=VCFv4.2", sprintf("##contig=<ID=%s,length=100000>", chrom),
           '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">',
           paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
                   "FORMAT", samps), collapse = "\t"))
  body <- vapply(positions, function(p) paste(c(chrom, p, ".", "A", "T", ".", ".", ".",
    "GT", sample(c("0/0", "0/1", "1/1"), length(samps), replace = TRUE)), collapse = "\t"),
    character(1))
  v <- tempfile(fileext = ".vcf")
  writeLines(c(hdr, body), v)
  suppressMessages(load_genotypes(v, gds = tempfile(fileext = ".gds"), prune = FALSE))
}

test_that("merge_genotypes adds a separately called SNP into its place in the callset", {
  testthat::skip_if_not_installed("SNPRelate")
  testthat::skip_if_not_installed("gdsfmt")
  main <- .geno_from(seq(100, 2000, by = 100))
  extra <- .geno_from(1550, seed = 9)              # re-called on its own, mid-callset
  m <- merge_genotypes(main, extra)

  expect_equal(ncol(m$genotype), ncol(main$genotype) + 1L)
  expect_equal(nrow(m$genotype), nrow(main$genotype))
  # sorted into position rather than appended, so the matrix still reads along the genome
  pos <- as.numeric(sub(".*:", "", colnames(m$genotype)))
  expect_false(is.unsorted(pos))
  expect_equal(colnames(m$genotype)[which(colnames(m$genotype) == "1:1549") + c(-1, 1)],
               c("1:1499", "1:1599"))
  # and the added calls are the ones that were loaded, not recomputed
  expect_equal(unname(m$genotype[, "1:1549"]), unname(extra$genotype[, 1]))
  # SNPRelate's ids are per-file integers starting at 1, so they collide and are rebuilt
  expect_equal(m$snp.id, seq_len(ncol(m$genotype)))
  expect_equal(m$allele, main$allele)
  expect_false(m$pruned)                           # the added SNP never faced pruning

  # the whole point: it goes on to be a PopStructure like any other genotype set
  meta <- data.frame(sample = m$sample.id, region = rep(c("a", "b"), each = 3))
  ps <- PopStructure$new(m, meta = meta)
  expect_equal(ncol(ps$genotype()), ncol(m$genotype))
})

test_that("merge_genotypes refuses the merges that would be silently wrong", {
  testthat::skip_if_not_installed("SNPRelate")
  testthat::skip_if_not_installed("gdsfmt")
  main <- .geno_from(seq(100, 500, by = 100))

  # one position, two callers, two answers -- picking silently would hide the disagreement
  expect_error(merge_genotypes(main, main), "appear in more than one set")
  expect_equal(ncol(suppressMessages(
    merge_genotypes(main, main, on_overlap = "first"))$genotype), ncol(main$genotype))

  # `allele` is unrecoverable after the fact: nothing in a dosage matrix says whether a 2
  # is two reference copies or two alternate ones
  flipped <- main; flipped$allele <- "ref"
  expect_error(merge_genotypes(main, flipped), "count different alleles")

  short <- .geno_from(900, samps = sprintf("s%d", 1:4), seed = 3)
  expect_error(merge_genotypes(main, short), "missing 2 of the 6 samples")
  common <- suppressMessages(merge_genotypes(main, short, samples = "common"))
  expect_equal(nrow(common$genotype), 4L)
  expect_equal(ncol(common$genotype), ncol(main$genotype) + 1L)

  expect_error(merge_genotypes(main), "at least two")
})

test_that("merge_genotypes realigns samples given in a different order", {
  testthat::skip_if_not_installed("SNPRelate")
  testthat::skip_if_not_installed("gdsfmt")
  main <- .geno_from(seq(100, 400, by = 100))
  extra <- .geno_from(650, samps = rev(sprintf("s%d", 1:6)), seed = 5)
  m <- merge_genotypes(main, extra)
  expect_equal(m$sample.id, main$sample.id)
  # each sample keeps its own call, not the one sitting in that row of the other matrix
  expect_equal(unname(m$genotype[, "1:649"]),
               unname(extra$genotype[main$sample.id, 1]))
})

# --- the sites table: allele identity recovered from what SNPRelate already returns ----

.sites_vcf <- function() {
  vcf <- tempfile(fileext = ".vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "##contig=<ID=Pf3D7_01_v3,length=640851>",
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\ts3",
    "Pf3D7_01_v3\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/0\t1/1\t0/1",   # biallelic SNV
    "Pf3D7_01_v3\t300\t.\tAT\tA\t.\tPASS\t.\tGT\t0/0\t1/1\t0/0",  # indel
    "Pf3D7_01_v3\t400\t.\tC\tT,G\t.\tPASS\t.\tGT\t0/0\t1/1\t2/2", # multiallelic
    "Pf3D7_01_v3\t500\t.\tG\tA\t.\tPASS\t.\tGT\t1/1\t1/1\t1/1"), vcf)
  vcf
}

test_that("load_genotypes carries a sites table naming each record's alleles", {
  testthat::skip_if_not_installed("SNPRelate")
  testthat::skip_if_not_installed("gdsfmt")
  # `snpgdsSNPList()` already returns the alleles as "A/G"; the package read only the
  # chromosome and position off it and threw the rest away. That one discard is where allele
  # identity left the R session, and nothing downstream could ask what it had lost.
  g <- load_genotypes(.sites_vcf(), gds = tempfile(fileext = ".gds"), prune = FALSE)
  expect_true(!is.null(g$sites))
  expect_equal(g$sites$site_key, colnames(g$genotype))
  expect_equal(g$sites$ref, c("A", "G"))
  expect_equal(g$sites$alt, list("G", "A"))
  expect_equal(g$sites$n_alt, c(1L, 1L))
  expect_equal(g$sites$pos, c(99, 499))            # 0-based, like every id in the package
})

test_that("under variants = 'all' the sites table says which records are multiallelic", {
  testthat::skip_if_not_installed("SNPRelate")
  testthat::skip_if_not_installed("gdsfmt")
  # the dosage matrix still collapses the alternates -- that is Phase 3's problem -- but
  # `n_alt > 1` is now answerable, so a statistic can refuse or warn instead of quietly
  # computing a wrong number on a collapsed column
  suppressWarnings(
    g <- load_genotypes(.sites_vcf(), gds = tempfile(fileext = ".gds"), prune = FALSE,
                        variants = "all"))
  multi <- g$sites[g$sites$n_alt > 1L, ]
  expect_equal(nrow(multi), 1L)
  expect_equal(multi$site_key, "Pf3D7_01_v3:399")
  expect_equal(multi$ref, "C")
  expect_equal(multi$alt[[1]], c("T", "G"))
  # and the indel is nameable too, which the biallelic panel could not do at all
  expect_equal(g$sites$ref[g$sites$site_key == "Pf3D7_01_v3:299"], "AT")
})

test_that("a PopStructure built from load_genotypes carries the sites table through", {
  testthat::skip_if_not_installed("SNPRelate")
  testthat::skip_if_not_installed("gdsfmt")
  g <- load_genotypes(.sites_vcf(), gds = tempfile(fileext = ".gds"), prune = FALSE)
  ps <- PopStructure$new(g, meta = data.frame(sample = g$sample.id, country = "X"))
  s <- ps$sites()
  expect_false(is.null(s))
  expect_equal(s$site_key, colnames(ps$genotype()))
  expect_equal(s$ref, c("A", "G"))
})

test_that("an object built before sites existed returns NULL rather than erroring", {
  # `example_pop_structure()` is a saved object from before this table, and there is no
  # build script to regenerate it (see inst/extdata/README.md) -- so the accessor has to
  # degrade rather than fail. Rebuilding the shipped fixtures belongs with the Phase 3
  # backend work, where the object changes shape anyway.
  testthat::skip_if_not_installed("SNPRelate")
  ps <- example_pop_structure(umap = FALSE)
  expect_null(ps$sites())
  expect_null(ps$sites(panel = "full"))
})

test_that("a sites table that does not match the matrix is refused, not silently kept", {
  # a table describing different columns is worse than none: it would answer questions
  # about a panel it is not describing
  g <- list(genotype = matrix(0L, 2, 2,
                              dimnames = list(c("s1", "s2"), c("c1:1", "c1:2"))),
            sites = data.frame(site_key = c("c1:1", "c1:999"), chr = "c1", pos = c(1, 999),
                               ref = c("A", "A"), n_alt = c(1L, 1L),
                               stringsAsFactors = FALSE))
  ps <- PopStructure$new(g, samples = c("s1", "s2"), n_pcs = 1)
  expect_null(ps$sites())
})

test_that("subset_genotypes keeps the sites table, since it only drops samples", {
  testthat::skip_if_not_installed("SNPRelate")
  testthat::skip_if_not_installed("gdsfmt")
  g <- load_genotypes(.sites_vcf(), gds = tempfile(fileext = ".gds"), prune = FALSE)
  sub <- subset_genotypes(g, samples = c("s1", "s2"))
  expect_equal(sub$sites, g$sites)
})

test_that("load_genotypes says how many records the biallelic panel left behind", {
  testthat::skip_if_not_installed("SNPRelate")
  testthat::skip_if_not_installed("gdsfmt")
  # The message already said multiallelic sites are "not read". That is the fact; the number
  # is what makes it actionable -- and it matters more now that the shipped filter chain can
  # be told to keep multiallelic records, so a panel can be a small fraction of its callset
  # without anything looking wrong.
  msgs <- testthat::capture_messages(
    load_genotypes(.sites_vcf(), gds = tempfile(fileext = ".gds"), prune = FALSE))
  joined <- paste(msgs, collapse = " ")
  expect_match(joined, "2 biallelic SNVs")
  expect_match(joined, "1 multiallelic")
  expect_match(joined, "1 indel")
})

test_that("the skipped tally needs no external tool and no guessing", {
  testthat::skip_if_not_installed("SeqArray")
  # It used to be taken by shelling out to bcftools, and went unstated when bcftools was
  # absent. SeqArray has already read every record by the time the selection happens, so the
  # classification that chose the panel is the classification reported -- exact, and free.
  expect_equal(plasgenomicsutilsR:::.skipped_note(list()), "every record in the callset was read")
  expect_equal(plasgenomicsutilsR:::.skipped_note(list(multiallelic = 3L, indel = 1L)),
               "not read: 3 multiallelic, 1 indel")
})

test_that("an all-biallelic callset reports no skips at all", {
  testthat::skip_if_not_installed("SeqArray")
  vcf <- tempfile(fileext = ".vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "##contig=<ID=Pf3D7_01_v3,length=640851>",
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\ts3",
    "Pf3D7_01_v3\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/0\t1/1\t0/1",
    "Pf3D7_01_v3\t500\t.\tG\tA\t.\tPASS\t.\tGT\t1/1\t1/1\t1/1"), vcf)
  msgs <- paste(testthat::capture_messages(
    load_genotypes(vcf, gds = tempfile(fileext = ".gds"), prune = FALSE)), collapse = " ")
  expect_match(msgs, "2 biallelic SNVs")
  expect_false(grepl("multiallelic", msgs))
})
