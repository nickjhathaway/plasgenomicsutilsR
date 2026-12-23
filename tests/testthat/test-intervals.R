# bed_intersect() + the bundled genome-region datasets + duplicate-Name handling.

test_that("bed_intersect partitions overlap / only1 / only2", {
  a <- data.frame(id = c("x", "y", "z"), chr = c("7", "7", "8"),
                  start = c(100, 5000, 10), end = c(200, 5200, 20))
  b <- data.frame(chr = c("7", "8"), start = c(50, 900), end = c(1000, 1000))
  hit <- bed_intersect(a, b)
  expect_setequal(hit$overlap$id, "x")                 # x (100-200) inside 7:50-1000
  expect_setequal(hit$only1$id, c("y", "z"))           # y off the region, z on 8:10-20 (< 900)
  expect_equal(nrow(hit$only2), 1)                     # the 8:900-1000 region hit nothing
  expect_true(all(c("chr.2", "overlap_start", "overlap_end", "overlap_bp") %in% names(hit$overlap)))
  expect_equal(hit$overlap$overlap_start, 100)         # intersection = max(starts)
  expect_equal(hit$overlap$overlap_end, 200)
})

test_that("bed_intersect matches chromosome spellings and accepts a chrom alias", {
  genes <- data.frame(name = "g", chrom = "7", start = 100, end = 200)   # 'chrom' alias
  region <- data.frame(chr = "Pf3D7_07_v3", start = 50, end = 1000)      # long spelling
  hit <- bed_intersect(genes, region)
  expect_equal(nrow(hit$overlap), 1)                   # 7 == Pf3D7_07_v3 via normalise_chr
})

test_that("empty overlap still returns well-formed pieces", {
  a <- data.frame(chr = "7", start = 1, end = 2)
  b <- data.frame(chr = "7", start = 100, end = 200)
  hit <- bed_intersect(a, b)
  expect_equal(nrow(hit$overlap), 0)
  expect_equal(nrow(hit$only1), 1)
  expect_equal(nrow(hit$only2), 1)
})

test_that("core-region / paralog datasets classify genes as expected", {
  expect_true(all(c("Pf3D7_chrom", "start", "end", "chrom") %in% names(PF3D7_CORE_REGIONS)))
  expect_true(all(c("gene_id", "description") %in% names(PF3D7_PARALOG_GENES)))
  core <- bed_intersect(PF3D7_GENES, PF3D7_CORE_REGIONS)
  expect_true("PF3D7_0709000" %in% core$overlap$gene_id)     # pfcrt is core
  expect_true("PF3D7_0100100" %in% core$only1$gene_id)       # chr1 telomere var gene is not
  expect_gt(nrow(core$overlap), nrow(core$only1))            # most genes are core
})

test_that("repeated gene Names are disambiguated by gene_id (not collapsed)", {
  blocks <- data.frame(sample1 = c("s1", "s2"), sample2 = c("s2", "s3"),
                       chr = "Pf3D7_01_v3", start = c(1, 10), end = c(1e6, 20),
                       different = c(0, 1))
  meta <- data.frame(sample = c("s1", "s2", "s3"), region = c("A", "A", "B"))
  gtab <- PF3D7_GENES[PF3D7_GENES$name == "pfvar", ][1:3, ]   # 3 gene_ids, one Name
  ibd <- ibd_results(blocks = blocks, meta = meta, min_block_snp = 0, min_block_kb = 0, reference = "pf3d7")
  ov <- NULL
  expect_warning(ov <- gene_ibd_overlap(ibd, genes = gtab, group = "region"), "repeat")
  expect_length(levels(ov$gene), 3)                          # 3 distinct features, not 1
  expect_setequal(unique(ov$name), "pfvar")                  # raw name kept
  expect_setequal(unique(ov$gene_id), gtab$gene_id)          # unique ids kept
})

test_that("everything is 0-based: intervals half-open, variant positions too", {
  # abutting intervals do not overlap; overlapping ones do
  a <- data.frame(chr = "7", start = 100, end = 200)
  b <- data.frame(chr = "7", start = 200, end = 300)   # starts exactly where a ends
  expect_equal(nrow(bed_intersect(a, b)$overlap), 0)
  expect_equal(nrow(bed_intersect(a, data.frame(chr = "7", start = 199, end = 300))$overlap), 1)

  # shipped gene datasets carry half-open CDS coordinates
  expect_true(all(PF3D7_GENES$end > PF3D7_GENES$start))
  crt <- PF_EXAMPLE_DRUG_GENES[PF_EXAMPLE_DRUG_GENES$name == "pfcrt", ]
  # PlasmoDB pfcrt CDS is 1-based 403222..406317 -> 0-based half-open [403221, 406317)
  expect_equal(crt$start, 403221)
  expect_equal(crt$end, 406317)
  k13 <- PF_EXAMPLE_DRUG_GENES[PF_EXAMPLE_DRUG_GENES$name == "pfkelch13", ]
  expect_equal(k13$start + 1, 1724817)              # canonical K13 CDS start (1-based)

  # hmmibd blocks are shifted to half-open on read (end is the last SNP, made exclusive)
  bl <- data.frame(sample1 = "a", sample2 = "b", chr = "Pf3D7_07_v3",
                   start = 100, end = 200, different = 0)
  obj <- ibd_results(blocks = bl, min_block_snp = 0, min_block_kb = 0, reference = "pf3d7")
  expect_equal(obj$get_blocks()$end, 201)
  expect_equal(obj$get_blocks()$start, 100)

  # a variant is in a gene when its 0-based pos is: the start is included, the end is not
  pw <- data.frame(chr = "7", pos = c(99, 100, 199, 200),
                   group_a = "A", group_b = "B", frac_pairs_ibd = 0.5)
  inside <- .snps_in_gene(pw, "7", 100, 200)
  expect_equal(inside$pos, c(100, 199))

  # a `snps=` id becomes the one-base interval [pos, pos + 1), so it matches itself
  f <- .parse_snp_features("Pf3D7_07_v3:403221")
  expect_equal(f$start, 403221)
  expect_equal(f$end, 403222)
})

test_that("bed_intersect re-intersects its own overlap table (name clash handled)", {
  a <- data.frame(chr = "7", start = 100, end = 200)
  b <- data.frame(chr = "7", start = 150, end = 300)
  first <- bed_intersect(a, b)$overlap                  # carries overlap_start/end/bp

  genes <- data.frame(gene = "g", chr = "7", start = 120, end = 260)
  expect_warning(second <- bed_intersect(first, genes,
                                         chrom1 = "chr", start1 = "overlap_start",
                                         end1 = "overlap_end"), "renamed")
  ov <- second$overlap
  expect_false(any(duplicated(names(ov))))
  # the computed columns keep their names and describe the NEW intersection
  expect_equal(ov$overlap_start, 150)                   # max(150, 120)
  expect_equal(ov$overlap_end, 200)                     # min(200, 260)
  expect_equal(ov$overlap_bp, 50)
  # the incoming ones are pushed aside, values intact
  expect_equal(ov$overlap_start.1, 150)
  expect_equal(ov$overlap_end.1, 200)
  expect_equal(ov$overlap_bp.1, 50)
  expect_equal(ov$gene.2, "g")
})

test_that("bed_intersect leaves only1 / only2 names alone and stays quiet without a clash", {
  first <- bed_intersect(data.frame(chr = "7", start = 100, end = 200),
                         data.frame(chr = "7", start = 150, end = 300))$overlap
  genes <- data.frame(chr = "7", start = 9000, end = 9100)   # no overlap at all
  expect_warning(res <- bed_intersect(first, genes, chrom1 = "chr",
                                      start1 = "overlap_start", end1 = "overlap_end"),
                 "renamed")
  # only1 is an untouched slice of the input
  expect_true(all(c("overlap_start", "overlap_end", "overlap_bp") %in% names(res$only1)))
  expect_false(any(grepl("\\.1$", names(res$only1))))
  # ... while the (empty) overlap table carries the same names it would when populated
  expect_equal(nrow(res$overlap), 0)
  expect_true(all(c("overlap_start", "overlap_end", "overlap_bp",
                    "overlap_start.1", "overlap_end.1") %in% names(res$overlap)))
  expect_false(any(duplicated(names(res$overlap))))
  # the ordinary case warns about nothing
  expect_silent(bed_intersect(data.frame(chr = "7", start = 1, end = 9),
                              data.frame(chr = "7", start = 2, end = 8)))
})

test_that("bed_intersect resolves a clash against the .2 suffix too", {
  a <- data.frame(name.2 = "already suffixed", chr = "7", start = 100, end = 200)
  b <- data.frame(name = "from locs2", chr = "7", start = 150, end = 300)
  expect_warning(ov <- bed_intersect(a, b)$overlap, "renamed")
  expect_false(any(duplicated(names(ov))))
  expect_equal(ov$name.2, "from locs2")                 # locs2 keeps the .2 slot
  expect_equal(ov$name.2.1, "already suffixed")         # locs1 is the one that moves
})

test_that(".bed_free_names appends until the name is free", {
  expect_equal(plasgenomicsutilsR:::.bed_free_names("a", character(0), ".1"), "a")
  expect_equal(plasgenomicsutilsR:::.bed_free_names("a", "a", ".1"), "a.1")
  expect_equal(plasgenomicsutilsR:::.bed_free_names("a", c("a", "a.1"), ".1"), "a.1.1")
  # resolved left to right, so a rename never lands on a name still to come
  expect_equal(plasgenomicsutilsR:::.bed_free_names(c("a", "a.1"), "a", ".1"),
               c("a.1", "a.1.1"))
})
