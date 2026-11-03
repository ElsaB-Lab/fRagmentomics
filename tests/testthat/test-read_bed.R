test_that("read_bed converts BED 0-based half-open coordinates to 1-based inclusive", {
  bed_path <- tempfile(fileext = ".bed")
  writeLines("chr1\t100\t200\tregion_a", bed_path)
  on.exit(unlink(bed_path), add = TRUE)

  regions <- read_bed(bed_path)

  expect_equal(nrow(regions), 1)
  expect_equal(regions$region_id, "region_a")
  expect_equal(regions$chrom, "chr1")
  expect_equal(regions$start, 101L)
  expect_equal(regions$end, 200L)
  expect_equal(regions$width, 100L)
})

test_that("read_bed falls back to chrom:start-end when the name is absent or empty", {
  bed_path <- tempfile(fileext = ".bed")
  writeLines(c("chr1\t100\t200", "chr2\t10\t20\t"), bed_path)
  on.exit(unlink(bed_path), add = TRUE)

  regions <- read_bed(bed_path)

  expect_equal(regions$region_id, c("chr1:101-200", "chr2:11-20"))
})

test_that("read_bed ignores comments, track/browser lines and blank lines", {
  bed_path <- tempfile(fileext = ".bed")
  writeLines(
    c(
      "# a comment",
      "track name=example",
      "browser position chr1:1-10",
      "",
      "chr1\t10\t20\tfirst",
      "chr2\t30\t40\tsecond"
    ),
    bed_path
  )
  on.exit(unlink(bed_path), add = TRUE)

  regions <- read_bed(bed_path)

  expect_equal(nrow(regions), 2)
  expect_equal(regions$region_id, c("first", "second"))
})

test_that("read_bed reads .bed.gz files", {
  bed_path <- tempfile(fileext = ".bed.gz")
  con <- gzfile(bed_path, "w")
  writeLines("chr1\t100\t200\tcompressed", con)
  close(con)
  on.exit(unlink(bed_path), add = TRUE)

  regions <- read_bed(bed_path)

  expect_equal(regions$region_id, "compressed")
  expect_equal(regions$start, 101L)
  expect_equal(regions$end, 200L)
})

test_that("read_bed reports invalid inputs with explicit errors", {
  expect_error(
    read_bed(tempfile(fileext = ".bed")),
    "does not exist"
  )

  txt_path <- tempfile(fileext = ".txt")
  writeLines("chr1\t100\t200", txt_path)
  on.exit(unlink(txt_path), add = TRUE)
  expect_error(read_bed(txt_path), "extension")

  bed_path <- tempfile(fileext = ".bed")
  writeLines("chr1\t100", bed_path)
  on.exit(unlink(bed_path), add = TRUE)
  expect_error(read_bed(bed_path), "at least 3 columns")

  writeLines("chr1\t-1\t10", bed_path)
  expect_error(read_bed(bed_path), "start")

  writeLines("chr1\t100\t100", bed_path)
  expect_error(read_bed(bed_path), "end")

  writeLines(c("# only comments", "track name=x"), bed_path)
  expect_error(read_bed(bed_path), "No valid region")
})

test_that("read_bed honours declared 1-based inclusive coordinates and fallback names", {
  bed_path <- tempfile(fileext = ".bed")
  on.exit(unlink(bed_path), add = TRUE)
  writeLines(c("chr1\t100\t200\tnamed", "chr2\t10\t20", "chr3\t1\t2\t"), bed_path)

  regions <- read_bed(bed_path, bed_is_one_based = TRUE)
  expect_identical(regions$start, c(100L, 10L, 1L))
  expect_identical(regions$end, c(200L, 20L, 2L))
  expect_identical(regions$width, c(101L, 11L, 2L))
  expect_identical(regions$region_id, c("named", "chr2:10-20", "chr3:1-2"))
  expect_identical(read_bed(bed_path), read_bed(bed_path, bed_is_one_based = FALSE))
})

test_that("read_bed rejects contradictory 1-based starts and preserves coordinate checks", {
  bed_path <- tempfile(fileext = ".bed")
  on.exit(unlink(bed_path), add = TRUE)
  writeLines("chr1\t0\t10", bed_path)
  expect_error(read_bed(bed_path, bed_is_one_based = TRUE), "start.*at least 1.*bed_is_one_based")
  expect_identical(read_bed(bed_path)$start, 1L)

  writeLines("chr1\t-1\t10", bed_path)
  expect_error(read_bed(bed_path, bed_is_one_based = TRUE), "start.*non-negative")
  writeLines("chr1\t10\t10", bed_path)
  single_base <- read_bed(bed_path, bed_is_one_based = TRUE)
  expect_identical(single_base$start, 10L)
  expect_identical(single_base$width, 1L)
  expect_error(read_bed(bed_path), "end.*greater than.*start")
  writeLines("chr1\t11\t10", bed_path)
  expect_error(read_bed(bed_path, bed_is_one_based = TRUE), "end.*greater than or equal to.*start")
})

test_that("read_bed validates the declared coordinate convention", {
  bed_path <- tempfile(fileext = ".bed")
  on.exit(unlink(bed_path), add = TRUE)
  writeLines("chr1\t100\t200", bed_path)
  for (invalid in list(NA, NULL, logical(), c(TRUE, FALSE), 1L, "TRUE")) {
    expect_error(
      read_bed(bed_path, bed_is_one_based = invalid),
      "bed_is_one_based.*single non-missing logical"
    )
  }
})
