setup_region_test_files <- function() {
  list(
    region = system.file(
      "extdata/bed", "exemple-regions.bed",
      package = "fRagmentomics"
    ),
    bam = system.file(
      "extdata/bam", "cfdna-egfr-del_chr7_55241864_55243064_10k.bam",
      package = "fRagmentomics"
    )
  )
}

test_that("Region run returns the region schema without mutation columns", {
  files <- setup_region_test_files()

  res <- run_fRagmentomics_region(
    region = files$region,
    bam = files$bam,
    sample_id = "region_sample",
    report_bam_info = TRUE,
    report_softclip = TRUE,
    n_cores = 1L
  )

  expect_s4_class(res, "DataFrame")
  expect_gt(nrow(res), 0)

  expect_identical(
    names(res),
    c(
      "Sample_Id", "Chromosome", "Region_Id", "Region_Start", "Region_End",
      "Region_Width", "Fragment_Id", "Fragment_QC", "Fragment_Size",
      "Position_5p", "Position_3p", "POS_5p", "POS_3p", "FLAG_5p", "FLAG_3p",
      "MAPQ_5p", "MAPQ_3p", "CIGAR_5p", "CIGAR_3p", "TLEN",
      "Fragment_Bases_5p", "Fragment_Bases_3p", "Fragment_Basqs_5p",
      "Fragment_Basqs_3p", "Nb_Fragment_Bases_Softclip_5p",
      "Nb_Fragment_Bases_Softclip_3p", "Nb_Regions_Overlapped"
    )
  )

  mutation_columns <- c(
    "Position", "Ref", "Alt", "Input_Mutation", "VAF",
    "Fragment_Status_Simple", "Fragment_Status_Detail", "Read_5p_Status",
    "Read_3p_Status", "BASE_5p", "BASE_3p", "BASQ_5p", "BASQ_3p"
  )
  expect_false(any(mutation_columns %in% names(res)))
})

test_that("Region run writes output_path, creates its folder, and returns NULL", {
  files <- setup_region_test_files()

  nested_dir <- file.path(tempdir(), "frag_test_region", "subdir")
  out_file <- file.path(nested_dir, "output.tsv")
  if (dir.exists(nested_dir)) unlink(nested_dir, recursive = TRUE, force = TRUE)

  res <- run_fRagmentomics_region(
    region = files$region,
    bam = files$bam,
    output_path = out_file,
    verbose = TRUE,
    n_cores = 1L
  )

  expect_null(res)
  expect_true(file.exists(out_file))

  res_df <- utils::read.table(
    out_file,
    header = TRUE, sep = "\t", stringsAsFactors = FALSE
  )
  expect_gt(nrow(res_df), 0)
  expect_true(all(c("Region_Id", "Region_Start", "Region_End", "Region_Width") %in%
    names(res_df)))

  unlink(file.path(tempdir(), "frag_test_region"), recursive = TRUE, force = TRUE)
})

test_that("Region run warns once for regions wider than 10000 bp without erroring", {
  files <- setup_region_test_files()

  wide_bed <- tempfile(fileext = ".bed")
  writeLines(
    c(
      "chr7\t10600\t10900\tnormal-region",
      "chr7\t0\t20100\twide-region"
    ),
    wide_bed
  )
  on.exit(unlink(wide_bed), add = TRUE)

  expect_warning(
    res <- run_fRagmentomics_region(
      region = wide_bed,
      bam = files$bam,
      n_cores = 1L
    ),
    "wider than 10000"
  )
  expect_gt(nrow(res), 0)
})

test_that("Region run reports counters in verbose mode", {
  files <- setup_region_test_files()

  msgs <- testthat::capture_messages(
    res <- run_fRagmentomics_region(
      region = files$region,
      bam = files$bam,
      verbose = TRUE,
      n_cores = 1L
    )
  )

  expect_s4_class(res, "DataFrame")
  expect_true(any(grepl("Processing [0-9]+ region", msgs)))
  expect_true(any(grepl("Processed [0-9]+ fragment", msgs)))
})

test_that("Region run warns and skips a region without reads", {
  files <- setup_region_test_files()

  bed_path <- tempfile(fileext = ".bed")
  writeLines(
    c(
      "chr7\t10600\t10900\tnormal-region",
      "chr7\t100000\t100100\tempty-region"
    ),
    bed_path
  )
  on.exit(unlink(bed_path), add = TRUE)

  expect_warning(
    res <- run_fRagmentomics_region(
      region = bed_path,
      bam = files$bam,
      n_cores = 1L
    ),
    "No read covers the region"
  )
  expect_gt(nrow(res), 0)
})

test_that("Default region output preserves every legacy value and row order", {
  files <- setup_region_test_files()
  res <- run_fRagmentomics_region(files$region, files$bam)

  expect_identical(dim(res), c(4159L, 16L))
  expect_identical(tail(names(res), 1L), "Nb_Regions_Overlapped")
  expect_type(res$Nb_Regions_Overlapped, "integer")
  expect_identical(sum(res$Nb_Regions_Overlapped == 1L), 4033L)
  expect_identical(sum(res$Nb_Regions_Overlapped == 2L), 126L)

  # Frozen before this change: covers all legacy columns, values and row order.
  legacy_path <- tempfile(fileext = ".tsv")
  on.exit(unlink(legacy_path), add = TRUE)
  legacy <- as.data.frame(res)[, setdiff(names(res), "Nb_Regions_Overlapped")]
  legacy_connection <- file(legacy_path, "wb") # Keep line endings portable.
  utils::write.table(legacy, legacy_connection, sep = "\t", quote = TRUE, row.names = FALSE)
  close(legacy_connection)
  expect_identical(
    unname(tools::md5sum(legacy_path)),
    "799a112d1e55dd51197a90678a2f27fc"
  )
})

test_that("End selection uses inclusive fragment ends and counts selected regions", {
  files <- setup_region_test_files()
  res <- run_fRagmentomics_region(files$region, files$bam, fragment_selection = "end")

  expect_identical(nrow(res), 4126L)
  expect_true(all(
    (res$Position_5p >= res$Region_Start & res$Position_5p <= res$Region_End) |
      (res$Position_3p >= res$Region_Start & res$Position_3p <= res$Region_End)
  ))
  spanning <- res[res$Fragment_Id == "READ_01305", ]
  expect_identical(spanning$Region_Id, "EGFR-del-3p")
  expect_identical(spanning$Nb_Regions_Overlapped, 1L)
  expect_true("READ_01575" %in% res$Fragment_Id) # 5' end equals Region_Start.

  boundary_bed <- tempfile(fileext = ".bed")
  on.exit(unlink(boundary_bed), add = TRUE)
  writeLines("chr7\t10742\t10743\t3p-boundary", boundary_bed)
  boundary <- run_fRagmentomics_region(boundary_bed, files$bam, fragment_selection = "end")
  expect_true("READ_01575" %in% boundary$Fragment_Id) # 3' end equals Region_End.
})

test_that("Contained selection requires full containment and omits region counts", {
  files <- setup_region_test_files()
  res <- run_fRagmentomics_region(files$region, files$bam, fragment_selection = "contained")

  expect_identical(nrow(res), 1007L)
  expect_true(all(res$Position_5p >= res$Region_Start & res$Position_3p <= res$Region_End))
  expect_false("Nb_Regions_Overlapped" %in% names(res))
  expect_false("READ_01305" %in% res$Fragment_Id)
  expect_true("READ_01575" %in% res$Fragment_Id)

  narrow_bed <- tempfile(fileext = ".bed")
  on.exit(unlink(narrow_bed), add = TRUE)
  writeLines("chr7\t10742\t10743\tnarrow", narrow_bed)
  narrow <- run_fRagmentomics_region(narrow_bed, files$bam, fragment_selection = "contained")
  expect_s4_class(narrow, "DataFrame")
  expect_identical(nrow(narrow), 0L)
  expect_identical(names(narrow), names(res))
  deduplicated <- run_fRagmentomics_region(
    narrow_bed, files$bam,
    fragment_selection = "contained", deduplicate_regions = TRUE
  )
  expect_identical(deduplicated, narrow)
})

test_that("Region deduplication keeps the largest overlap without reordering rows", {
  files <- setup_region_test_files()
  all_regions <- run_fRagmentomics_region(files$region, files$bam)
  res <- run_fRagmentomics_region(files$region, files$bam, deduplicate_regions = TRUE)

  expect_identical(nrow(res), 4096L)
  spanning <- res[res$Fragment_Id == "READ_01305", ]
  expect_identical(spanning$Region_Id, "EGFR-del-5p") # 300 bp versus 43 bp.
  expect_identical(spanning$Nb_Regions_Overlapped, 2L)
  retained_keys <- paste(res$Fragment_Id, res$Region_Id)
  original_keys <- paste(all_regions$Fragment_Id, all_regions$Region_Id)
  expect_identical(res, all_regions[original_keys %in% retained_keys, ])

  reversed_bed <- tempfile(fileext = ".bed")
  on.exit(unlink(reversed_bed), add = TRUE)
  writeLines(rev(readLines(files$region)), reversed_bed)
  reversed <- run_fRagmentomics_region(reversed_bed, files$bam, deduplicate_regions = TRUE)
  expect_identical(
    reversed$Region_Id[reversed$Fragment_Id == "READ_01305"], "EGFR-del-5p"
  )
})

test_that("Ties retain all rows and region identity includes names and coordinates", {
  files <- setup_region_test_files()
  bed_path <- tempfile(fileext = ".bed")
  on.exit(unlink(bed_path), add = TRUE)
  writeLines(c(
    "chr7\t10600\t10900\tfirst",
    "chr7\t10600\t10900\tfirst",
    "chr7\t10600\t10900\tsecond",
    "chr7\t10600\t10743\tfirst"
  ), bed_path)

  res <- run_fRagmentomics_region(bed_path, files$bam, deduplicate_regions = TRUE)
  tied <- res[res$Fragment_Id == "READ_01575", ] # Fragment spans 10601-10743.
  expect_identical(tied$Region_Id, c("first", "first", "second", "first"))
  expect_identical(tied$Nb_Regions_Overlapped, rep(3L, 4L))
  expect_identical(tied$Region_End, c(10900L, 10900L, 10900L, 10743L))

  contained <- run_fRagmentomics_region(
    bed_path, files$bam,
    fragment_selection = "contained", deduplicate_regions = TRUE
  )
  expect_identical(sum(contained$Fragment_Id == "READ_01575"), 4L)
  expect_false("Nb_Regions_Overlapped" %in% names(contained))
})

test_that("Unevaluable QC rows survive selection and deduplication only when retained", {
  files <- setup_region_test_files()
  bed_path <- tempfile(fileext = ".bed")
  on.exit(unlink(bed_path), add = TRUE)
  writeLines(c(
    "chr7\t10600\t10900\tfirst",
    "chr7\t10600\t10900\tsecond"
  ), bed_path)
  original <- run_fRagmentomics_region(bed_path, files$bam, retain_fail_qc = TRUE)
  failed <- original[original$Fragment_QC != "OK", ]
  expect_gt(nrow(failed), 0L)

  for (mode in c("any", "end", "contained")) {
    res <- run_fRagmentomics_region(
      bed_path, files$bam,
      fragment_selection = mode,
      retain_fail_qc = TRUE, deduplicate_regions = TRUE
    )
    actual_failed <- res[res$Fragment_QC != "OK", ]
    expected_failed <- failed[, names(actual_failed)]
    expect_identical(actual_failed, expected_failed, info = mode)
    expect_true(all(is.na(actual_failed$Position_5p) & is.na(actual_failed$Position_3p)))

    passing <- run_fRagmentomics_region(bed_path, files$bam, fragment_selection = mode)
    expect_true(all(passing$Fragment_QC == "OK"))
    expect_false(anyNA(passing$Position_5p))
    expect_false(anyNA(passing$Position_3p))
  }
})

test_that("Region selection and deduplication arguments are validated", {
  files <- setup_region_test_files()
  for (invalid in list("all", "END", "", NA_character_, NULL, c("any", "end"), 1L)) {
    expect_error(
      run_fRagmentomics_region(files$region, files$bam, fragment_selection = invalid),
      "fragment_selection.*any.*end.*contained"
    )
  }
  for (invalid in list(NA, NULL, c(TRUE, FALSE), "TRUE", 1L)) {
    expect_error(
      run_fRagmentomics_region(files$region, files$bam, deduplicate_regions = invalid),
      "deduplicate_regions.*single.*logical"
    )
  }
})
