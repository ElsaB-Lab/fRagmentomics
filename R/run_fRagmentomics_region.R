#' Analyze fragments overlapping genomic regions
#'
#' @description
#' End-to-end pipeline for extracting fragment-level features from a BED file
#' of genomic regions. Unlike `run_fRagmentomics_variant()`, this function does
#' not require a FASTA file and does not compute mutation status or VAF: it
#' reports the fragment features and the region each fragment overlaps.
#'
#' @details
#' For each region, the function queries the BAM file, retrieves complete
#' fragments with at least one read overlapping the region, and processes each
#' fragment in parallel. Results from all regions are aggregated into a single
#' data frame. Regions without any covering read are skipped, with a single
#' warning after the loop reporting the number of skipped BED rows and their
#' identifiers in input order (the first ten followed by `...` if there are
#' more). Repeated BED rows are counted separately in this warning. Regions
#' emptied only by fragment selection are not considered skipped. If every
#' region lacks covering reads, the warning precedes the empty-output error.
#'
#' A heuristic warning lists all regions wider than 10000 bp. Wide regions are
#' not rejected: the threshold is only a signal that the output may aggregate
#' fragments with less specific coordinates.
#'
#' Selection is applied to the extracted fragment coordinates, without extra
#' BAM queries. With `retain_fail_qc = TRUE`, rows with `NA` in either
#' `Position_5p` or `Position_3p` are retained for QC accounting under every
#' mode; they are unevaluable and never treated as satisfying the selection
#' criterion. If selection removes every row, an empty table is returned.
#' Fragments are identified by `Fragment_Id` (the BAM QNAME).
#'
#' @inheritParams run_fRagmentomics_variant
#' @param region Path to a `.bed` or `.bed.gz` file. The coordinate convention
#'   is declared with `bed_is_one_based`; output is always 1-based inclusive.
#' @param bed_is_one_based A single non-missing logical value. `FALSE`
#'   (default) declares standard 0-based, half-open BED coordinates, converted
#'   by adding 1 to each start and leaving each end unchanged. `TRUE` declares
#'   1-based inclusive input, used unchanged; starts must be at least 1.
#'   With the default, a 1-based file is silently shifted by one base at every
#'   region start (end coordinates are unchanged). No automatic detection is
#'   attempted. With `FALSE`, `end` must be greater than `start`; with `TRUE`,
#'   `end` must be at least `start`.
#' @param fragment_selection A single string: `"any"` (default), `"end"`, or
#'   `"contained"`. Coordinates are 1-based, inclusive. With region width w,
#'   fragment length L, and mate read lengths r1 and r2:
#'   \itemize{
#'     \item `"any"`: selection is by READ overlap, not by whole-fragment
#'       overlap. When the two mates overlap each other (L <= r1 + r2, the
#'       usual case for cfDNA), they jointly span the whole fragment and the
#'       criterion is equivalent to whole-fragment overlap: `w + L - 1`
#'       admissible start positions, which grows with L and therefore favours
#'       long fragments. When the mates are disjoint (L > r1 + r2), the count
#'       becomes `2w + r1 + r2 - 2`, independent of L.
#'     \item `"end"`: at least one of the bases at `Position_5p` or
#'       `Position_3p` must fall inside the region. The count is `2w` when
#'       L > w, independent of L, hence size-neutral. When L <= w the count
#'       is `w + L - 1`, identical to whole-fragment overlap, so `"end"` and
#'       `"any"` retain the same fragments as soon as the fragment is shorter
#'       than the region. `"end"` is therefore never more permissive than
#'       `"any"`; it only differs for fragments longer than the region.
#'     \item `"contained"`: the whole fragment `[Position_5p, Position_3p]`
#'       must lie inside the region. The count is `w - L + 1`, which shrinks
#'       with L and is zero as soon as L > w, so a region narrower than the
#'       fragment retains nothing.
#'   }
#' @param deduplicate_regions A single non-missing logical value (default
#'   `FALSE`). After selection and aggregation, keep only the region(s) with
#'   the largest base-pair overlap for each fragment, computed as
#'   `max(0, min(Position_3p, Region_End) - max(Position_5p, Region_Start) + 1)`.
#'   All rows tied for the largest overlap are kept, including duplicate BED
#'   rows; ties are never broken arbitrarily. Rows with either fragment
#'   coordinate `NA` cannot be ranked and are always kept. Retained rows stay
#'   in their original order.
#'
#' @return A `DataFrame` (S4Vectors) containing extracted fragment-level
#'   information, or `NULL` when `output_path` is provided and the table is
#'   written to disk. For `fragment_selection = "any"` or `"end"`, the final
#'   column `Nb_Regions_Overlapped` is an integer counting distinct regions
#'   AFTER fragment selection and BEFORE deduplication: the count is over the
#'   regions present in the output, all of which overlap the fragment by
#'   construction. Region identity is the tuple `(Chromosome, Region_Id,
#'   Region_Start, Region_End)`: identical coordinates and names count once;
#'   identical coordinates with different names count as distinct regions.
#'   Retained unevaluable QC rows contribute their reported regions to this
#'   count, using the read overlap established by the BAM query. This column
#'   is absent for `fragment_selection = "contained"`.
#'
#' @importFrom data.table rbindlist
#' @importFrom utils write.table
#' @importFrom future plan multisession sequential availableCores
#' @importFrom future.apply future_lapply
#' @importFrom S4Vectors DataFrame
#'
#' @export
#' @examples
#' # --- 1. Locate Example Files ---
#' region_file <- system.file(
#'   "extdata/bed", "exemple-regions.bed",
#'   package = "fRagmentomics"
#' )
#' bam_file <- system.file(
#'   "extdata/bam", "cfdna-egfr-del_chr7_55241864_55243064_10k.bam",
#'   package = "fRagmentomics"
#' )
#'
#' # --- 2. Run the Analysis ---
#' results <- run_fRagmentomics_region(
#'   region = region_file,
#'   bam = bam_file,
#'   sample_id = "cfdna-egfr-del",
#'   n_cores = 1L
#' )
#'
#' # --- 3. View the Results ---
#' head(results)
#'
run_fRagmentomics_region <- function(
  region, bam, sample_id = NA_character_, neg_offset_mate_search = -600,
  pos_offset_mate_search = 600, flag_bam_list = list(
    isPaired = TRUE,
    isProperPair = NA, isUnmappedQuery = FALSE, hasUnmappedMate = FALSE, isMinusStrand = NA,
    isMateMinusStrand = NA, isFirstMateRead = NA, isSecondMateRead = NA, isSecondaryAlignment = FALSE,
    isSupplementaryAlignment = FALSE, isNotPassingQualityControls = NA, isDuplicate = NA
  ),
  report_bam_info = FALSE, report_softclip = FALSE, report_5p_3p_bases_fragment = 5,
  remove_softclip = FALSE, retain_fail_qc = FALSE, output_path = NA_character_,
  verbose = FALSE, n_cores = 1, fragment_selection = "any",
  deduplicate_regions = FALSE, bed_is_one_based = FALSE
) {
  neg_offset_mate_search <- as.integer(neg_offset_mate_search)
  pos_offset_mate_search <- as.integer(pos_offset_mate_search)
  report_5p_3p_bases_fragment <- as.integer(report_5p_3p_bases_fragment)
  n_cores <- as.integer(n_cores)

  check_parameters_region(
    region, bam, sample_id, neg_offset_mate_search, pos_offset_mate_search,
    flag_bam_list, report_bam_info, report_softclip,
    report_5p_3p_bases_fragment, remove_softclip, retain_fail_qc,
    output_path, verbose, n_cores, fragment_selection, deduplicate_regions,
    bed_is_one_based
  )

  df_regions <- read_bed(region, bed_is_one_based = bed_is_one_based)

  wide_regions <- df_regions$region_id[df_regions$width > 10000]
  if (length(wide_regions) > 0) {
    warning(sprintf(
      paste0(
        "The following region(s) are wider than 10000 bp: %s. ",
        "This threshold is heuristic; wide regions may aggregate less specific fragments."
      ),
      paste(wide_regions, collapse = ", ")
    ), call. = FALSE, immediate. = TRUE)
  }

  final_n_cores <- min(n_cores, future::availableCores())

  if (final_n_cores > 1L) {
    old_plan <- future::plan(future::multisession, workers = final_n_cores)
  } else {
    old_plan <- future::plan(future::sequential)
  }
  on.exit(future::plan(old_plan), add = TRUE)

  if (verbose) {
    message(sprintf("Processing %d region(s).", nrow(df_regions)))
  }

  results_list <- vector("list", nrow(df_regions))
  skipped_regions <- character()

  for (i in seq_len(nrow(df_regions))) {
    chr_region <- df_regions$chrom[i]
    start_region <- df_regions$start[i]
    end_region <- df_regions$end[i]
    region_id <- df_regions$region_id[i]

    if (verbose) {
      message(sprintf(
        "[%d/%d] Processing region %s (%s:%d-%d)",
        i, nrow(df_regions), region_id, chr_region, start_region, end_region
      ))
    }

    df_sam <- read_bam(
      bam, chr_region, start_region, end_region, neg_offset_mate_search,
      pos_offset_mate_search, flag_bam_list
    )

    if (is.null(df_sam)) {
      skipped_regions <- c(skipped_regions, region_id)
      next
    }

    fragment_names <- unique(df_sam$QNAME)

    number_chunks <- 50L
    chunk_size <- max(1L, ceiling(length(fragment_names) / number_chunks))

    chunk_indices <- ceiling(seq_along(fragment_names) / chunk_size)
    list_fragment_chunks <- split(fragment_names, chunk_indices)

    list_df_sam_chunks <- lapply(
      list_fragment_chunks,
      function(fragment_chunk) {
        df_sam[df_sam$QNAME %in% fragment_chunk, , drop = FALSE]
      }
    )

    list_results_all_chunks <- future.apply::future_lapply(
      seq_along(list_fragment_chunks),
      FUN = function(idx) {
        fragment_chunk <- list_fragment_chunks[[idx]]
        df_sam_chunk <- list_df_sam_chunks[[idx]]

        lapply(
          fragment_chunk,
          function(fragment_name) {
            extract_region_fragment_features(
              df_sam = df_sam_chunk,
              fragment_name = fragment_name,
              sample_id = sample_id,
              chr = chr_region,
              region_id = region_id,
              region_start = start_region,
              region_end = end_region,
              report_bam_info = report_bam_info,
              report_softclip = report_softclip,
              report_5p_3p_bases_fragment = report_5p_3p_bases_fragment,
              remove_softclip = remove_softclip
            )
          }
        )
      }
    )

    list_results_all_fragments <- unlist(list_results_all_chunks, recursive = FALSE)

    results_list[[i]] <- data.table::rbindlist(
      list_results_all_fragments,
      use.names = TRUE,
      fill = TRUE
    )
  }

  if (length(skipped_regions) > 0L) {
    skipped_labels <- utils::head(skipped_regions, 10L)
    if (length(skipped_regions) > 10L) {
      skipped_labels <- c(skipped_labels, "...")
    }
    warning(sprintf(
      "Skipped %d region(s) with no covering read: %s",
      length(skipped_regions), paste(skipped_labels, collapse = ", ")
    ), call. = FALSE)
  }

  df_fragments_info_final <- data.table::rbindlist(
    Filter(Negate(is.null), results_list),
    use.names = TRUE, fill = TRUE
  )

  if (nrow(df_fragments_info_final) == 0) {
    stop("The final fRagmentomic dataframe is empty.")
  }

  if (verbose) {
    message(sprintf(
      "Processed %d fragment(s) from %d region(s).",
      nrow(df_fragments_info_final), nrow(df_regions)
    ))
  }

  if (!retain_fail_qc) {
    mask_fail_qc <- df_fragments_info_final[["Fragment_QC"]] != "OK"
    nfrag_fail_qc <- sum(mask_fail_qc)
    df_fragments_info_final <- df_fragments_info_final[!mask_fail_qc, , drop = FALSE]
    if (verbose) {
      message(sprintf(
        "Removed '%d' fragments that fail quality checks from output. Set `retain_fail_qc` to TRUE to retain them.",
        nfrag_fail_qc
      ))
    }
  }

  valid_positions <- !is.na(df_fragments_info_final$Position_5p) &
    !is.na(df_fragments_info_final$Position_3p)
  if (fragment_selection != "any") {
    if (fragment_selection == "end") {
      selected <- (df_fragments_info_final$Position_5p >= df_fragments_info_final$Region_Start &
        df_fragments_info_final$Position_5p <= df_fragments_info_final$Region_End) |
        (df_fragments_info_final$Position_3p >= df_fragments_info_final$Region_Start &
          df_fragments_info_final$Position_3p <= df_fragments_info_final$Region_End)
    } else {
      selected <- df_fragments_info_final$Position_5p >= df_fragments_info_final$Region_Start &
        df_fragments_info_final$Position_3p <= df_fragments_info_final$Region_End
    }
    keep <- (valid_positions & selected) | (retain_fail_qc & !valid_positions)
    df_fragments_info_final <- df_fragments_info_final[keep, , drop = FALSE]
  }

  if (fragment_selection != "contained") {
    distinct_regions <- unique(df_fragments_info_final[, c(
      "Fragment_Id", "Chromosome", "Region_Id", "Region_Start", "Region_End"
    ), with = FALSE])
    region_counts <- table(distinct_regions$Fragment_Id)
    df_fragments_info_final[["Nb_Regions_Overlapped"]] <-
      as.integer(region_counts[df_fragments_info_final$Fragment_Id])
  }

  if (deduplicate_regions) {
    overlap_bp <- pmax(
      0L,
      pmin(df_fragments_info_final$Position_3p, df_fragments_info_final$Region_End) -
        pmax(df_fragments_info_final$Position_5p, df_fragments_info_final$Region_Start) + 1L
    )
    largest_overlap <- ave(overlap_bp, df_fragments_info_final$Fragment_Id,
      FUN = function(x) max(x, 0L, na.rm = TRUE)
    )
    keep <- is.na(overlap_bp) | overlap_bp == largest_overlap
    df_fragments_info_final <- df_fragments_info_final[keep, , drop = FALSE]
  }

  if (!is.null(output_path) && !is.na(output_path) && output_path != "") {
    if (file.exists(output_path)) {
      if (verbose) {
        message(sprintf("File '%s' already exists and will be overwritten.", output_path))
      }
    } else {
      output_parent <- dirname(output_path)
      if (!dir.exists(output_parent)) {
        if (verbose) {
          message(sprintf("Folder '%s' does not exist and will be created.", output_parent))
        }
        dir.create(output_parent, showWarnings = FALSE, recursive = TRUE)
      }
    }

    if (verbose) {
      message(sprintf("Writing results to: %s.", output_path))
    }
    write.table(df_fragments_info_final,
      file = output_path, sep = "\t", quote = FALSE,
      row.names = FALSE
    )

    return(NULL)
  }

  return(DataFrame(df_fragments_info_final))
}
