# Rscript check.R full.rds.gz x_totals.tsv h5ad_var_names.txt NEW_output.csv
# Literal UTF-8 TSV (unquoted fields); no name repair, suffix removal or trimming.
# Feature-set columns describe the exports and are repeated across donor rows.
main <- function(a) {
  if (length(a) != 4L || !all(file.exists(a[1:3])) ||
      any(dir.exists(a[1:3])) || file.exists(a[4]))
    stop("Need three existing local files and a new output path.")
  if (!requireNamespace("Matrix", quietly = TRUE)) stop("Matrix required.")

  m <- readRDS(a[1])
  if (!inherits(m, "dgCMatrix")) stop("Expected a dgCMatrix.")
  methods::validObject(m)
  fg <- rownames(m)
  fb <- colnames(m)
  if (!is.character(fg) || !is.character(fb) || any(dim(m) == 0L))
    stop("Expected a nonempty genes-by-cells matrix with dimnames.")

  # Append a sentinel so strsplit preserves an empty final data field.
  lines <- readLines(a[2], encoding = "UTF-8")
  rec <- strsplit(paste0(lines, "\t."), "\t", fixed = TRUE)
  if (length(lines) < 2L || any(!validUTF8(lines)) || any(lengths(rec) != 5L))
    stop("Invalid four-field UTF-8 TSV.")
  tab <- do.call(rbind, rec)[, 1:4, drop = FALSE]
  hdr <- tab[1L, ]
  if (!setequal(hdr, c("barcode", "donor", "nCount_RNA", "x_total")))
    stop("Unexpected TSV schema.")
  tab <- tab[-1L, , drop = FALSE]
  colnames(tab) <- hdr
  hb <- tab[, "barcode"]
  donor <- tab[, "donor"]
  named_ok <- function(v) !is.na(v) & nzchar(v) & !grepl("^[[:space:]]*$", v)
  if (!all(named_ok(fb)) || !all(named_ok(hb)) ||
      anyDuplicated(fb) || anyDuplicated(hb))
    stop("Missing or ambiguous barcodes; no unique pairing.")
  if (!all(named_ok(donor)) || any(donor == "ALL"))
    stop("Missing donor or collision with reserved ALL label.")

  counts <- function(v) {
    if (!all(grepl("^[0-9]+$", v))) stop("Invalid unsigned integer field.")
    n <- as.numeric(v)  # convert counts only, never identifiers
    if (any(!is.finite(n)) || any(n >= 2^53)) stop("Count out of exact range.")
    n
  }
  meta <- counts(tab[, "nCount_RNA"])
  x <- counts(tab[, "x_total"])
  if (!all(is.finite(m@x)) || any(m@x < 0) || any(m@x != floor(m@x)))
    stop("RDS contains non-count entries.")
  full <- as.numeric(Matrix::colSums(m))
  if (sum(full) + sum(meta) + sum(x) >= 2^53)
    stop("Cannot guarantee exact integer aggregates.")

  hg <- readLines(a[3], encoding = "UTF-8")
  if (!length(hg) || !all(validUTF8(hg))) stop("Invalid H5AD name file.")
  inventory <- function(v) {
    good <- named_ok(v)
    g <- v[good]
    list(u = unique(g),
         single = g[!(duplicated(g) | duplicated(g, fromLast = TRUE))],
         invalid = sum(!good), duplicate_excess = sum(duplicated(g)))
  }
  h <- inventory(hg)
  f <- inventory(fg)
  h_only <- setdiff(h$u, f$u)
  f_only <- setdiff(f$u, h$u)
  clean <- (h$invalid + f$invalid + h$duplicate_excess + f$duplicate_excess == 0)
  attributable <- clean && !length(h_only)
  status <- if (!clean) "ambiguous_or_missing_gene_names" else if (length(h_only))
    "H_only_genes_X_not_a_shared_gene_total" else "nested_unique_names"
  genes <- c(H_features = length(hg), full_features = length(fg),
             H_invalid_names = h$invalid, full_invalid_names = f$invalid,
             H_duplicate_excess = h$duplicate_excess,
             full_duplicate_excess = f$duplicate_excess,
             distinct_named_intersection = length(intersect(h$u, f$u)),
             unique_on_both_intersection = length(intersect(h$single, f$single)),
             distinct_H_only_names = length(h_only),
             distinct_full_only_names = length(f_only))

  # Zero is justified only for a known empty set of full-only genes.
  omitted <- rep(NA_real_, ncol(m))
  if (clean) {
    oi <- match(f_only, fg)
    omitted <- if (length(oi))
      as.numeric(Matrix::colSums(m[oi, , drop = FALSE])) else numeric(ncol(m))
  }
  j <- match(hb, fb)  # exact strings, in H5AD TSV order

  describe <- function(v, prefix, available = TRUE) {
    s <- c(neg = sum(v < 0), zero = sum(v == 0), pos = sum(v > 0),
           signed_sum = sum(v), abs_sum = sum(abs(v)),
           min = if (length(v)) min(v) else NA_real_,
           max = if (length(v)) max(v) else NA_real_)
    if (!available) s[] <- NA_real_
    setNames(s, paste0(prefix, "_", names(s)))
  }
  aggregate_one <- function(label) {
    all_row <- label == "ALL"
    k <- if (all_row) seq_along(hb) else which(donor == label)
    i <- k[!is.na(j[k])]
    fi <- j[i]
    old <- meta[i] - x[i]
    disc <- old != 0
    full_ok <- full[fi] == meta[i]
    D <- full[fi] - x[i]
    O <- omitted[fi]
    R <- if (attributable) D - O else rep(NA_real_, length(i))
    exact <- if (attributable) sum(disc & R == 0) else NA_real_
    joint <- if (attributable) sum(disc & full_ok & R == 0) else NA_real_

    s <- c(H_cells = length(k), common_barcodes = length(i),
           H_only_barcodes = length(k) - length(i),
           # No donor assignment supplied for full-only barcodes.
           full_only_barcodes = if (all_row) length(fb) - length(i) else NA_real_,
           H_discordant_before_intersection = sum(meta[k] != x[k]),
           old_match_full_match = sum(!disc & full_ok),
           old_match_full_mismatch = sum(!disc & !full_ok),
           old_mismatch_full_match = sum(disc & full_ok),
           old_mismatch_full_mismatch = sum(disc & !full_ok),
           describe(old, "paired_recorded_minus_X"),
           describe(D, "full_minus_X"),
           omitted_sum = if (clean) sum(O) else NA_real_,
           discordant_omitted_sum = if (clean) sum(O[disc]) else NA_real_,
           describe(R, "shared_residual", attributable),
           describe(R[disc], "discordant_residual", attributable),
           discordant_matrix_exact = exact,
           discordant_matrix_nonexact = sum(disc) - exact,
           discordant_exact_and_full_matches_record = joint,
           zero_matrix_deficit_with_positive_omitted =
             if (clean) sum(D == 0 & O > 0) else NA_real_,
           genes)
    data.frame(donor = label, attribution_status = status,
               as.list(s), check.names = FALSE, stringsAsFactors = FALSE)
  }
  out <- do.call(rbind, lapply(c(unique(donor), "ALL"), aggregate_one))
  write.csv(out, file = a[4], row.names = FALSE, na = "NA", fileEncoding = "UTF-8")
}
main(commandArgs(trailingOnly = TRUE))
