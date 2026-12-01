# scripts/score_utils.R
# =============================================================================
# PURPOSE
#   Shared helpers for scripts/score_pseudobulk.R and scripts/metabric_agreement.R,
#   so both read, align and check fraction files the SAME way.
#
# HOW TO USE IT
#   You don't run this file directly. Scripts load it after scripts/config.R:
#       source(here("scripts", "score_utils.R"))
#
# WHAT'S IN HERE
#   make_logger()      say(): print a line AND append it to the log file
#   r_critical()       Pearson r needed for p < 0.05 (two-sided) at n samples
#   find_methods()     which <dataset>_<method>.csv files exist (found / skipped / unlisted)
#   read_fractions()   read one fractions CSV (samples x cell types) as a matrix
#   check_fractions()  no NA / negative values; rows sum to 1 (stop or warn)
#   align_columns()    put columns in the agreed cell-type order; missing types = 0 (logged)
#   align_rows()       same sample IDs as the reference set, in the same order
#   safe_cor()         correlation, NA when either side is constant
#   rowwise_cor()      Pearson r per row (sample) across columns (cell types)
#   save_pdf()         write a ggplot (or several, one per page) with cairo (unicode marks)
# =============================================================================

suppressPackageStartupMessages(library(here))
options(width = 200)   # summary tables printed to the log on one line per row

# ---- Logging -----------------------------------------------------------------
# Lines are written to the log file as they happen, so a run that stops with an
# error still leaves a log of everything up to that point.
make_logger <- function(path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  cat("", file = path)
  function(...) {
    lines <- c(...)
    writeLines(lines)
    cat(lines, file = path, sep = "\n", append = TRUE)
    invisible(lines)
  }
}

# ---- Paper-equivalent threshold ----------------------------------------------
r_critical <- function(n) {
  t <- qt(0.975, n - 2)
  t / sqrt(t^2 + n - 2)
}

# ---- Which methods have results ----------------------------------------------
# dir is relative to the repo root (e.g. cfg$results_dir).
# Returns a named vector of paths (names = methods found, in cfg$methods order).
# Also logs fraction files in the folder that are NOT in cfg$methods (e.g.
# *_bayesprism_initial.csv), so nothing is ignored silently.
find_methods <- function(dir, dataset, methods, say) {
  paths <- setNames(here(dir, sprintf("%s_%s.csv", dataset, methods)), methods)
  found <- file.exists(paths)
  on_disk  <- list.files(here(dir), pattern = sprintf("^%s_.*\\.csv$", dataset))
  unlisted <- setdiff(on_disk, basename(paths))
  unlisted <- unlisted[!grepl("_(markers|qc)\\.csv$", unlisted)]
  say(sprintf("Methods found   (%d): %s", sum(found),
              if (any(found)) paste(methods[found], collapse = ", ") else "none"),
      sprintf("Methods skipped (%d, no %s_<method>.csv in %s): %s", sum(!found), dataset, dir,
              if (any(!found)) paste(methods[!found], collapse = ", ") else "none"))
  if (length(unlisted))
    say(sprintf("Other %s_*.csv files in that folder, not in cfg$methods (ignored): %s",
                dataset, paste(unlisted, collapse = ", ")))
  paths[found]
}

# ---- Read one fractions file -------------------------------------------------
read_fractions <- function(path) {
  df <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  ids <- as.character(df[[1]])
  if (anyDuplicated(ids))
    stop(basename(path), ": duplicated sample IDs, e.g. ", ids[anyDuplicated(ids)], call. = FALSE)
  x <- as.matrix(df[, -1, drop = FALSE])
  if (!is.numeric(x)) stop(basename(path), ": non-numeric fraction values", call. = FALSE)
  rownames(x) <- ids
  x
}

# ---- Value checks ------------------------------------------------------------
# truth = TRUE : rows must sum to 1 within 1e-6 (else stop).
# truth = FALSE: rows should sum to 1; a warning is logged if any is off by > 1e-3.
check_fractions <- function(x, name, say, truth = FALSE) {
  if (anyNA(x))
    stop(name, ": ", sum(!complete.cases(x)), " sample(s) contain NA values, e.g. ",
         rownames(x)[!complete.cases(x)][1], call. = FALSE)
  if (any(x < 0)) stop(name, ": ", sum(x < 0), " negative fraction(s)", call. = FALSE)
  dev <- abs(rowSums(x) - 1)
  if (truth && any(dev > 1e-6))
    stop(name, ": ", sum(dev > 1e-6), " row(s) do not sum to 1 (max deviation ",
         signif(max(dev), 3), ")", call. = FALSE)
  if (!truth && any(dev > 1e-3)) {
    msg <- sprintf("WARNING %s: %d row(s) do not sum to 1 (max deviation %.3g)", name, sum(dev > 1e-3), max(dev))
    say(msg)
    warning(msg, call. = FALSE)
  }
  invisible(TRUE)
}

# ---- Column alignment --------------------------------------------------------
# Columns follow `types`. A type missing from the file is filled with 0 (logged);
# a column that is not an agreed type is an error (typo or different labels).
align_columns <- function(x, types, name, say) {
  extra <- setdiff(colnames(x), types)
  if (length(extra))
    stop(name, ": column(s) not among the agreed cell types: ", paste(extra, collapse = "; "), call. = FALSE)
  missing <- setdiff(types, colnames(x))
  if (length(missing)) {
    say(sprintf("  %s: %d cell type(s) missing from the file, set to 0: %s",
                name, length(missing), paste(missing, collapse = "; ")))
    x <- cbind(x, matrix(0, nrow(x), length(missing), dimnames = list(rownames(x), missing)))
  }
  x[, types, drop = FALSE]
}

# ---- Row alignment -----------------------------------------------------------
align_rows <- function(x, ids, name) {
  only_x   <- setdiff(rownames(x), ids)
  only_ref <- setdiff(ids, rownames(x))
  if (length(only_x) || length(only_ref))
    stop(name, ": sample IDs differ from the truth. In the estimate only: ", length(only_x),
         if (length(only_x)) paste0(" (e.g. ", paste(head(only_x, 3), collapse = ", "), ")"),
         "; in the truth only: ", length(only_ref),
         if (length(only_ref)) paste0(" (e.g. ", paste(head(only_ref, 3), collapse = ", "), ")"),
         call. = FALSE)
  x[ids, , drop = FALSE]
}

# ---- Correlations ------------------------------------------------------------
safe_cor <- function(x, y, method = "pearson") {
  if (length(x) < 3 || sd(x) == 0 || sd(y) == 0) return(NA_real_)
  cor(x, y, method = method)
}

# Pearson r of each row of a with the same row of b (across columns); NA if a row is constant.
rowwise_cor <- function(a, b) {
  a <- a - rowMeans(a)
  b <- b - rowMeans(b)
  den <- sqrt(rowSums(a^2) * rowSums(b^2))
  r <- rowSums(a * b) / den
  r[den == 0] <- NA_real_
  r
}

# ---- Plots -------------------------------------------------------------------
# cairo_pdf so the unicode marks (· ×) render; a list of plots gives one page each.
save_pdf <- function(plots, path, width, height) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  if (inherits(plots, "ggplot")) plots <- list(plots)
  grDevices::cairo_pdf(path, width = width, height = height, onefile = TRUE)
  on.exit(grDevices::dev.off())
  for (p in plots) print(p)
  invisible(path)
}
