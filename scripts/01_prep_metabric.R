#!/usr/bin/env Rscript
# 01_prep_metabric.R — prepare METABRIC bulk expression + clinical data.
#
# Input  (cBioPortal study brca_metabric, not committed; default data/raw/metabric,
#         override with env var METABRIC_DIR):
#   data_mrna_illumina_microarray.txt   log2 Illumina intensities (NOT z-scores)
#   data_clinical_patient.txt           first 4 lines are '#' comments
#   data_clinical_sample.txt            first 4 lines are '#' comments
#
# Output (relative to repo root):
#   resources/metabric_samples.txt      sample IDs used by EVERY method
#   data/metabric_mixture_linear.txt    GeneSymbol + samples, linear (2^x), for CIBERSORTx
#   ref/metabric_linear.rds             genes x samples matrix, linear (2^x)  [cfg$metabric_file]
#   ref/metabric_log2.rds               genes x samples matrix, log2 as distributed
#   resources/metabric_clinical.tsv     merged clinical table + OS_event / DSS_event
#   data/metabric_gene_symbol_map.tsv   original -> updated HGNC symbols
#   resources/genes_common.txt          METABRIC ∩ scRNA genes (only if the scRNA
#                                       gene list exists, see SCRNA_GENES below;
#                                       tracked in git so both HPCs use the same list)
#   data/metabric_mixture_linear_common.txt   mixture restricted to genes_common
#
# Usage: Rscript scripts/01_prep_metabric.R     (run from the repo root; see
#        slurm/01_prep_metabric.sbatch)

suppressPackageStartupMessages({
  library(data.table)
})
source("scripts/utils_symbols.R")

raw_dir     <- Sys.getenv("METABRIC_DIR", "data/raw/metabric")
# Gene symbols present in Brennan's Wu et al. scRNA reference (one per line,
# already passed through update_symbols()). Step 4 is skipped until it exists.
scrna_genes <- Sys.getenv("SCRNA_GENES", "ref/scrna_genes.txt")

dir.create("data", showWarnings = FALSE)
dir.create("ref",  showWarnings = FALSE)
msg <- function(...) cat(sprintf(...), "\n", sep = "")

# --------------------------------------------------------------------------
# 1. Expression
# --------------------------------------------------------------------------
expr_file <- file.path(raw_dir, "data_mrna_illumina_microarray.txt")
stopifnot(file.exists(expr_file))
dt <- fread(expr_file, sep = "\t", header = TRUE, na.strings = c("", "NA", "NaN"))
msg("[expr] read %d rows x %d samples", nrow(dt), ncol(dt) - 2L)

sym <- dt$Hugo_Symbol
dt[, c("Hugo_Symbol", "Entrez_Gene_Id") := NULL]
X <- as.matrix(dt)
rm(dt); invisible(gc())
stopifnot(is.numeric(X), !anyDuplicated(colnames(X)))

# 1a. drop missing symbols
keep <- !is.na(sym) & nzchar(trimws(sym))
msg("[expr] dropped %d rows with missing Hugo symbol", sum(!keep))
X <- X[keep, , drop = FALSE]; sym <- trimws(sym[keep])

# 1b. NA check. Report per-sample NAs first so a single bad array doesn't
#     silently cost us many genes; then drop rows (probes) containing NAs.
na_per_sample <- colSums(is.na(X))
msg("[expr] samples with any NA: %d (max NAs in one sample: %d)",
    sum(na_per_sample > 0), max(na_per_sample))
na_row <- rowSums(is.na(X)) > 0
msg("[expr] dropped %d rows containing NA", sum(na_row))
X <- X[!na_row, , drop = FALSE]; sym <- sym[!na_row]

# 1c. update outdated symbols (same helper Brennan uses on the scRNA genes)
map <- symbol_update_table(sym)
fwrite(map[map$changed, ], "data/metabric_gene_symbol_map.tsv", sep = "\t")
msg("[expr] %d symbols updated to current HGNC (see data/metabric_gene_symbol_map.tsv)",
    sum(map$changed))
sym <- map$updated[match(sym, map$original)]

# 1d. collapse duplicate symbols by mean (in log2 space, as distributed)
n_dup <- sum(duplicated(sym))
log2X <- rowsum(X, sym, reorder = TRUE)
log2X <- log2X / as.vector(table(sym)[rownames(log2X)])
rm(X); invisible(gc())
msg("[expr] collapsed %d duplicate rows -> %d unique genes", n_dup, nrow(log2X))

# 1e. confirm log2 scale (Illumina log2 intensities are roughly 5-15)
rng <- range(log2X)
msg("[expr] value range: %.2f – %.2f (median %.2f)", rng[1], rng[2], median(log2X))
if (rng[1] < 0 || rng[2] > 25)
  stop("values don't look like log2 intensities — wrong file (z-scores?)")

# --------------------------------------------------------------------------
# 2. Clinical
# --------------------------------------------------------------------------
read_cbio <- function(f) fread(file.path(raw_dir, f), sep = "\t", skip = 4,
                               header = TRUE, na.strings = c("", "NA"))
pat <- read_cbio("data_clinical_patient.txt")
smp <- read_cbio("data_clinical_sample.txt")
stopifnot(!anyDuplicated(pat$PATIENT_ID), !anyDuplicated(smp$SAMPLE_ID))
clin <- merge(smp, pat, by = "PATIENT_ID", all.x = TRUE, sort = FALSE)
msg("[clin] %d samples / %d patients in clinical tables", nrow(smp), nrow(pat))

clin[, OS_event  := fifelse(is.na(OS_STATUS), NA_integer_,
                            as.integer(startsWith(OS_STATUS, "1:")))]
# Disease-specific survival: death from breast cancer = event; death from other
# causes = censored at time of death; same follow-up time as OS.
clin[, DSS_MONTHS := OS_MONTHS]
clin[, DSS_event  := fifelse(is.na(VITAL_STATUS), NA_integer_,
                             as.integer(VITAL_STATUS == "Died of Disease"))]
# Sanity: OS event iff not "Living"
chk <- clin[!is.na(OS_event) & !is.na(VITAL_STATUS)]
if (any(chk$OS_event != as.integer(chk$VITAL_STATUS != "Living")))
  warning("OS_STATUS and VITAL_STATUS disagree for some patients")

# --------------------------------------------------------------------------
# 3. Sample set = expression ∩ non-missing overall survival
# --------------------------------------------------------------------------
has_os  <- clin[!is.na(OS_MONTHS) & !is.na(OS_event), SAMPLE_ID]
samples <- sort(intersect(colnames(log2X), has_os))
msg("[samples] expression: %d | clinical with OS: %d | used: %d",
    ncol(log2X), length(has_os), length(samples))
msg("[samples] expression samples without OS: %d (%s)",
    length(setdiff(colnames(log2X), has_os)),
    paste(head(setdiff(colnames(log2X), has_os), 10), collapse = ", "))
msg("[samples] Wu et al. used 1,985 METABRIC tumours; we use %d (diff %+d)",
    length(samples), length(samples) - 1985L)

log2X <- log2X[, samples]
linX  <- 2^log2X
clin_out <- clin[match(samples, SAMPLE_ID)]
msg("[samples] DSS missing among used: %d; OS events: %d; DSS events: %d",
    sum(is.na(clin_out$DSS_event)), sum(clin_out$OS_event),
    sum(clin_out$DSS_event, na.rm = TRUE))
msg("[samples] COHORT breakdown: %s",
    paste(names(table(clin_out$COHORT, useNA = "ifany")),
          table(clin_out$COHORT, useNA = "ifany"), sep = "=", collapse = " "))

writeLines(samples, "resources/metabric_samples.txt")
fwrite(clin_out, "resources/metabric_clinical.tsv", sep = "\t", na = "NA")
# genes x samples numeric matrices, all genes (methods subset to genes_common).
# File names match cfg$metabric_file in scripts/config.R.
saveRDS(linX,  "ref/metabric_linear.rds")
saveRDS(log2X, "ref/metabric_log2.rds")

write_mixture <- function(M, f) {
  out <- data.table(GeneSymbol = rownames(M), M)
  fwrite(out, f, sep = "\t", quote = FALSE)
  msg("[out] %s: %d genes x %d samples", f, nrow(M), ncol(M))
}
write_mixture(linX, "data/metabric_mixture_linear.txt")

# --------------------------------------------------------------------------
# 4. Common genes with the scRNA-seq reference (once Brennan's list exists)
# --------------------------------------------------------------------------
if (file.exists(scrna_genes)) {
  sc <- unique(update_symbols(trimws(readLines(scrna_genes))))
  common <- sort(intersect(rownames(log2X), sc))
  msg("[genes] METABRIC %d | scRNA %d | common %d",
      nrow(log2X), length(sc), length(common))
  dir.create("resources", showWarnings = FALSE)
  writeLines(common, "resources/genes_common.txt")
  write_mixture(linX[common, ], "data/metabric_mixture_linear_common.txt")
} else {
  msg("[genes] %s not found — skipping resources/genes_common.txt (rerun once it exists)",
      scrna_genes)
}

msg("done.")
