# scripts/simulate_tumour_pseudobulk.R
# =============================================================================
# PURPOSE
#   Whole-tumour pseudo-bulks for the paper-style in-sample check: one sample per
#   patient, the sum of the raw counts of ALL that patient's cells (Wu et al.
#   Extended Data Fig. 10a: 26 pseudo-bulks, one per tumour). The true fractions
#   are the patient's real cell-type make-up.
#
#   The same 26 samples are then deconvolved twice (run_nnls.R / run_music.R /
#   run_bayesprism.R):
#     tumour_insample  reference from all 26 patients (the METABRIC reference), so
#                      every test tumour's own cells can be in it, as in the paper.
#     tumour_heldout   each tumour with its fold's reference (other folds only), the
#                      same references as the main pseudo-bulk benchmark.
#   Same mixtures, same methods: the difference in r is the optimism of the
#   in-sample design (scripts/score_insample.R).
#
# BEFORE RUNNING
#   - scripts/simulate_pseudobulk.R has been run for this arm (patient_folds.csv).
#   - conda activate decon ; run from the repo root; a few GB of memory (full counts).
#
# HOW TO RUN
#   DEV_MODE=FALSE Rscript scripts/simulate_tumour_pseudobulk.R
#   (other arm: ARM=reproduction ...; the samples are the same, only the folder differs)
#
# OUTPUTS (in cfg$out_dir = ref/pseudobulk_<arm>[_dev]/)
#   tumours_bulk.rds            genes x 26 patients, summed raw counts, all genes (updated symbols)
#   tumours_truth_cellfrac.csv  patients x cell types: true fraction of cells
#   tumours_truth_umifrac.csv   patients x cell types: true fraction of UMIs (score BayesPrism)
# =============================================================================

suppressPackageStartupMessages({
  library(Matrix)
  library(here)
})
source(here("scripts", "config.R"))
source(here("scripts", "deconv_utils.R"))

folds_file <- here(cfg$out_dir, "patient_folds.csv")
if (!file.exists(folds_file)) stop("Run scripts/simulate_pseudobulk.R first (", folds_file, " not found)")
folds <- read.csv(folds_file, stringsAsFactors = FALSE)

sc  <- load_sc(cfg)   # labels merged as agreed; symbols updated (make_jobs' update is then a no-op)
pts <- folds$patient
stopifnot(setequal(pts, unique(sc$meta$patient)))

# Patient indicator (cells x patients) -> per-patient sums of counts
P <- sparseMatrix(i = seq_len(nrow(sc$meta)), j = match(sc$meta$patient, pts), x = 1,
                  dims = c(nrow(sc$meta), length(pts)), dimnames = list(NULL, pts))
bulk <- as.matrix(sc$counts %*% P)

# Truth: fraction of cells and of UMIs per type, all cell types (including any a
# reference cannot contain; those are scored only if testable, see score_insample.R)
type_f   <- factor(sc$meta$label, levels = sc$cell_types)
n_cells  <- unclass(table(factor(sc$meta$patient, levels = pts), type_f))
umis     <- Matrix::colSums(sc$counts)
n_umi    <- t(sapply(pts, function(p) {
  i <- sc$meta$patient == p
  v <- tapply(umis[i], type_f[i], sum); v[is.na(v)] <- 0; v
}))
cellfrac <- n_cells / rowSums(n_cells)
umifrac  <- n_umi / rowSums(n_umi)
dimnames(cellfrac) <- dimnames(umifrac) <- list(pts, sc$cell_types)

stopifnot(
  all(abs(rowSums(cellfrac) - 1) < 1e-9),
  all(abs(rowSums(umifrac)  - 1) < 1e-9),
  all(abs(colSums(bulk) - rowSums(n_umi)) < 1e-6),           # counts add up exactly
  sum(n_cells) == ncol(sc$counts)                            # every cell used once
)

saveRDS(bulk, here(cfg$out_dir, "tumours_bulk.rds"))
write.csv(cellfrac, here(cfg$out_dir, "tumours_truth_cellfrac.csv"))
write.csv(umifrac,  here(cfg$out_dir, "tumours_truth_umifrac.csv"))

cat(sprintf("%d whole-tumour pseudo-bulks (%s cells each, median), %d genes, %d cell types\n",
            ncol(bulk), format(median(rowSums(n_cells)), big.mark = ","), nrow(bulk), ncol(cellfrac)))
cat("Done. Outputs in", cfg$out_dir, "\n")
