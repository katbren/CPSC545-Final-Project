# scripts/lineage_composition.R
# =============================================================================
# PURPOSE
#   How much of each METABRIC tumour does each method call cancer, T cells, myeloid...?
#   Sums each method's 46 state fractions into Wu et al.'s major lineages
#   (celltype_major; the merged "Cycling" type is its own lineage) and compares the
#   mean per method (report Table 3). Shows systematic offsets between methods, e.g.
#   CIBERSORTx's large T-cell share.
#
# LINEAGES (from the state names; identical to celltype_major in the GEO metadata)
#   Cancer epithelial  "Cancer ..." (4 SCSubtype states)     Cycling       merged cycling states
#   Normal epithelial  Luminal Progenitors, Mature Luminal, Myoepithelial
#   T/NK cells         "T_cells_..." (incl. NK and NKT)      B cells       "B cells ..."
#   Plasmablasts       Plasmablasts                          Myeloid       "Myeloid_..."
#   CAFs               "CAFs ..."                            PVL           "PVL ...", "PVL_..."
#   Endothelial        "Endothelial ..."
#   The script stops if a cell type matches no lineage.
#
# REFERENCE BAR (if present): the scRNA atlas's own mean composition over its 26 tumours
#   (ref/pseudobulk_<arm>/tumours_truth_cellfrac.csv, scripts/simulate_tumour_pseudobulk.R).
#   Context only, not truth for METABRIC: dissociation changes which cells are captured.
#   BayesPrism's values are mRNA (UMI) shares; the others are cell shares.
#
# HOW TO RUN (seconds; repo root)
#   DEV_MODE=FALSE Rscript scripts/lineage_composition.R               # arm from ARM
#   DEV_MODE=FALSE Rscript scripts/lineage_composition.R reproduction
#   Re-run whenever a method's metabric_<method>.csv changes.
#
# OUTPUTS (cfg$agreement_dir = results/<arm>/agreement/; dev: ref/results_dev/<arm>/agreement/)
#   metabric_lineage_means.csv          method x lineage: mean, median, sd of the per-tumour share
#   plots/lineage_composition.pdf       one panel per lineage, mean share per method
#   lineage_composition_log.txt
# =============================================================================

suppressPackageStartupMessages({
  library(here)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) {
  if (!args[1] %in% c("comparison", "reproduction"))
    stop('Usage: Rscript scripts/lineage_composition.R [comparison|reproduction], not "', args[1], '"')
  Sys.setenv(ARM = args[1])
}
source(here("scripts", "config.R"))
source(here("scripts", "score_utils.R"))

out_dir <- here(cfg$agreement_dir)
say <- make_logger(file.path(out_dir, "lineage_composition_log.txt"))
say(sprintf("lineage_composition.R | %s", format(Sys.time())), cfg$arm_line, "")

lineage_of <- function(ct) {
  out <- ifelse(ct == "Cycling", "Cycling",
         ifelse(grepl("^Cancer ", ct), "Cancer epithelial",
         ifelse(ct %in% c("Luminal Progenitors", "Mature Luminal", "Myoepithelial"), "Normal epithelial",
         ifelse(grepl("^T_cells_", ct), "T/NK cells",
         ifelse(grepl("^B cells ", ct), "B cells",
         ifelse(ct == "Plasmablasts", "Plasmablasts",
         ifelse(grepl("^Myeloid_", ct), "Myeloid",
         ifelse(grepl("^CAFs ", ct), "CAFs",
         ifelse(grepl("^PVL[ _]", ct), "PVL",
         ifelse(grepl("^Endothelial ", ct), "Endothelial", NA))))))))))
  if (anyNA(out)) stop("Cell type(s) with no lineage: ", paste(ct[is.na(out)], collapse = "; "))
  out
}

# ---- 1. Fractions -> lineage shares per tumour ----------------------------------------
paths <- find_methods(cfg$results_dir, "metabric", cfg$methods, say)
if (!length(paths)) stop("No metabric_<method>.csv files in ", cfg$results_dir)
to_lineage <- function(x) {
  lin <- lineage_of(colnames(x))
  sapply(split(colnames(x), lin), function(cols) rowSums(x[, cols, drop = FALSE]))
}
shares <- lapply(paths, function(p) { x <- read_fractions(p); check_fractions(x, basename(p), say); to_lineage(x) })

atlas_file <- here(cfg$out_dir, "tumours_truth_cellfrac.csv")
if (file.exists(atlas_file)) {
  shares <- c(list(`scRNA atlas` = to_lineage(read_fractions(atlas_file))), shares)
  say("Reference bar: scRNA atlas mean composition over its 26 tumours (cell fractions)")
} else say("(no tumours_truth_cellfrac.csv: run scripts/simulate_tumour_pseudobulk.R to add the atlas bar)")

means <- do.call(rbind, lapply(names(shares), function(m) {
  s <- shares[[m]]
  data.frame(method = m, lineage = colnames(s), mean = colMeans(s),
             median = apply(s, 2, median), sd = apply(s, 2, sd), n_samples = nrow(s))
}))
rownames(means) <- NULL
write.csv(means, file.path(out_dir, "metabric_lineage_means.csv"), row.names = FALSE)

wide <- reshape(means[, c("method", "lineage", "mean")], idvar = "lineage", timevar = "method", direction = "wide")
names(wide) <- sub("^mean\\.", "", names(wide))
wide <- wide[order(-rowMeans(wide[, names(paths), drop = FALSE])), ]
wide[-1] <- lapply(wide[-1], round, 2)
say("Mean share per tumour (lineage x method; METABRIC, atlas = 26 scRNA tumours):",
    capture.output(print(wide, row.names = FALSE)), "")

# ---- 2. Plot: one panel per lineage, horizontal bars per method -------------------------
# Methods are on the axis, so one hue carries all methods; the atlas bar is grey context.
d <- means
d$lineage <- factor(d$lineage, levels = wide$lineage)
pretty  <- c(nnls = "NNLS", music = "MuSiC", music_allgene = "MuSiC, all genes", cibersortx = "CIBERSORTx",
             bayesprism = "BayesPrism")
show_as <- function(m) ifelse(m %in% names(pretty), pretty[m], m)
d$kind    <- ifelse(d$method == "scRNA atlas", "atlas", "method")
d$method  <- factor(show_as(d$method), levels = rev(show_as(names(shares))))
p <- ggplot(d, aes(mean, method)) +
  geom_col(aes(fill = kind), width = 0.7, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%.2f", mean)), hjust = -0.15, size = 2.4, colour = "#52514e") +
  scale_fill_manual(values = c(method = "#2a78d6", atlas = "#b4b2a9")) +
  facet_wrap(~ lineage, nrow = 2) +
  scale_x_continuous(limits = c(0, max(d$mean) * 1.3), breaks = seq(0, 1, 0.2), expand = c(0, 0),
                     labels = function(b) ifelse(b > max(d$mean), "", sprintf("%.1f", b))) +
  labs(title = "The methods disagree on what METABRIC tumours are made of",
       subtitle = sprintf(paste("Mean share of each lineage per tumour, %d METABRIC tumours (%s arm%s).",
                                "Grey: the scRNA atlas's own composition (26 tumours), for context.\nBayesPrism",
                                "estimates mRNA shares; the others cell shares."),
                          nrow(shares[[names(paths)[1]]]), cfg$arm, if (cfg$dev_mode) ", DEV" else ""),
       x = "Mean fraction per tumour", y = NULL) +
  theme_minimal(base_size = 9) +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        panel.grid.major.x = element_line(colour = "#efeeea", linewidth = 0.3),
        plot.subtitle = element_text(size = 7.5, colour = "#52514e"),
        axis.text = element_text(colour = "#52514e"), strip.text = element_text(size = 8, face = "bold"),
        panel.spacing.x = unit(16, "pt"))
save_pdf(p, file.path(out_dir, "plots", "lineage_composition.pdf"), width = 11, height = 5)

say(sprintf("Done. Outputs in %s", cfg$agreement_dir))
