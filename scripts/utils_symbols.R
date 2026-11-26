# Shared gene-symbol helpers. Source this from BOTH the METABRIC prep and the
# scRNA-seq reference prep so the two datasets are mapped with the same rules.
#
#   update_symbols(x)       -> character vector of updated symbols (same length)
#   symbol_update_table(x)  -> data.frame(original, updated, changed)
#
# Rules (HGNChelper, built-in offline map => reproducible):
#   * approved symbols are kept as-is
#   * a non-approved symbol with exactly ONE suggested symbol is replaced
#   * no suggestion, or an ambiguous one ("A /// B"), keeps the original
#     (e.g. Excel-mangled "1-Mar" -> MARCHF1 /// MTARC1 is left alone)

suppressPackageStartupMessages(library(HGNChelper))

symbol_update_table <- function(x) {
  u <- unique(x)
  chk <- suppressWarnings(HGNChelper::checkGeneSymbols(u, unmapped.as.na = TRUE))
  sug <- chk$Suggested.Symbol
  ok  <- !chk$Approved & !is.na(sug) & !grepl("///", sug, fixed = TRUE)
  upd <- ifelse(ok, trimws(sug), u)
  data.frame(original = u, updated = upd, changed = upd != u,
             stringsAsFactors = FALSE)
}

update_symbols <- function(x) {
  tab <- symbol_update_table(x)
  tab$updated[match(x, tab$original)]
}
