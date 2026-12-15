# =============================================================================
# File: make_tab_geuvadis_r2.R
# Project: exact-stepwise-finemap (Exact association-test distributions for prior-informed stepwise SNP prioritization)
# Author: N.K. Doulabe
#
# Out-of-sample adjusted R2 of the selected sets in the YRI replication panel,
# the second replication metric of the GEUVADIS application: fixed-K block and
# BIC block, by prior specification (the BIC list sizes are in the stopping tables).
#
# Usage (from code/):
#   Rscript make_tab_geuvadis_r2.R \
#     --results ../results_geuvadis_real_ld.rds --out ../tab_geuvadis_r2.tex
# =============================================================================
suppressPackageStartupMessages({library(dplyr); library(tidyr)})

cfg <- list(results = "../results_geuvadis_real_ld.rds",
            out = "../tab_geuvadis_r2.tex")
a <- commandArgs(trailingOnly = TRUE)
for (k in names(cfg)) {
  i <- match(paste0("--", k), a)
  if (!is.na(i)) cfg[[k]] <- a[i + 1L]
}

tab <- readRDS(cfg$results)$table
METHODS <- c("NaW", "AsW", "ExW", "AsS", "NaM", "ExM", "SuSiE")
PRIORS  <- c(uniform = "Uniform", polyfun = "PolyFun", tss = "TSS")
fmt <- function(x, d = 3) ifelse(is.na(x), "--", sprintf(paste0("%.", d, "f"), x))

block <- function(sel, with_k = FALSE) {
  w <- tab %>% filter(selection == sel, method %in% METHODS, prior %in% names(PRIORS)) %>%
    group_by(method, prior) %>%
    summarise(v = mean(R2_yri, na.rm = TRUE), K = mean(K, na.rm = TRUE), .groups = "drop")
  vapply(METHODS[METHODS %in% w$method], function(m) {
    cells <- vapply(names(PRIORS), function(p) {
      z <- w %>% filter(method == m, prior == p)
      if (!nrow(z)) return("--")
      if (with_k) sprintf("%s [%.1f]", fmt(z$v), z$K) else fmt(z$v)
    }, "")
    paste0(m, " & ", paste(cells, collapse = " & "), " \\\\")
  }, "")
}
writeLines(c(
  "\\begin{table}[H]",
  paste0("\\caption{\\textbf{Out-of-sample adjusted $R^2$ in YRI.} ",
         "Mean over the $100$ genes at fixed $K=5$ and under BIC stopping.}"),
  "\\label{tab:geuvadis_r2}",
  "\\centering\\small",
  "\\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}}lccc}", "\\toprule",
  paste0("Method & ", paste(PRIORS, collapse = " & "), " \\\\"),
  "\\midrule",
  "\\multicolumn{4}{l}{\\emph{Fixed $K=5$}} \\\\",
  block("fixedK"),
  "\\midrule",
  "\\multicolumn{4}{l}{\\emph{BIC stopping}} \\\\",
  block("BIC"),
  "\\bottomrule", "\\end{tabular*}", "\\end{table}"), cfg$out)
cat("Wrote", cfg$out, "\n")
