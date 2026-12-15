# =============================================================================
# make_tab_timing.R
# Mean wall-clock time per GEUVADIS gene window (s), by method, for the fixed-K
# and the adaptive BIC-stopped runs, from the `table` of a Benchmark_GEUVADIS.R
# real-mode result (runtime column, averaged over genes and over the uniform,
# PolyFun and TSS prior arms; the discordant arm of the stored run is excluded).
# Writes the supplementary table tab_timing; --rows_only TRUE writes the data
# rows only.
#
# Usage (from code/):
#   Rscript make_tab_timing.R --in ../results_geuvadis_real_timing.rds \
#       --out ../tab_timing.tex [--rows_only TRUE]
# =============================================================================
args <- commandArgs(trailingOnly = TRUE)
get <- function(k, d) { i <- match(k, args); if (is.na(i)) d else args[i + 1L] }
fin <- get("--in", "../results_geuvadis_real_timing.rds")
out <- get("--out", "")
rows_only <- as.logical(get("--rows_only", "FALSE"))
tb  <- readRDS(fin)$table
tb  <- tb[tb$prior != "discordant", ]
ord <- c("NaW", "AsW", "ExW", "AsS", "NaM", "ExM", "SuSiE")
mt  <- function(meth, sel) {
  v <- tb$runtime[tb$method == meth & tb$selection == sel]
  if (!length(v) || all(is.na(v))) "--" else sprintf("%.2f", mean(v, na.rm = TRUE))
}
rows <- vapply(ord, function(m) sprintf("%s & %s & %s \\\\", m, mt(m, "fixedK"), mt(m, "BIC")), "")
txt <- if (rows_only) rows else c(
  "\\begin{table}[H]",
  "\\caption{\\textbf{Runtime in GEUVADIS.} Mean wall-clock time per gene window in seconds for fixed-$K=5$ and BIC-stopped analyses.}",
  "\\label{tab:timing}",
  "\\centering\\small",
  "\\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}}lcc}", "\\toprule",
  "Method & Fixed-$K$ & Adaptive (BIC) \\\\", "\\midrule",
  rows,
  "\\bottomrule", "\\end{tabular*}", "\\end{table}")
if (nzchar(out)) writeLines(txt, out) else cat(txt, sep = "\n")
