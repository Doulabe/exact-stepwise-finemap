# =============================================================================
# File: make_geuvadis_plan_tables.R
# Project: exact-stepwise-finemap
# Author: N.K. Doulabe
#
# Tables of the GEUVADIS application in the layout of the simulation tables.
# A selected variant is supported when it replicates in YRI or is in YRI LD
# (|r| >= r_clust) with a variant that replicates (LD-aware credit, as in
# Benchmark_GEUVADIS.R). For a gene, M is the number of supported variants
# among the selected ones and U = M / K (U = 0 for an empty selection).
#   tab_geu_mhat.tex        M-hat among the first K' = 1..5 variants of the
#                           fixed-size selections, rows prior x K', columns six
#                           methods + SuSiE (selections are stored in path or
#                           PIP order, so no re-run is needed)
#   tab_geu_pi.tex          paired probability of superiority over genes at
#                           K = 5, lower triangle (values >= 0.5, dagger
#                           when the column method is ahead), prior sub-columns
#   tab_geu_stop_{prior}.tex  K-hat, M-hat and mu-hat for each stopping rule,
#                           with the QTLtools conditional pass as reference row
#   tab_geu_semisynth_mhat.tex, tab_geu_semisynth_pi.tex (with --semisynth DIR
#                           holding results_geuvadis_semisynth50_*.rds): causal
#                           LD clusters tagged at K = 5, rows prior x n, and the
#                           paired probability of superiority in the same
#                           lower-triangle layout, blocks by n
#
# Preview options: --missing "-" sets the mark of a pending cell; --pending
# AsW,ExW,AsS prints the cells of these methods as pending (in the
# semi-synthetic tables only at the sample sizes of --pending_n, when given);
# the stopping-rule cells are pending while the criteria file covers fewer
# genes than --results.
#
# Usage (from code/):
#   Rscript make_geuvadis_plan_tables.R --results ../results_geuvadis_real_ld.rds \
#     --criteria ../results_geuvadis_real_criteria.rds --qtl ../results_qtltools_eval.rds \
#     --rds_dir ../geuvadis_rds --semisynth .. --out ../tables
# =============================================================================
suppressPackageStartupMessages(library(dplyr))

cfg <- list(results  = "../results_geuvadis_real_ld.rds",
            criteria = "../results_geuvadis_real_criteria.rds",
            qtl      = "../results_qtltools_eval.rds",
            rds_dir  = "../geuvadis_rds",
            r_clust  = 0.7, rep_alpha = 0.05, Kmax = 5L,
            out      = "../tables",
            missing  = "--", pending = "", semisynth = "", pending_n = "")
a <- commandArgs(trailingOnly = TRUE)
for (k in names(cfg)) {
  i <- match(paste0("--", k), a)
  if (!is.na(i)) cfg[[k]] <- methods::as(a[i + 1L], class(cfg[[k]]))
}
dir.create(cfg$out, showWarnings = FALSE, recursive = TRUE)

PRIOR <- c(uniform = "Uniform", tss = "TSS proximity", polyfun = "PolyFun")
METH  <- c("NaW", "AsW", "ExW", "AsS", "NaM", "ExM")
CRIT  <- c(R2 = "Adjusted $R^2$", BIC = "BIC", eBIC = "eBIC", Post_0.95 = "Posterior (0.95)")
f2 <- function(x, d = 2) ifelse(is.na(x), cfg$missing, formatC(x, format = "f", digits = d))
pend <- if (nzchar(cfg$pending)) strsplit(cfg$pending, ",")[[1]] else character(0)
w  <- function(x, f) { writeLines(x, file.path(cfg$out, f)); cat("wrote", f, "\n") }

res   <- readRDS(cfg$results)
genes <- res$genes

# ---- supported variants among the first K' of each fixed-size selection ------
cols <- c(METH, "SuSiE")
Mk <- array(NA_real_, dim = c(length(genes), length(PRIOR), length(cols), cfg$Kmax),
            dimnames = list(genes, names(PRIOR), cols, NULL))
for (i in seq_along(genes)) {
  mg <- res$marginals[[i]]
  gx <- readRDS(file.path(cfg$rds_dir, sprintf("geuvadis_%s.rds", genes[i])))
  Gv <- gx$G_yri[, match(mg$pos, gx$pos), drop = FALSE]
  # residual dimension used by Benchmark_GEUVADIS.R (reduce_residual): n - q + 1
  n_v <- nrow(Gv) - qr(cbind(1, as.matrix(gx$covar_yri)))$rank + 1L
  t_crit  <- qt(1 - cfg$rep_alpha / 2, df = n_v - 2)
  t_all   <- mg$r_yri * sqrt((n_v - 2) / pmax(1 - mg$r_yri^2, 1e-12))
  rep_set <- which((sign(mg$r_yri) == sign(mg$r_eur)) & (abs(t_all) > t_crit))
  for (pr in names(PRIOR)) for (mn in cols) {
    sel <- match(res$selections[[i]][[paste(pr, mn, "fixedK", sep = ".")]], mg$pos)
    sel <- sel[!is.na(sel)]
    if (!length(sel)) { Mk[i, pr, mn, ] <- 0; next }
    cred <- if (length(rep_set)) {
      ldC <- suppressWarnings(abs(cor(Gv[, sel, drop = FALSE], Gv[, rep_set, drop = FALSE])))
      ldC[is.na(ldC)] <- 0
      rowSums(ldC >= cfg$r_clust) > 0
    } else rep(FALSE, length(sel))
    for (K in seq_len(cfg$Kmax)) Mk[i, pr, mn, K] <- sum(cred[seq_len(min(K, length(sel)))])
  }
}
# Consistency with the stored evaluation at K = 5
chk <- res$table %>% filter(selection == "fixedK", prior %in% names(PRIOR), method %in% cols) %>%
  mutate(M = ifelse(K > 0, K * rep_rate_ld, 0))
dev <- max(abs(chk$M - mapply(function(g, p, m) Mk[g, p, m, cfg$Kmax], chk$gene, chk$prior, chk$method)))
cat(sprintf("max |M(K=5) - stored K * rep_rate_ld| = %.2e\n", dev))

# ---- Table: M-hat by prior and K' --------------------------------------------
Mbar <- apply(Mk, c(2, 3, 4), mean)
L <- c("\\begin{table}[H]", "\\centering",
       "\\caption{\\textbf{Supported variants in GEUVADIS.} $\\hat M$ among the first $K'$ selected variants of the fixed-size selections, averaged over genes.}",
       "\\label{tab:geu_mhat}", "\\small", "\\setlength{\\tabcolsep}{4.5pt}",
       "\\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}}cccccccc}", "\\toprule",
       "$K'$ & NaW & AsW & ExW & AsS & NaM & ExM & SuSiE \\\\", "\\midrule")
for (pr in names(PRIOR)) {
  L <- c(L, sprintf("\\multicolumn{8}{c}{%s prior} \\\\", PRIOR[[pr]]), "\\midrule")
  for (K in seq_len(cfg$Kmax)) {
    v <- Mbar[pr, , K]; v[names(v) %in% pend] <- NA; txt <- f2(v)
    # no bold cells: the text comments the comparisons (2026-12-10)
    L <- c(L, paste0(K, " & ", paste(txt, collapse = " & "), " \\\\"))
  }
  if (pr != tail(names(PRIOR), 1)) L <- c(L, "\\midrule")
}
w(c(L, "\\bottomrule", "\\end{tabular*}", "\\end{table}"), "tab_geu_mhat.tex")

# ---- Table: pi-hat at K = 5 ---------------------------------------------------
U <- Mk[, , METH, cfg$Kmax, drop = FALSE] / cfg$Kmax
pi_hat <- function(u1, u2) mean((u1 > u2) + 0.5 * (u1 == u2))
# Lower triangle; a cell where the column method is ahead shows the column
# method's pi with a dagger (pi(A over B) = 1 - pi(B over A), ties count 1/2).
# A value within rounding of one half (v >= 0.495) is shown as 0.50, without dagger.
pi_cell <- function(v) ifelse(v >= 0.495 - 1e-9, f2(pmax(v, 0.5)), paste0(f2(1 - v), "$^\\dagger$"))
rows <- METH[2:6]; cc <- METH[1:5]
L <- c("\\begin{table}[H]", "\\centering",
       "\\caption{\\textbf{Paired probability of superiority in GEUVADIS.} $\\hat\\pi$ of the row method over the column method for the proportion of supported variants at $K=5$, over genes. A dagger marks the cells where the column method is ahead, with $\\hat\\pi$ of the column method over the row method.}",
       "\\label{tab:geu_pi}", "\\footnotesize", "\\setlength{\\tabcolsep}{1pt}", "\\renewcommand{\\arraystretch}{1.2}",
       paste0("\\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}}l", paste(rep("ccc", 5), collapse = "@{\\hspace{3pt}}"), "}"), "\\toprule",
       paste0(" & ", paste(sprintf("\\multicolumn{3}{c}{%s}", cc), collapse = " & "), " \\\\"),
       paste(sprintf("\\cmidrule(lr){%d-%d}", seq(2, 14, 3), seq(4, 16, 3)), collapse = ""),
       # prior sub-header one size smaller than the cells, so the table keeps the text width at \\footnotesize
       paste0("{\\scriptsize Prior} & ", paste(rep("{\\scriptsize Unif.} & {\\scriptsize TSS} & {\\scriptsize PolyFun}", 5), collapse = " & "), " \\\\"),
       "\\midrule")
for (i in seq_along(rows)) {
  cells <- character(0)
  for (j in seq_along(cc)) for (pr in names(PRIOR)) {
    cells <- c(cells, if (j > i) "" else if (rows[i] %in% pend || cc[j] %in% pend) cfg$missing
                      else pi_cell(pi_hat(U[, pr, rows[i], 1], U[, pr, cc[j], 1])))
  }
  L <- c(L, paste0(rows[i], " & ", paste(cells, collapse = " & "), " \\\\"))
}
w(c(L, "\\bottomrule", "\\end{tabular*}", "\\end{table}"), "tab_geu_pi.tex")

# ---- Tables: stopping rules ---------------------------------------------------
if (file.exists(cfg$criteria)) {
  cr <- readRDS(cfg$criteria)$table %>%
    mutate(M = ifelse(K > 0, K * rep_rate_ld, 0), mu = ifelse(K > 0, rep_rate_ld, 0))
  q <- if (file.exists(cfg$qtl)) readRDS(cfg$qtl)$table %>%
         mutate(M = ifelse(K > 0, K * rep_rate_ld, 0), mu = ifelse(K > 0, rep_rate_ld, 0)) else NULL
  cat(sprintf("stopping rules: %d genes\n", length(unique(cr$gene))))
  partial <- length(unique(cr$gene)) < length(genes)
  for (pr in names(PRIOR)) {
    s <- cr %>% filter(prior == pr, selection %in% names(CRIT)) %>%
      group_by(method, selection) %>%
      summarise(K = mean(K), M = mean(M), mu = mean(mu), .groups = "drop")
    L <- c("\\begin{table}[H]", "\\centering",
           sprintf("\\caption{\\textbf{Stopping rules in GEUVADIS under the %s prior.} Mean selected size $\\hat K$, supported variants $\\hat M$ and proportion of supported variants $\\hat\\mu$, averaged over genes.}",
                   switch(pr, tss = "TSS-proximity", uniform = "uniform", PRIOR[[pr]])),
           sprintf("\\label{tab:geu_stop_%s}", pr),
           # main-text table (TSS) in the larger format, supplementary ones compact
           if (pr == "tss") c("\\footnotesize", "\\setlength{\\tabcolsep}{3pt}", "\\renewcommand{\\arraystretch}{1.05}")
           else c("\\scriptsize", "\\setlength{\\tabcolsep}{3pt}", "\\renewcommand{\\arraystretch}{0.9}"),
           paste0("\\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}}l", paste(rep("ccc", 4), collapse = "@{\\hspace{8pt}}"), "}"), "\\toprule",
           paste0(" & ", paste(sprintf("\\multicolumn{3}{c}{%s}", CRIT), collapse = " & "), " \\\\"),
           paste(sprintf("\\cmidrule(lr){%d-%d}", seq(2, 11, 3), seq(4, 13, 3)), collapse = ""),
           paste0("Method & ", paste(rep("$\\hat K$ & $\\hat M$ & $\\hat\\mu$", 4), collapse = " & "), " \\\\"),
           "\\midrule")
    for (m in METH) {
      cells <- unlist(lapply(names(CRIT), function(c0) {
        x <- s %>% filter(method == m, selection == c0)
        if (!nrow(x) || partial || m %in% pend) rep(cfg$missing, 3) else c(f2(x$K, 1), f2(x$M), f2(x$mu))
      }))
      L <- c(L, paste0(m, " & ", paste(cells, collapse = " & "), " \\\\"))
    }
    if (!is.null(q))
      L <- c(L, "\\midrule", sprintf("QTLtools & \\multicolumn{12}{c}{$\\hat K=%s$, $\\hat M=%s$, $\\hat\\mu=%s$} \\\\",
                                     f2(mean(q$K), 1), f2(mean(q$M)), f2(mean(q$mu))))
    w(c(L, "\\bottomrule", "\\end{tabular*}", "\\end{table}"), sprintf("tab_geu_stop_%s.tex", pr))
  }
} else cat("criteria file not found, stopping-rule tables skipped:", cfg$criteria, "\n")

# ---- Semi-synthetic GEUVADIS (optional) -----------------------------------------
# M = causal LD clusters tagged among the K = 5 selected variants, U = M / K.
if (nzchar(cfg$semisynth)) {
  ss <- bind_rows(lapply(Sys.glob(file.path(cfg$semisynth, "results_geuvadis_semisynth50_*.rds")),
                         function(f) readRDS(f)$raw)) %>%
    filter(prior %in% c("polyfun", "uniform")) %>% mutate(U = ifelse(K > 0, M_clust / K, 0))
  cat(sprintf("semi-synthetic: %d windows\n", length(unique(ss$gene))))
  NS <- sort(unique(ss$n)); PS <- c(polyfun = "PolyFun", uniform = "Uniform")
  pn <- if (nzchar(cfg$pending_n)) as.numeric(strsplit(cfg$pending_n, ",")[[1]]) else NS
  is_p <- function(m, n0) m %in% pend && n0 %in% pn
  sm <- ss %>% group_by(n, prior, method) %>% summarise(M = mean(M_clust), .groups = "drop")
  L <- c("\\begin{table}[H]", "\\centering",
         "\\caption{\\textbf{Causal SNPs tagged in the semi-synthetic GEUVADIS design.} $\\hat M$ at fixed $K=5$, averaged over windows and replicates.}",
         "\\label{tab:geu_semisynth_mhat}", "\\small", "\\setlength{\\tabcolsep}{4.5pt}",
         "\\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}}cccccccc}", "\\toprule",
         "$n$ & NaW & AsW & ExW & AsS & NaM & ExM & SuSiE \\\\", "\\midrule")
  for (pr in names(PS)) {
    L <- c(L, sprintf("\\multicolumn{8}{c}{%s prior} \\\\", PS[[pr]]), "\\midrule")
    for (n0 in NS) {
      v <- sapply(cols, function(m) {
        x <- sm$M[sm$n == n0 & sm$prior == pr & sm$method == m]
        if (is_p(m, n0) || !length(x)) NA else x })
      txt <- f2(v)
      # no bold cells: the text comments the comparisons (2026-12-10)
      L <- c(L, paste0(n0, " & ", paste(txt, collapse = " & "), " \\\\"))
    }
    if (pr != tail(names(PS), 1)) L <- c(L, "\\midrule")
  }
  w(c(L, "\\bottomrule", "\\end{tabular*}", "\\end{table}"), "tab_geu_semisynth_mhat.tex")

  pi_ss <- function(n0, pr, m1, m2) {
    x <- ss %>% filter(n == n0, prior == pr, method == m1) %>% select(gene, rep, U1 = U)
    y <- ss %>% filter(n == n0, prior == pr, method == m2) %>% select(gene, rep, U2 = U)
    j <- inner_join(x, y, by = c("gene", "rep"))
    mean((j$U1 > j$U2) + 0.5 * (j$U1 == j$U2))
  }
  L <- c("\\begin{table}[H]", "\\centering",
         "\\caption{\\textbf{Paired probability of superiority in the semi-synthetic GEUVADIS design.} $\\hat\\pi$ of the row method over the column method at fixed $K=5$, over windows and replicates. A dagger marks the cells where the column method is ahead, with $\\hat\\pi$ of the column method over the row method.}",
         "\\label{tab:geu_semisynth_pi}", "\\footnotesize", "\\setlength{\\tabcolsep}{3pt}", "\\renewcommand{\\arraystretch}{1.2}",
         paste0("\\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}}l", paste(rep("cc", 5), collapse = "@{\\hspace{8pt}}"), "}"), "\\toprule",
         paste0(" & ", paste(sprintf("\\multicolumn{2}{c}{%s}", cc), collapse = " & "), " \\\\"),
         paste(sprintf("\\cmidrule(lr){%d-%d}", seq(2, 10, 2), seq(3, 11, 2)), collapse = ""),
         paste0("{\\scriptsize Prior} & ", paste(rep("{\\scriptsize PolyFun} & {\\scriptsize Unif.}", 5), collapse = " & "), " \\\\"),
         "\\midrule")
  for (n0 in NS) {
    L <- c(L, sprintf("\\multicolumn{11}{c}{$n=%d$} \\\\", n0), "\\midrule")
    for (i in seq_along(rows)) {
      cells <- character(0)
      for (j in seq_along(cc)) for (pr in names(PS)) {
        cells <- c(cells, if (j > i) "" else if (is_p(rows[i], n0) || is_p(cc[j], n0)) cfg$missing
                          else pi_cell(pi_ss(n0, pr, rows[i], cc[j])))
      }
      L <- c(L, paste0(rows[i], " & ", paste(cells, collapse = " & "), " \\\\"))
    }
    if (n0 != tail(NS, 1)) L <- c(L, "\\midrule")
  }
  w(c(L, "\\bottomrule", "\\end{tabular*}", "\\end{table}"), "tab_geu_semisynth_pi.tex")
}
