# =============================================================================
# File: make_full_plan_tables.R
# Project: exact-stepwise-finemap
# Author: N.K. Doulabe
#
# Tables of the full AR(1) simulation plan, computed from the replicate-level
# results (averages over rho in {0.8, 0.95, 0.98} and the B = 50 replicates
# of each rho, i.e. 150 data sets per cell):
#   tab_mhat_n{80,1000}.tex           M-hat at fixed K = 15, rows scenario x
#                                     gamma x tau, columns six methods + SuSiE
#   tab_pi_n{n}_tau{t}.tex            paired probability of superiority of the
#                                     row method over the column method at
#                                     fixed K, lower triangle (values >= 0.5,
#                                     dagger when the column method is ahead),
#                                     gamma sub-columns
#   tab_stop_n{n}_{scenario}.tex      K-hat, M-hat and mu-hat for each stopping
#                                     rule at tau = 0.2, rows gamma x method
# Cells absent from the inputs are printed as "--".
#
# Preview mode (--preview TRUE), used while the server run is in progress:
# a cell still missing from results/ is filled from the earlier reference run
# when ref/ holds it (same seeds and code, so identical values), and is
# otherwise printed as "-". With --quad_old TRUE, the AsW, ExW and AsS rows
# computed before the quadrature fix of 2026-12-09 are treated as missing,
# except at n = 80 and tau = 0.2 where the fix leaves them unchanged, and
# except in the files whose name matches --quad_new (a regular expression for
# the result files computed with the corrected code). With --fixed_dir DIR, a
# file of the same name in DIR (run_patch.sh output) replaces the original and
# its rows count as corrected.
#
# Usage (from code/):
#   Rscript make_full_plan_tables.R --plan_dir ../full_plan --out ../tables \
#       [--preview TRUE] [--quad_old TRUE] [--quad_new REGEX] [--fixed_dir DIR]
# plan_dir must hold results/results_full_{fixed,adaptive}_n{n}_{scenario}.rds,
# as written by run_full_plan.sh. The n = 80 informative cells are read from
# ref/results_bench_synth_informative_n80{,_adaptive}.rds when results/ does
# not hold them.
# =============================================================================
suppressPackageStartupMessages(library(dplyr))

a <- commandArgs(trailingOnly = TRUE)
get <- function(k, d) { i <- match(paste0("--", k), a); if (is.na(i)) d else a[i + 1L] }
plan_dir <- get("plan_dir", "../full_plan")
out_dir  <- get("out", "../tables")
preview  <- as.logical(get("preview", "FALSE"))
quad_old <- as.logical(get("quad_old", "FALSE"))
quad_new <- get("quad_new", "")
fixed_dir <- get("fixed_dir", "")   # patched copies (run_patch.sh fixed/), used in place of the originals
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

SCEN  <- c(informative = "I: Informative", uniform = "II: Uniform",
           misspecified = "III: Misspecified", mixed = "IV: Mixed")
METH  <- c(Naive_Wald = "NaW", Asymptotic_Wald = "AsW", Exact_Wald = "ExW",
           Asymptotic_Score = "AsS", Naive_Multiple = "NaM", Exact_Multiple = "ExM")
GAMMA <- c(0.2, 0.6, 0.9); TAU <- c(0.2, 0.5, 1)
CRIT  <- c(R2 = "Adjusted $R^2$", BIC = "BIC", eBIC = "eBIC", Post_0.95 = "Posterior (0.95)")

# ---- read --------------------------------------------------------------------
rd <- function(f, scen, src = "new") {
  if (!file.exists(f)) return(NULL)
  ff <- if (nzchar(fixed_dir)) file.path(fixed_dir, basename(f)) else ""
  qfix <- nzchar(ff) && file.exists(ff)
  d <- readRDS(if (qfix) ff else f)$all_results
  d %>% mutate(across(c(b, n, rho_intra, M, K, gamma, tau), as.numeric),
               scenario = scen, src = src, file = basename(f), qfix = qfix)
}
load_mode <- function(mode) {
  parts <- list()
  for (n in c(80, 1000)) for (s in names(SCEN)) {
    f <- file.path(plan_dir, "results", sprintf("results_full_%s_n%d_%s.rds", mode, n, s))
    # the published n = 80 informative cells come from an earlier run with the
    # same seeds and options (ref/), used when results/ does not hold them
    if (n == 80 && s == "informative" && !file.exists(f))
      f <- file.path(plan_dir, "ref", if (mode == "fixed") "results_bench_synth_informative_n80.rds"
                     else "results_bench_synth_informative_n80_adaptive.rds")
    parts[[length(parts) + 1L]] <- rd(f, s)
  }
  d <- bind_rows(parts)
  if (preview) {
    # earlier reference run (n = 1000, gamma = 0.6, tau = 0.2): cells not yet in results/
    have <- if (nrow(d)) unique(paste(d$n, d$scenario, d$gamma, d$tau)) else character(0)
    for (s in names(SCEN)) {
      f <- file.path(plan_dir, "ref", if (mode == "fixed") sprintf("results_synth_scen_%s.rds", s)
                     else sprintf("results_bench_synth_%s_adaptive.rds", s))
      p <- rd(f, s, "prefill")
      if (is.null(p)) next
      p <- p %>% filter(n == 1000, !paste(n, scenario, gamma, tau) %in% have)
      d <- bind_rows(d, p)
    }
  }
  d
}
fx <- load_mode("fixed") %>% filter(criterion == "K_fixed")
ad <- load_mode("adaptive") %>% filter(method %in% names(METH), abs(tau - 0.2) < 1e-9)
if (quad_old) {
  is_new <- function(f) if (nzchar(quad_new)) grepl(quad_new, f) else rep(FALSE, length(f))
  pend_quad <- function(d) d %>% filter(!(method %in% c("Asymptotic_Wald", "Exact_Wald", "Asymptotic_Score") &
                                          !(n == 80 & abs(tau - 0.2) < 1e-9) & !is_new(file) & !qfix))
  fx <- pend_quad(fx); ad <- pend_quad(ad)
}
# U_b = M_b / K_b, with U_b = 0 for an empty selection
fx <- fx %>% mutate(U = ifelse(K > 0, M / K, 0))
ad <- ad %>% mutate(U = ifelse(K > 0, M / K, 0))
cat(sprintf("fixed rows: %d, adaptive rows: %d\n", nrow(fx), nrow(ad)))

MISSING <- if (preview) "-" else "--"
f2 <- function(x, d = 2) ifelse(is.na(x), MISSING, formatC(x, format = "f", digits = d))
# mark the cells taken from the earlier reference run
pf <- function(txt, src) txt
eq <- function(x, y) abs(x - y) < 1e-9

# ---- M-hat tables ------------------------------------------------------------
mhat_table <- function(n_val) {
  cols <- c(names(METH), "SuSiE_prior")
  s <- fx %>% filter(n == n_val, method %in% cols) %>%
    group_by(scenario, gamma, tau, method) %>%
    summarise(M = mean(M), reps = n(), src = first(src), .groups = "drop")
  L <- c("\\begin{table}[H]", "\\centering",
         sprintf("\\caption{\\textbf{Causal SNPs recovered at $n=%d$.} $\\hat M$ at fixed $K=15$, averaged over the three LD levels.}", n_val),
         sprintf("\\label{tab:mhat_n%d}", n_val), "\\footnotesize", "\\setlength{\\tabcolsep}{4.5pt}", "\\renewcommand{\\arraystretch}{0.88}",
         "\\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}}ccccccccc}", "\\toprule",
         "$\\gamma$ & $\\tau_j$ & NaW & AsW & ExW & AsS & NaM & ExM & SuSiE \\\\", "\\midrule")
  for (sc in names(SCEN)) {
    L <- c(L, sprintf("\\multicolumn{9}{c}{Scenario %s} \\\\", SCEN[[sc]]), "\\midrule")
    for (g in GAMMA) for (t in TAU) {
      sel <- function(m) which(s$scenario == sc & eq(s$gamma, g) & eq(s$tau, t) & s$method == m)
      v   <- sapply(cols, function(m) { i <- sel(m); if (length(i)) s$M[i] else NA })
      sr  <- sapply(cols, function(m) { i <- sel(m); if (length(i)) s$src[i] else NA })
      txt <- f2(v)
      # no bold cells: the text comments the comparisons (2026-12-10)
      txt <- pf(txt, sr)
      L <- c(L, paste0(if (eq(t, TAU[1])) sprintf("%.1f", g) else "", " & ", formatC(t, format = "g"),
                       " & ", paste(txt, collapse = " & "), " \\\\"))
    }
    if (sc != tail(names(SCEN), 1)) L <- c(L, "\\midrule")
  }
  c(L, "\\bottomrule", "\\end{tabular*}", "\\end{table}")
}

# ---- pi-hat tables -----------------------------------------------------------
pi_hat <- function(d, m1, m2) {
  a <- d %>% filter(method == m1) %>% select(b, rho_intra, U1 = U)
  b <- d %>% filter(method == m2) %>% select(b, rho_intra, U2 = U)
  j <- inner_join(a, b, by = c("b", "rho_intra"))
  if (!nrow(j)) return(NA_real_)
  mean((j$U1 > j$U2) + 0.5 * (j$U1 == j$U2))
}
# Lower triangle: the row method comes later in the order NaW, AsW, ExW, AsS,
# NaM, ExM. Since ties count 1/2, pi(A over B) = 1 - pi(B over A); a cell
# where the column method is ahead shows the column method's pi with a dagger,
# so every printed value is at least 0.5.
# A value within rounding of one half (v >= 0.495) is shown as 0.50, without dagger.
pi_cell <- function(v) ifelse(is.na(v), MISSING,
                              ifelse(v >= 0.495 - 1e-9, f2(pmax(v, 0.5)), paste0(f2(1 - v), "$^\\dagger$")))
# Main-text tables use a larger format; supplementary tables keep the compact one.
MAIN_PI   <- function(n_val, t_val) n_val == 80 && eq(t_val, 0.2)
MAIN_STOP <- function(n_val, sc) n_val == 80 && sc == "informative"
pi_table <- function(n_val, t_val) {
  rows <- names(METH)[2:6]; cols <- names(METH)[1:5]
  big <- MAIN_PI(n_val, t_val)
  sub <- function(x) if (big) sprintf("{\\scriptsize %s}", x) else x
  L <- c("\\begin{table}[H]", "\\centering",
         sprintf("\\caption{\\textbf{Paired probability of superiority at $n=%d$ and $\\tau_j=%s$.} $\\hat\\pi$ of the row method over the column method at fixed $K=15$, over the data sets of the three LD levels. A dagger marks the cells where the column method is ahead, with $\\hat\\pi$ of the column method over the row method.}",
                 n_val, formatC(t_val, format = "g")),
         sprintf("\\label{tab:pi_n%d_tau%s}", n_val, gsub("[.]", "", formatC(t_val, format = "g"))),
         if (big) c("\\footnotesize", "\\setlength{\\tabcolsep}{1pt}", "\\renewcommand{\\arraystretch}{1.2}")
         else c("\\scriptsize", "\\setlength{\\tabcolsep}{2.6pt}"),
         paste0("\\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}}l", paste(rep("ccc", 5), collapse = if (big) "@{\\hspace{3pt}}" else "@{\\hspace{6pt}}"), "}"), "\\toprule",
         paste0(" & ", paste(sprintf("\\multicolumn{3}{c}{%s}", METH[cols]), collapse = " & "), " \\\\"),
         paste(sprintf("\\cmidrule(lr){%d-%d}", seq(2, 14, 3), seq(4, 16, 3)), collapse = ""),
         # main format: sub-header one size smaller than the cells, as in the GEUVADIS pi table
         paste0(sub("$\\gamma$"), " & ", paste(rep(paste(sub(GAMMA), collapse = " & "), 5), collapse = " & "), " \\\\"),
         "\\midrule")
  for (sc in names(SCEN)) {
    L <- c(L, sprintf("\\multicolumn{16}{c}{Scenario %s} \\\\", SCEN[[sc]]), "\\midrule")
    for (i in seq_along(rows)) {
      cells <- character(0)
      for (j in seq_along(cols)) for (g in GAMMA) {
        if (j > i) { cells <- c(cells, ""); next }
        d <- fx %>% filter(n == n_val, scenario == sc, eq(gamma, g), eq(tau, t_val))
        cells <- c(cells, pf(pi_cell(pi_hat(d, rows[i], cols[j])), if (nrow(d)) d$src[1] else NA))
      }
      L <- c(L, paste0(METH[[rows[i]]], " & ", paste(cells, collapse = " & "), " \\\\"))
    }
    if (sc != tail(names(SCEN), 1)) L <- c(L, "\\midrule")
  }
  c(L, "\\bottomrule", "\\end{tabular*}", "\\end{table}")
}

# ---- stopping-rule tables ----------------------------------------------------
stop_table <- function(n_val, sc) {
  s <- ad %>% filter(n == n_val, scenario == sc, criterion %in% names(CRIT)) %>%
    group_by(gamma, method, criterion) %>%
    summarise(K = mean(K), M = mean(M), mu = mean(U), empty = mean(K == 0),
              src = first(src), .groups = "drop")
  L <- c("\\begin{table}[H]", "\\centering",
         sprintf("\\caption{\\textbf{Stopping rules at $n=%d$ under scenario %s.} Mean selected size $\\hat K$, causal SNPs recovered $\\hat M$ and proportion of true positives $\\hat\\mu$ at $\\tau_j=0.2$, averaged over the three LD levels.}",
                 n_val, sub(":.*", "", SCEN[[sc]])),
         sprintf("\\label{tab:stop_n%d_%s}", n_val, sc),
         if (MAIN_STOP(n_val, sc)) c("\\footnotesize", "\\setlength{\\tabcolsep}{3pt}", "\\renewcommand{\\arraystretch}{1.05}")
         else c("\\scriptsize", "\\setlength{\\tabcolsep}{3pt}", "\\renewcommand{\\arraystretch}{0.9}"),
         paste0("\\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}}l", paste(rep("ccc", 4), collapse = "@{\\hspace{8pt}}"), "}"), "\\toprule",
         paste0(" & ", paste(sprintf("\\multicolumn{3}{c}{%s}", CRIT), collapse = " & "), " \\\\"),
         paste(sprintf("\\cmidrule(lr){%d-%d}", seq(2, 11, 3), seq(4, 13, 3)), collapse = ""),
         paste0("Method & ", paste(rep("$\\hat K$ & $\\hat M$ & $\\hat\\mu$", 4), collapse = " & "), " \\\\"),
         "\\midrule")
  for (g in GAMMA) {
    L <- c(L, sprintf("\\multicolumn{13}{c}{$\\gamma=%.1f$} \\\\", g), "\\midrule")
    for (m in names(METH)) {
      cells <- unlist(lapply(names(CRIT), function(cr) {
        x <- s %>% filter(eq(gamma, g), method == m, criterion == cr)
        if (!nrow(x)) rep(MISSING, 3) else pf(c(f2(x$K, 1), f2(x$M), f2(x$mu)), x$src)
      }))
      L <- c(L, paste0(METH[[m]], " & ", paste(cells, collapse = " & "), " \\\\"))
    }
    if (!eq(g, tail(GAMMA, 1))) L <- c(L, "\\midrule")
  }
  emp <- s %>% filter(empty > 0)
  if (nrow(emp)) cat(sprintf("note: empty selections in tab_stop_n%d_%s (max share %.3f, criteria %s)\n",
                             n_val, sc, max(emp$empty), paste(unique(emp$criterion), collapse = ",")))
  c(L, "\\bottomrule", "\\end{tabular*}", "\\end{table}")
}

# ---- write -------------------------------------------------------------------
w <- function(x, f) { writeLines(x, file.path(out_dir, f)); cat("wrote", f, "\n") }
for (n_val in c(80, 1000)) w(mhat_table(n_val), sprintf("tab_mhat_n%d.tex", n_val))
w(pi_table(80, 0.2), "tab_pi_n80_tau02.tex")
w(pi_table(80, 0.5), "tab_pi_n80_tau05.tex")
w(pi_table(80, 1),   "tab_pi_n80_tau1.tex")
w(pi_table(1000, 0.2), "tab_pi_n1000_tau02.tex")
for (n_val in c(80, 1000)) for (sc in names(SCEN))
  w(stop_table(n_val, sc), sprintf("tab_stop_n%d_%s.tex", n_val, sc))

# Completeness report: number of data sets per cell (150 expected)
cnt <- fx %>% filter(method == "Naive_Wald") %>% count(n, scenario, gamma, tau, src, name = "reps")
cat(sprintf("fixed-K cells present: %d of 72, %d from the reference run (data sets per cell: %s)\n",
            nrow(cnt), sum(cnt$src == "prefill"), paste(range(cnt$reps), collapse = "-")))
cnt <- ad %>% filter(method == "Naive_Wald", criterion == "BIC") %>% count(n, scenario, gamma, src, name = "reps")
cat(sprintf("stopping-rule cells present: %d of 24, %d from the reference run (data sets per cell: %s)\n",
            nrow(cnt), sum(cnt$src == "prefill"), paste(range(cnt$reps), collapse = "-")))
