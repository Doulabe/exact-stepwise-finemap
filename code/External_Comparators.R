# ==============================================================================
# File: External_Comparators.R
# Project: exact-stepwise-finemap (Exact association-test distributions for prior-informed stepwise SNP prioritization)
# Author: N.K. Doulabe 
#
# Description:
#   Wrapper functions for the external fine-mapping / variable-selection
#   methods used as benchmarks in the manuscript:
#       * SuSiE   (susieR::susie)
#       * LASSO   (glmnet::cv.glmnet, Tibshirani 1996)
#
#   Each wrapper returns a list with the same structure as the in-house
#   methods (NaW, AsW, ExW, AsS, NaM, ExM):
#
#       list(
#         indices    = integer vector of selected SNP indices (length <= K),
#         post.probs = numeric vector of PIPs (or proxy) over all m SNPs,
#         runtime    = elapsed wall-clock time in seconds
#       )
#
#   Plus a helper `evaluate_selection()` that returns standard metrics
#   (precision, recall, F1, FDR) for downstream comparison.
#
# Dependencies:
#   install.packages(c("susieR", "glmnet"))
# ==============================================================================

suppressPackageStartupMessages({
  library(susieR)
  library(glmnet)
})

# ------------------------------------------------------------------------------
# 1. SuSiE wrapper
# ------------------------------------------------------------------------------

#' Run SuSiE on standardized X and continuous Y
#'
#' @param X         Matrix (n x m), centered & scaled (as produced by Generate.X).
#' @param Y         Numeric vector of length n.
#' @param K         Maximum number of selected SNPs (top-K by PIP). If NULL,
#'                  takes union of credible sets.
#' @param L         Maximum number of single-effect components (default 10).
#' @param prior_p  Optional prior inclusion probability vector (length m).
#'                  Passed to susie via `prior_weights`.
#' @param coverage  Credible-set coverage level (default 0.95).
#' @param ...       Passed to susieR::susie.
#'
#' @return list(indices, post.probs, runtime, cs).
run_susie <- function(X, Y, K = NULL, L = 10L,
                      prior_p = NULL, coverage = 0.95, ...) {
  t0 <- Sys.time()
  fit <- susieR::susie(
    X, as.numeric(Y),
    L              = L,
    prior_weights  = prior_p,
    coverage       = coverage,
    standardize    = FALSE,   # we already scaled in Generate.X
    intercept      = TRUE,
    ...
  )
  runtime <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

  pip <- as.numeric(fit$pip)
  m   <- ncol(X)
  if (length(pip) != m) pip <- c(pip, rep(0, m - length(pip)))

  if (is.null(K)) {
    cs_list <- fit$sets$cs
    sel <- if (is.null(cs_list)) integer(0) else sort(unique(unlist(cs_list)))
  } else {
    sel <- order(pip, decreasing = TRUE)[seq_len(min(K, m))]
  }

  list(indices = as.integer(sel),
       post.probs = pip,
       runtime = runtime,
       cs = fit$sets)
}

# ------------------------------------------------------------------------------
# 2. LASSO wrapper (cv.glmnet)
# ------------------------------------------------------------------------------

#' Run LASSO with cross-validated lambda
#'
#' @param X            Matrix (n x m).
#' @param Y            Numeric vector of length n.
#' @param K            Optional cap on selected SNPs (top-K by |coef|). If NULL,
#'                     returns all non-zero coefficients at lambda.1se.
#' @param lambda_rule  One of "min" or "1se" (default).
#' @param nfolds       CV folds (default 10).
#' @param ...          Passed to glmnet::cv.glmnet.
#'
#' @return list(indices, post.probs, runtime). Note: post.probs is the
#'         absolute coefficient (proxy for "evidence"), not a true PIP.
run_lasso <- function(X, Y, K = NULL,
                      lambda_rule = c("1se", "min"),
                      nfolds = 10L, ...) {
  lambda_rule <- match.arg(lambda_rule)
  t0 <- Sys.time()
  fit <- glmnet::cv.glmnet(
    X, as.numeric(Y),
    family = "gaussian",
    alpha  = 1,           # LASSO
    nfolds = nfolds,
    standardize = FALSE,
    ...
  )
  runtime <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

  lam <- if (lambda_rule == "1se") fit$lambda.1se else fit$lambda.min
  coefs <- as.numeric(coef(fit, s = lam))[-1L]  # drop intercept
  m <- length(coefs)
  ev <- abs(coefs) / max(abs(coefs) + 1e-12)    # normalized magnitude in [0,1]

  if (is.null(K)) {
    sel <- which(coefs != 0)
  } else {
    sel <- order(ev, decreasing = TRUE)[seq_len(min(K, m))]
    sel <- sel[ev[sel] > 0]
  }

  list(indices = as.integer(sel),
       post.probs = ev,
       runtime = runtime)
}

# ------------------------------------------------------------------------------
# 3. Helper — evaluation metrics
# ------------------------------------------------------------------------------

#' Compute precision / recall / F1 / FDR for a selection vs ground truth
#'
#' @param selected     integer vector of selected SNP indices.
#' @param true_causal  integer vector of indices of true causal SNPs.
#' @param m            total number of SNPs.
#'
#' @return named list with precision, recall, F1, FDR, M (TP), K (set size).
evaluate_selection <- function(selected, true_causal, m) {
  K  <- length(selected)
  TP <- length(intersect(selected, true_causal))
  FP <- K - TP
  FN <- length(setdiff(true_causal, selected))

  precision <- if (K == 0) NA_real_ else TP / K
  recall    <- if (length(true_causal) == 0) NA_real_ else TP / length(true_causal)
  # F1 = 2TP / (K + |C|): the harmonic mean of precision and recall, set to 0
  # when no causal variant is selected (including an empty selection), so that
  # averages over replications do not drop the failures.
  F1        <- if (length(true_causal) == 0) NA_real_ else 2 * TP / (K + length(true_causal))
  FDR <- if (K == 0) NA_real_ else FP / K

  list(M = TP, K = K, FP = FP, FN = FN,
       precision = precision, recall = recall, F1 = F1, FDR = FDR)
}

# ------------------------------------------------------------------------------
# 4. Quick smoke test (disabled in the public release; this file is always
#    sourced as a function library, never executed standalone).
# ------------------------------------------------------------------------------
if (FALSE) {
  source("Generate_XY_realistic.R")
  set.seed(2026)
  n <- 200; m <- 300
  X_t <- Generate.X(n = n, r = 0.2, m = m, f = 0.2)
  beta_t <- c(0, rep(0.6, 5), rep(0, m - 5))
  Y_t <- Generate.Y(n = n, X = X_t, beta = beta_t, sigma = 1)

  cat("\n--- Smoke test: SuSiE ---\n")
  s <- run_susie(X_t, Y_t, K = 5)
  print(s$indices); cat("runtime:", s$runtime, "s\n")

  cat("\n--- Smoke test: LASSO ---\n")
  l <- run_lasso(X_t, Y_t, K = 5)
  print(l$indices); cat("runtime:", l$runtime, "s\n")

  cat("\nMetrics vs truth (1:5):\n")
  print(evaluate_selection(s$indices, 1:5, m))
}
