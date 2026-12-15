# =============================================================================
# File: figure_budget_curve.R
# Project: exact-stepwise-finemap (Exact association-test distributions for prior-informed stepwise SNP prioritization)
# Author: N.K. Doulabe
#
# Support-versus-selection-size curve for the GEUVADIS application: mean proportion
# of LD-aware supported variants among the first K' selected variants, K' = 1..5, for the joint
# stepwise scores (ExM, NaM) and SuSiE, under the TSS-proximity prior.
# Selections are stored in path / PIP order, so the curve needs no re-run.
#
# Usage (from code/):
#   Rscript figure_budget_curve.R \
#     --results ../results_geuvadis_real_ld.rds \
#     --rds_dir ../geuvadis_rds --prior tss --out ../Figure_budget_curve.pdf
# =============================================================================
suppressPackageStartupMessages({library(dplyr); library(ggplot2)})

cfg <- list(results = "../results_geuvadis_real_ld.rds",
            rds_dir = "../geuvadis_rds",
            prior   = "tss",
            r_clust = 0.7, rep_alpha = 0.05, Kmax = 5L,
            out     = "../Figure_budget_curve.pdf")
a <- commandArgs(trailingOnly = TRUE)
for (k in names(cfg)) {
  i <- match(paste0("--", k), a)
  if (!is.na(i)) cfg[[k]] <- methods::as(a[i + 1L], class(cfg[[k]]))
}

res   <- readRDS(cfg$results)
genes <- res$genes
METH  <- c(ExM = paste0(cfg$prior, ".ExM.fixedK"), NaM = paste0(cfg$prior, ".NaM.fixedK"),
           SuSiE = paste0(cfg$prior, ".SuSiE.fixedK"))

rate <- array(NA_real_, dim = c(length(genes), length(METH), cfg$Kmax),
              dimnames = list(genes, names(METH), NULL))
for (i in seq_along(genes)) {
  mg <- res$marginals[[i]]
  gx <- readRDS(file.path(cfg$rds_dir, sprintf("geuvadis_%s.rds", genes[i])))
  Gv <- gx$G_yri[, match(mg$pos, gx$pos), drop = FALSE]
  n_v <- nrow(Gv)
  t_crit <- qt(1 - cfg$rep_alpha / 2, df = n_v - 2)
  t_all  <- mg$r_yri * sqrt((n_v - 2) / pmax(1 - mg$r_yri^2, 1e-12))
  rep_set <- which((sign(mg$r_yri) == sign(mg$r_eur)) & (abs(t_all) > t_crit))
  for (mn in names(METH)) {
    sel <- match(res$selections[[i]][[METH[[mn]]]], mg$pos)
    sel <- sel[!is.na(sel)]
    if (!length(sel)) next
    cred <- if (length(rep_set)) {
      ldC <- suppressWarnings(abs(cor(Gv[, sel, drop = FALSE], Gv[, rep_set, drop = FALSE])))
      ldC[is.na(ldC)] <- 0
      rowSums(ldC >= cfg$r_clust) > 0
    } else rep(FALSE, length(sel))
    for (K in seq_len(cfg$Kmax)) {
      kk <- min(K, length(sel))
      rate[i, mn, K] <- mean(cred[seq_len(kk)])
    }
  }
}
curve <- apply(rate, c(2, 3), mean, na.rm = TRUE)
cat("Mean proportion of supported variants by selection size K' (prior:", cfg$prior, ")\n")
print(round(curve, 3))

cols <- c(ExM = "#D55E00", NaM = "#E69F00", SuSiE = "#0072B2")
shps <- c(ExM = 16, NaM = 17, SuSiE = 15)
cd <- data.frame(method = factor(rep(rownames(curve), times = cfg$Kmax), levels = names(cols)),
                 K = rep(seq_len(cfg$Kmax), each = nrow(curve)),
                 rate = as.vector(curve))

# Same ggplot2 style and size as Figure 1 (figure_premium_vs_n.R).
p <- ggplot(cd, aes(K, rate, colour = method, shape = method)) +
  geom_line(linewidth = 0.9) + geom_point(size = 2.6) +
  scale_x_continuous(breaks = seq_len(cfg$Kmax)) +
  scale_colour_manual(values = cols) +
  scale_shape_manual(values = shps) +
  labs(x = "Selection size  K'", y = "Proportion of supported variants",
       colour = NULL, shape = NULL) +
  theme_bw(base_size = 12) +
  theme(legend.position = "inside",
        legend.position.inside = c(0.02, 0.02), legend.justification = c(0, 0),
        legend.background = element_rect(fill = alpha("white", 0.75), colour = NA),
        plot.margin = margin(t = 6, r = 10, b = 4, l = 8),
        axis.title.y = element_text(margin = margin(r = 6)))

ggsave(cfg$out, p, width = 5.5, height = 3.6)
cat("Wrote", cfg$out, "\n")
