# =============================================================================
# File: figure_premium_by_prior.R
# Project: exact-stepwise-finemap (Exact association-test distributions for prior-informed stepwise SNP prioritization)
# Author: N.K. Doulabe
#
# Companion to Figure 1 (gain of the exact Wald law against sample size):
# the same sweep under the uniform and misspecified priors, isolating what the
# exact calibration contributes without an informative prior. The gain is
# specific to the informative-prior setting: without it, selection reduces to
# (near-)monotone functions of the same statistics and the exact and
# asymptotic variants select essentially the same candidates.
#
# Usage (from code/):
#   Rscript figure_premium_by_prior.R \
#     --informative ../results_synth_premium_vs_n.rds \
#     --uniform ../results_synth_premium_vs_n_uniform.rds \
#     --misspecified ../results_synth_premium_vs_n_misspecified.rds \
#     --out ../Figure_premium_by_prior.pdf
#
# The uniform and misspecified sweeps exist at rho = 0.95 only, so all three
# curves are drawn at rho = 0.95 (Figure 1 averages over rho in {0.8,0.95,0.98}).
# Same ggplot2 style and size as Figure 1 (figure_premium_vs_n.R).
# =============================================================================
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(ggplot2)})

cfg <- list(informative = "../results_synth_premium_vs_n.rds",
            uniform = "../results_synth_premium_vs_n_uniform.rds",
            misspecified = "../results_synth_premium_vs_n_misspecified.rds",
            rho = "0.95",
            out = "../Figure_premium_by_prior.pdf")
a <- commandArgs(trailingOnly = TRUE)
for (k in names(cfg)) {
  i <- match(paste0("--", k), a)
  if (!is.na(i)) cfg[[k]] <- a[i + 1L]
}

prem <- function(f, lab) {
  readRDS(f)$all_results %>%
    filter(method %in% c("Asymptotic_Wald", "Exact_Wald"),
           abs(rho_intra - as.numeric(cfg$rho)) < 1e-8) %>%
    group_by(method, n) %>% summarise(M = mean(M), .groups = "drop") %>%
    pivot_wider(names_from = method, values_from = M) %>%
    transmute(n = n, d = Exact_Wald - Asymptotic_Wald, prior = lab) %>% arrange(n)
}
d <- bind_rows(prem(cfg$informative, "Informative"),
               prem(cfg$uniform, "Uniform"),
               prem(cfg$misspecified, "Misspecified"))
print(as.data.frame(pivot_wider(d, names_from = prior, values_from = d)), row.names = FALSE)

cols <- c(Informative = "#D55E00", Uniform = "#0072B2", Misspecified = "#009E73")
shps <- c(Informative = 16, Uniform = 17, Misspecified = 15)
d$prior <- factor(d$prior, levels = names(cols))

p <- ggplot(d, aes(n, d, colour = prior, shape = prior)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey55") +
  geom_line(linewidth = 0.9) + geom_point(size = 2.6) +
  scale_x_log10(breaks = sort(unique(d$n))) +
  scale_colour_manual(values = cols) +
  scale_shape_manual(values = shps) +
  labs(x = "Sample size  n  (log scale)",
       y = expression("Difference in " * hat(M)), colour = NULL, shape = NULL) +
  theme_bw(base_size = 12) +
  theme(legend.position = "inside",
        legend.position.inside = c(0.98, 0.98), legend.justification = c(1, 1),
        legend.background = element_rect(fill = alpha("white", 0.75), colour = NA),
        plot.margin = margin(t = 6, r = 10, b = 4, l = 8),
        axis.title.y = element_text(margin = margin(r = 6)))

ggsave(cfg$out, p, width = 5.5, height = 3.6)
cat("Wrote", cfg$out, "\n")
