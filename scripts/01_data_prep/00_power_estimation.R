#!/usr/bin/env Rscript
# 00_power_estimation.R
# Power for two-sample MR with binary outcome (HNSCC, FinnGen R12).
# Formula: Burgess 2014, Sample size and power calculations in MR.
#   NCP    = beta^2 * N * R^2 * K * (1 - K)
#   power  = Phi(sqrt(NCP) - z_{alpha/2})
# Applies to single-SNP IV or pooled IV (R^2 is total variance explained).

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(readr); library(scales)
})
setwd(Sys.getenv("DRUGMR_ROOT", "/mnt/data3t/drugableMR"))
source("scripts/utils/save_fig_with_meta.R")
source("scripts/utils/config_loader.R")
cfg <- load_config()

n_cases    <- cfg$outcomes$primary$n_cases
n_controls <- cfg$outcomes$primary$n_controls
n_total    <- n_cases + n_controls
K          <- n_cases / n_total

n_tier1    <- as.integer(system2("awk", c("'NR>1{c++} END{print c}'",
                                           cfg$data$druggable_genes$tier1_tsv),
                                 stdout = TRUE))
alpha_bonf <- 0.05 / n_tier1
z_alpha    <- qnorm(1 - alpha_bonf / 2)

mr_power <- function(beta, R2, N, K, z_alpha) {
  ncp <- beta^2 * N * R2 * K * (1 - K)
  pnorm(sqrt(ncp) - z_alpha)
}

ORs <- c(1.05, 1.10, 1.15, 1.20, 1.30, 1.50, 2.00)
R2s <- c(0.005, 0.01, 0.02, 0.03, 0.05, 0.08, 0.10, 0.15)

grid <- expand_grid(OR = ORs, R2 = R2s) |>
  mutate(beta  = log(OR),
         power = mr_power(beta, R2, n_total, K, z_alpha))

write_tsv(grid, "results/tables/TableS_mr_power_grid.tsv")

min_R2_80 <- grid |>
  filter(power >= 0.80) |>
  group_by(OR) |>
  slice_min(R2, n = 1) |>
  ungroup() |>
  select(OR, min_R2_for_80pc_power = R2, power_at_min_R2 = power)
write_tsv(min_R2_80, "results/tables/TableS_mr_min_R2_for_80pc.tsv")

pal <- c("1.05"="#8c96c6","1.1"="#8c6bb1","1.15"="#88419d",
         "1.2"="#e6550d","1.3"="#fd8d3c","1.5"="#fdbe85","2"="#feedde")
ord <- as.character(sort(unique(grid$OR)))
grid$OR_f <- factor(grid$OR, levels = ord)

p <- ggplot(grid, aes(x = R2, y = power, color = OR_f, group = OR_f)) +
  geom_line(linewidth = 0.5) +
  geom_point(size = 0.8) +
  geom_hline(yintercept = 0.80, linetype = "dashed",
             linewidth = 0.3, color = "grey40") +
  scale_x_log10(breaks = R2s,
                labels = label_percent(accuracy = 0.1)) +
  scale_y_continuous(limits = c(0, 1),
                     breaks = seq(0, 1, 0.2)) +
  scale_color_brewer(palette = "Spectral", direction = -1, name = "OR") +
  labs(x = expression("Cis-IV  "*R^2),
       y = "Power",
       title = "MR power for HNSCC druggable-gene scan",
       subtitle = sprintf("n=%s cases / %s controls; \u03b1 = %0.2e (Bonferroni / %d)",
                          formatC(n_cases, big.mark=","),
                          formatC(n_controls, big.mark=","),
                          alpha_bonf, n_tier1))

save_fig_with_meta(
  plot      = p,
  out_base  = "results/figures/FigS_power_curves",
  width_cm  = 8,
  height_cm = 6,
  meta = list(
    title       = "MR power for HNSCC druggable-gene scan",
    panel       = "FigS Power",
    method      = "Burgess 2014 binary-outcome MR power formula: NCP = beta^2 * N * R^2 * K(1-K); power = Phi(sqrt(NCP) - z_{alpha/2}).",
    outcome     = cfg$outcomes$primary$label,
    n_cases     = n_cases,
    n_controls  = n_controls,
    K_case_prop = K,
    n_tier1_tested = n_tier1,
    alpha_bonf  = alpha_bonf,
    z_alpha_bonf = z_alpha,
    OR_levels   = ORs,
    R2_levels   = R2s,
    source_script = "scripts/01_data_prep/00_power_estimation.R",
    source_tables = c(
      "results/tables/TableS_mr_power_grid.tsv",
      "results/tables/TableS_mr_min_R2_for_80pc.tsv"
    )
  )
)

cat("\n[Power at 80% — minimum R^2 needed per OR]\n")
print(min_R2_80)
cat(sprintf("\nBonferroni alpha = %0.2e, z = %.3f, K = %.4f\n",
            alpha_bonf, z_alpha, K))
