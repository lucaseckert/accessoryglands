## Posterior contrasts (rate ratios) for the primary analysis: treeblock,
## 12-parameter model, with gain/loss priors (target contr_long_ag_mcmc_tb).
## Redraws Fig. 2 of the paper (../figures.R) in the style of the talk's other
## contrast figures: violins of the posterior draws, gains dark grey and
## losses light grey, with medians and 95% quantile intervals.
## Usage: Rscript results_contrasts_plot.R <out.png>
library(ggplot2); theme_set(theme_bw(base_size = 15))
out_file <- commandArgs(trailingOnly = TRUE)[1]

## (the targets store is in the project root, one level up)
contr <- targets::tar_read(contr_long_ag_mcmc_tb, store = here::here("_targets"))
contr <- subset(contr, contrast %in% c("pc", "sc", "pcxsc") & rate %in% c("gain", "loss"))
contr$ratio <- exp(contr$value)
## first level at the bottom: interaction, group spawning, male care
contr$contrast <- factor(contr$contrast, levels = c("pcxsc", "sc", "pc"),
                         labels = c("interaction", "group spawning", "male care"))
## (loss first, so that the gain violin is drawn above it)
contr$rate <- factor(contr$rate, levels = c("loss", "gain"))

summ <- do.call(data.frame, aggregate(ratio ~ contrast + rate, data = contr, FUN = function(x) {
  c(mid = median(x), lo = quantile(x, 0.025, names = FALSE), hi = quantile(x, 0.975, names = FALSE))
}))
names(summ) <- sub("^ratio\\.", "", names(summ))

rate_cols <- c(loss = "grey80", gain = "grey30")
dodge <- position_dodge(width = 0.8)
gg <- ggplot(contr, aes(ratio, contrast, group = interaction(contrast, rate))) +
  geom_vline(xintercept = 1, linetype = "dotted") +
  geom_violin(aes(fill = rate, colour = rate), position = dodge, width = 0.8,
              scale = "width", linewidth = 0.3, alpha = 0.85) +
  geom_linerange(data = summ, aes(x = mid, xmin = lo, xmax = hi), position = dodge,
                 linewidth = 0.5) +
  geom_point(data = summ, aes(x = mid, shape = rate), position = dodge, size = 1.8,
             fill = "white") +
  scale_x_log10(breaks = 10^(-2:2), labels = scales::label_number(drop0trailing = TRUE)) +
  scale_fill_manual(values = rate_cols, breaks = c("loss", "gain"), name = NULL) +
  scale_colour_manual(values = colorspace::darken(rate_cols, 0.3), guide = "none") +
  scale_shape_manual(values = c(loss = 21, gain = 16), guide = "none") +
  guides(fill = guide_legend(override.aes = list(colour = NA, alpha = 1))) +
  labs(x = "transition rate ratio", y = NULL) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        legend.position = "top")

ggsave(out_file, gg, width = 8, height = 6, dpi = 300)
