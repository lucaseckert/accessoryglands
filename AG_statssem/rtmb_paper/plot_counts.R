## adapted from corHMM_RTMB_paper/empirical/plot_counts.R (edit there first):
## accessory glands only (the right panel of the paper's figure), local paths,
## PNG only. Usage: Rscript rtmb_paper/plot_counts.R <out.png>
## Posterior numbers of gains and losses of the focal trait (estrus
## advertisement for the primates, accessory glands for the fish) on the tree,
## from the stochastic maps of empirical/transition_counts.R: one row per
## prior, with the same choice of sampler per prior as the contrast subsets
## (one_sampler() in empirical/R/methods.R) and the same colours; dodged
## violins of the per-draw counts (gains dark, losses light) with medians and
## 95% quantile intervals; one panel per case. Usage:
##   Rscript empirical/plot_counts.R
## Reads results/<case>/{draws.rds,diagnostics.csv,transition_counts/maps.rds};
## writes results/transition_counts.{pdf,png}.
library(ggplot2); theme_set(theme_bw(base_size = 15))
rp <- function(...) here::here("AG_statssem", "rtmb_paper", ...)
out_file <- commandArgs(trailingOnly = TRUE)[1]
source(rp("empirical", "R", "methods.R"))

cases <- c(accessory_glands = "accessory glands")
focal <- c(accessory_glands = "ag")

dd <- do.call(rbind, lapply(names(cases), function(cs) {
  dir <- rp("results", cs)
  d <- readRDS(file.path(dir, "draws.rds"))
  dg <- read_diagnostics(dir)
  m <- one_sampler(names(d$posterior), d, dg)
  fits <- setNames(vapply(m, fit_name, "", dg = dg), m)
  cn <- readRDS(file.path(dir, "transition_counts", "maps.rds"))$counts
  cn <- subset(cn, trait == focal[[cs]] & fit %in% fits)
  if (!all(fits %in% cn$fit)) stop("no maps for ", paste(setdiff(fits, cn$fit), collapse = ", "))
  tot <- aggregate(n ~ fit + draw + direction, data = cn, FUN = sum)
  tot$method <- names(fits)[match(tot$fit, fits)]
  cbind(case = cases[[cs]], tot)
}))
dd$prior <- prior_of(dd$method)
dd$sampler <- ifelse(grepl("^BayesTraits", dd$method), "BayesTraits", "RTMB-HMC")
## priors in the standard order, the first at the top
prior_levels <- c(intersect(std_priors[1], dd$prior), setdiff(unique(dd$prior), std_priors),
                  intersect(std_priors[-1], dd$prior))
dd$prior <- factor(dd$prior, levels = rev(prior_levels))
dd$case <- factor(dd$case, levels = cases)
dd$direction <- factor(dd$direction, levels = c("loss", "gain"))

summ <- do.call(data.frame, aggregate(n ~ case + prior + direction, data = dd, FUN = function(x) {
  c(mid = median(x), lo = quantile(x, 0.025, names = FALSE), hi = quantile(x, 0.975, names = FALSE))
}))
names(summ) <- sub("^n\\.", "", names(summ))
samplers <- unique(dd[c("case", "prior", "sampler")])

## counts include zeros, so the axis is log10(1 + n)
log1p10 <- scales::trans_new("log1p10", function(x) log10(1 + x), function(y) 10^y - 1,
                             domain = c(0, Inf))
count_breaks <- c(0, 10, 100, 1000, 1e4)
dodge <- position_dodge(width = 0.8)
gg <- ggplot(dd, aes(n, prior, group = interaction(prior, direction))) +
  ## talk only: median numbers of losses (9) and gains (20) from the stochastic
  ## character mapping in Eckert et al.
  geom_vline(xintercept = 9, linetype = "dotted", colour = "grey70", linewidth = 0.8) +
  geom_vline(xintercept = 20, linetype = "dotted", colour = "grey30", linewidth = 0.8) +
  geom_violin(aes(fill = prior, colour = prior, alpha = direction), position = dodge, width = 0.8,
              scale = "width", linewidth = 0.3) +
  geom_linerange(data = summ, aes(x = mid, xmin = lo, xmax = hi), position = dodge,
                 linewidth = 0.5) +
  geom_point(data = summ, aes(x = mid, shape = direction), position = dodge, size = 1.6,
             fill = "white") +
  ## (talk only: no sampler labels and no panel strip)
  scale_x_continuous(trans = log1p10, breaks = count_breaks,
                     labels = scales::label_comma(), limits = c(0, NA)) +
  scale_fill_manual(values = setNames(prior_colour(levels(dd$prior)), levels(dd$prior)),
                    guide = "none") +
  scale_colour_manual(values = setNames(prior_colour(levels(dd$prior)), levels(dd$prior)),
                      guide = "none") +
  scale_alpha_manual(values = c(loss = 0.25, gain = 0.85), breaks = c("loss", "gain"),
                     name = NULL) +
  scale_shape_manual(values = c(loss = 21, gain = 16), guide = "none") +
  guides(alpha = guide_legend(override.aes = list(fill = "grey30", colour = NA))) +
  ## talk only: prior labels as in the contrast figures (plot_case.R)
  scale_y_discrete(labels = \(x) {
    x <- sub("^U\\(", "Uniform(", x)
    x <- sub("^hyperprior", "Gamma + hyperprior", x)
    sub("^RJ hyperprior", "reversible jump +\nGamma hyperprior", x)
  }) +
  labs(x = "number of changes on the tree (log(1 + n) scale)", y = NULL) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        legend.position = "top", panel.spacing = grid::unit(0, "pt"))

height <- 1.5 + 0.7 * nlevels(dd$prior)
ggsave(out_file, gg, width = 8, height = height, dpi = 300)
