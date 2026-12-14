## adapted from corHMM_RTMB_paper/hyperprior_plot.R (edit there first): local
## paths, PNG only. Usage: Rscript rtmb_paper/hyperprior_plot.R <out.png>
## plot prior distributions of a single transition rate, as expected numbers
## of changes over the whole 607-species tree (computed in hyperprior.R)
library(ggplot2); theme_set(theme_bw())
rp <- function(...) here::here("AG_statssem", "rtmb_paper", ...)
out_file <- commandArgs(trailingOnly = TRUE)[1]
source(rp("empirical", "R", "geom_violin_hybrid.R"))
## prior_colour(): the colours of the contrast and count figures
source(rp("empirical", "R", "methods.R"))

## rate_prior_df, prior_families, okabe_ito, pzero
load(rp("results", "hyperprior.rda"))
## talk only: the RJ prior of the 12-parameter model actually fitted (the
## case pipeline's flat-likelihood draws, with BayesTraits' restrictions),
## instead of hyperprior.R's 8- and 24-rate versions. One free rate from each
## of the 12 groups of restricted rates; expected changes = rate x total
## branch length of the first tree of the tree block, as in hyperprior.R
rj12 <- readRDS(rp("results", "accessory_glands", "fits", "rj_prior_draws.rds"))
rj12_free <- c("q15", "q26", "q37", "q48", "q51", "q62", "q73", "q84",
               "q12", "q13", "q21", "q31")
rj12_q <- unlist(rj12[rj12_free], use.names = FALSE)
tree_len <- sum(readRDS(here::here("data", "treeBlock.rds"))[[1]]$edge.length)
rj_family <- grep("RJ", levels(rate_prior_df$family), value = TRUE)
rate_prior_df <- subset(rate_prior_df, family != rj_family)
rate_prior_df$variant <- factor(rate_prior_df$variant,
                                levels = c(levels(rate_prior_df$variant), "12 parameters"))
rate_prior_df <- rbind(rate_prior_df,
                       data.frame(family = factor(rj_family, levels = levels(rate_prior_df$family)),
                                  variant = factor("12 parameters", levels = levels(rate_prior_df$variant)),
                                  shade = factor("dark", levels = levels(rate_prior_df$shade)),
                                  m = rj12_q * tree_len))
pzero <- c("12 parameters" = mean(rj12_q == 0))
## talk only: priors in the same order as the contrast and count figures
rate_prior_df$family <- factor(rate_prior_df$family,
                               levels = prior_families[c(5, 6, 1, 2, 3, 4)])
## talk only: colours and labels as in the contrast and count figures, by
## prior name (std_priors in methods.R); the wide Eckert et al. prior is grey
std_name <- setNames(c("U(0, 100)", "Exp(mean 10)", "hyperprior", "RJ hyperprior",
                       "Eckert et al.", "May & Moore"), prior_families)
rate_prior_df$col_key <- ifelse(rate_prior_df$variant == "wide", "Eckert et al., wide",
                                std_name[as.character(rate_prior_df$family)])
col_keys <- unique(rate_prior_df$col_key)
key_cols <- setNames(prior_colour(col_keys), col_keys)
family_labels <- setNames(c("Uniform(0, 100)", "Exp(mean 10)", "Gamma +\nhyperprior",
                            "reversible jump +\nGamma hyperprior", "Eckert et al.",
                            "May & Moore"), prior_families)

## dark = Okabe-Ito colour; light = same hue, lower chroma and higher luminance
shade_cols <- c(setNames(okabe_ito, paste(prior_families, "dark")),
                setNames(colorspace::lighten(colorspace::desaturate(okabe_ito, 0.3),
                                             0.45, space = "HCL"),
                         paste(prior_families, "light")))
rate_prior_df$fill_key <- paste(rate_prior_df$family, rate_prior_df$shade)
## dodging groups: one per family x variant (variant alone would pool across families)
rate_prior_df$grp <- interaction(rate_prior_df$family, rate_prior_df$variant, drop = TRUE)

## the gamma-hyperprior draws extend down to ~1e-300 (shape near 0), and
## the RJ prior has zeros: all values below m_min are set to m_low, where
## the axis is labelled "< m_min", and drawn by geom_violin_hybrid() as a
## point mass (a circle, commensurate with the violin). The axis extends
## below m_low to make room for the circles and the labels under them: the
## fraction of each prior below m_min (computed before clamping; RJ zeros
## left out, since P(q=0) is labelled separately for those violins).
## m_min = 1: fewer than one expected change on the tree
m_min_log10 <- 0
m_min <- 10^m_min_log10
m_low <- m_min/10
m_lims <- c(m_min * 10^-2.9, 2.5e7)
below_df <- subset(rate_prior_df, !(variant %in% names(pzero) & m == 0)) |>
    aggregate(m ~ variant + family, data = _,
              FUN = \(m) mean(m < m_min)) |>
    subset(m > 0.001) |>
    transform(label = sprintf("%.1f%% below", 100 * m),
              grp = interaction(family, variant, drop = TRUE))

## labels above each violin of a dark/light pair
variant_df <- unique(rate_prior_df[rate_prior_df$variant != "", c("family", "variant")]) |>
  transform(label = sub(" \\(2x2x2\\)", "", variant),
            grp = interaction(family, variant, drop = TRUE))
## P(q=0) labels at the bottom of the RJ violins
pzero_df <- subset(variant_df, variant %in% names(pzero)) |>
  transform(label = sprintf("P(q=0)\n= %.2f", pzero[as.character(variant)]))
## talk only: only one RJ variant is shown, so it needs no label above it
variant_df <- subset(variant_df, !(variant %in% names(pzero)))
below_df <- rbind(below_df[c("family", "variant", "label", "grp")],
                  pzero_df[c("family", "variant", "label", "grp")])

dodge <- position_dodge(width = 0.9)

gg_rate_priors_0 <- ggplot(rate_prior_df,
                         aes(family, m, fill = col_key, colour = col_key, group = grp)) +
  geom_violin_hybrid(discrete = m_low, position = dodge, scale = "width", width = 0.9,
                     alpha = 0.8, linewidth = 0.3) +
  ## medians (of all draws, including the point masses)
  stat_summary(fun = median, fun.min = median, fun.max = median, geom = "errorbar",
               position = dodge, width = 0.3, linewidth = 0.4, show.legend = FALSE) +
  ## y must be an aesthetic (not a parameter) for position_dodge()
  geom_text(data = variant_df, aes(family, y = 1e7, label = label, group = grp),
            vjust = -0.3, size = 2.8, lineheight = 0.9, colour = "black",
            position = dodge, inherit.aes = FALSE) +
  ## (y = -Inf would become NaN under the log10 scale)
  geom_text(data = below_df, aes(family, y = m_lims[1], label = label, group = grp),
            vjust = -0.1, size = 2.6, lineheight = 0.85, colour = "black",
            position = dodge, inherit.aes = FALSE) +
  scale_fill_manual(values = key_cols, guide = "none") +
  scale_colour_manual(values = colorspace::darken(key_cols, 0.2), guide = "none") +
  scale_x_discrete(labels = family_labels) +
  labs(x = NULL, y = "expected number of changes\non the tree") +
    theme(panel.grid.minor = element_blank())

gg_rate_priors <- gg_rate_priors_0 +
    scale_y_log10(breaks = c(m_low, 10^(log10(m_min):7)),
                  labels = c(if (m_min_log10 == 0) expression("" < 1) else
                               as.expression(bquote("" < 10^.(m_min_log10))),
                             scales::label_log()(10^(log10(m_min):7)))) +
    coord_cartesian(ylim = m_lims, clip = "off")


rate_prior_df_clamp <- rate_prior_df |>
    transform(m = ifelse(m < m_min, m_low, m))

gg_rate_priors <- gg_rate_priors + rate_prior_df_clamp



ggsave(out_file, gg_rate_priors, width = 10, height = 5.5, dpi = 300)
