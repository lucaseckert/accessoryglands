## Sensitivity-analysis figure (as in the supplement, "Sensitivity analyses"):
## contrasts (rate ratios) and 95% intervals for each fitting method, from
## sensitivity_refit.rda (sensitivity_refit.R).
## usage: Rscript sensitivity_refit_plot.R <out.png> [--terms=pc_gain,...]
##   --terms: plot only these contrasts (e.g. the zoomed slide)
library(ggplot2)
library(dplyr)
theme_set(theme_bw(base_size = 16))

args <- commandArgs(trailingOnly = TRUE)
out_file <- args[1]
terms_arg <- grep("^--terms=", args, value = TRUE)

load(here::here("AG_statssem", "sensitivity_refit.rda"))

method_levs <- c(mcmc_tb = "MCMC + tree block",
                 mcmc_0 = "MCMC (consensus tree)",
                 mcmc_tb_nogainloss = "MCMC (no gain/loss priors)",
                 full = "MCMC (24-parameter model)",
                 model_pcsc = "MLE",
                 model_pcsc_add = "MLE (no interactions)",
                 model_pcsc_prior = "MAP (MLE + priors)",
                 model_pcsc_prior_nomiss = "MAP (complete data only)")
## bottom to top in the plot (coord_flip)
contr_levs <- c("sc_loss", "pc_loss", "pcxsc_loss", "sc_gain", "pc_gain", "pcxsc_gain")
plot_terms <- if (length(terms_arg)) strsplit(sub("^--terms=", "", terms_arg), ",")[[1]] else contr_levs
stopifnot(all(plot_terms %in% contr_levs))

## plotted range; estimates and interval ends beyond it (including undefined
## Wald intervals) are drawn at its edges
lims <- c(1e-2, 1e3)
clamp <- function(x) pmin(pmax(x, log(lims[1])), log(lims[2]))
dd <- (sens_contr
    |> filter(term %in% plot_terms)
    |> mutate(lwr = ifelse(is.na(lwr), -Inf, lwr),
              upr = ifelse(is.na(upr), Inf, upr),
              across(c(estimate, lwr, upr), ~ exp(clamp(.))),
              term = factor(term, levels = intersect(contr_levs, plot_terms)),
              ## reversed, so that the legend and the dodged bars both read top to bottom
              method = factor(method_levs[method], levels = rev(method_levs)))
)

dodge <- position_dodge(width = 0.7)
gg <- (ggplot(dd, aes(term, estimate, ymin = lwr, ymax = upr,
                      colour = method, shape = method))
    + geom_hline(yintercept = 1, lty = 2)
    + geom_linerange(position = dodge, key_glyph = "path", linewidth = 0.8)
    + geom_point(position = dodge, size = 2.5)
    ## Okabe-Ito without black and yellow (6 colours), plus a darker yellow
    ## and a grey for methods 7 and 8
    + scale_colour_manual(values = setNames(c("#E69F00", "#56B4E9", "#009E73", "#0072B2",
                                              "#D55E00", "#CC79A7", "#B8A100", "#888888"),
                                            method_levs),
                          breaks = unname(method_levs))
    + scale_shape_manual(values = c(scales::shape_pal(solid = TRUE)(6), 9, 10),
                         breaks = unname(method_levs))
    + scale_y_log10(limits = lims, breaks = 10^seq(-2, 3),
                    labels = function(x) sprintf("%g", x),
                    expand = expansion(0, 0))
    + coord_flip()
    + labs(y = "transition rate ratio", x = "", colour = NULL, shape = NULL)
    + theme(panel.grid.minor = element_blank())
)

height <- 1.5 + 0.9 * length(plot_terms)
ggsave(out_file, gg, width = 10, height = max(height, 3.5), dpi = 150)
