## adapted from corHMM_RTMB_paper/empirical/plot_case.R (edit there first):
## local paths; --out=<file.png> writes only that PNG; --width=<in> sets the
## figure width (default 8 in per column)
## Prior and posterior distributions of the contrasts of an empirical case
## (run_case() in empirical/R/case.R: e.g. empirical/primates.R), as rate
## ratios on a log scale: for each Bayesian method, dodged hybrid violins
## (prior light, posterior dark; geom_violin_hybrid(): point masses at the
## clamp limits and at ratio 1 drawn as circles) with medians, 95% quantile
## intervals and the posterior P(ratio > 1), plus the ML estimate with Wald
## and profile confidence intervals; one panel per contrast. Usage:
##   Rscript empirical/plot_case.R [draws.rds] [--contrasts=a,b] [--methods=regex] [--name=name]
##     [--aspect=r] [--one-sampler] [--add-footnotes]
## Reads the case's draws.rds (default results/primates/draws.rds) and writes
## <name>.{pdf,png} (default contrast) in the same directory. --contrasts
## plots only those contrasts; --methods only the Bayesian methods matching
## the (Perl) regular expression (ML rows are always shown); --aspect fixes
## each panel's height/width ratio (e.g. 1: square panels); --one-sampler
## shows one sampler per prior (see below; needs diagnostics.csv next to
## draws.rds); --add-footnotes adds explanatory text below the plot (RJ
## point-mass probabilities, divergence counts, ...).
library(ggplot2); theme_set(theme_bw(base_size = 15))
rp <- function(...) here::here("AG_statssem", "rtmb_paper", ...)
source(rp("empirical", "R", "geom_violin_hybrid.R"))
source(rp("empirical", "R", "methods.R"))

args <- commandArgs(trailingOnly = TRUE)
opt_arg <- function(key, default = NULL) {
  a <- grep(paste0("^--", key, "="), args, value = TRUE)
  if (length(a)) sub(paste0("^--", key, "="), "", a[1]) else default
}
pos_args <- grep("^--", args, value = TRUE, invert = TRUE)
draws_file <- if (length(pos_args) > 0) pos_args[1] else rp("results", "accessory_glands", "draws.rds")
out_dir <- dirname(draws_file)
out_name <- opt_arg("name", "contrast")
add_footnotes <- "--add-footnotes" %in% args
d <- readRDS(draws_file)

## Everything below is computed on the natural-log scale (as stored in
## draws.rds) and exponentiated just before plotting.
## The outermost axis ticks (ratios 0.001 and 1e5) are labelled "0 (<0.001)"
## and "Inf (>100K)": draws beyond them (including infinite ones, e.g. RJ
## draws with q13 = 0), interval ends and medians are clamped to them. In
## the violins, the draws at the two clamp limits and those at ratio exactly
## 1 (equal rates: RJ draws with both rates in one class, or both rates at
## BayesTraits' logging floor) are point masses, drawn as circles whose
## areas are commensurate with the violin areas. The plotted range extends
## one log unit past the limits so that the circles there show.
ratio_breaks <- 10^(-3:5)
edges <- log(range(ratio_breaks))
ylim <- edges + c(-1, 1)
point_masses <- c(min(ratio_breaks), 1, max(ratio_breaks))

methods <- names(d$posterior)
## methods with the same prior next to each other; colours by prior
## (empirical/R/methods.R)
methods <- methods[order(match(prior_of(methods), unique(prior_of(methods))))]
method_cols <- setNames(prior_colour(prior_of(methods)), methods)
if (!is.null(m_re <- opt_arg("methods"))) methods <- grep(m_re, methods, value = TRUE, perl = TRUE)
## --one-sampler: one method per prior (one_sampler() in empirical/R/methods.R)
if ("--one-sampler" %in% args) methods <- one_sampler(methods, d, read_diagnostics(out_dir))
contrasts <- d$summary_contrasts
if (!is.null(ct <- opt_arg("contrasts"))) {
  ct <- strsplit(ct, ",")[[1]]
  if (!all(ct %in% contrasts)) stop("unknown contrast(s): ", paste(setdiff(ct, contrasts), collapse = ", "))
  contrasts <- ct
}
contrast_labels <- d$contrast_labels[contrasts]
## ML rows (intervals only) above the Bayesian methods
## (talk only: the Wald intervals are left out)
ml_methods <- setdiff(unique(d$ml$method), "ML Wald")
method_levels <- rev(c(ml_methods, methods))
## methods whose chains failed the convergence criteria are flagged in their
## axis label and drawn with dashed outlines
converged <- (d$converged %||% setNames(rep(TRUE, length(methods)), methods))[methods]
## HMC fits with divergent transitions after warm-up are starred: * any,
## ** more than 3% of draws
div <- d$divergent
divergent <- if (is.null(div)) character(0) else
  intersect(rownames(div)[!is.na(div[, "n_divergent"]) & div[, "n_divergent"] > 0], methods)
div_stars <- setNames(rep("", length(method_levels)), method_levels)
div_stars[divergent] <- ifelse(div[divergent, "n_divergent"] > 0.03 * div[divergent, "n_draws"],
                               " **", " *")
## (the pruning back end, e.g. "-eigen", is dropped from the axis labels)
method_labels <- paste0(sub("-(eigen|expm|auto)", "", method_levels), div_stars[method_levels],
                        ifelse(method_levels %in% names(converged)[!converged],
                               "\n(not converged)", ""))
names(method_labels) <- method_levels
method_labels[names(method_labels) == "ML profile"] <- "maximum likelihood"
## talk only: label by prior, without the software/sampler
## ("RTMB-HMC (Eckert et al.) *" -> "Eckert et al. *")
method_labels <- sub("^(RTMB-HMC|BayesTraits) \\((.*)\\)( \\*+)?", "\\2\\3", method_labels,
                     perl = TRUE)
method_labels <- sub("^hyperprior", "Gamma + hyperprior", method_labels)
method_labels <- sub("^U\\(", "Uniform(", method_labels)
method_labels <- sub("^RJ hyperprior", "reversible jump +\nGamma hyperprior", method_labels)

long <- do.call(rbind, lapply(contrasts, function(cn) {
  do.call(rbind, lapply(c("prior", "posterior"), function(type) {
    do.call(rbind, lapply(methods, function(m) {
      data.frame(contrast = cn, method = m, type = type, x = d[[type]][[m]][, cn])
    }))
  }))
}))
long$contrast <- factor(long$contrast, levels = contrasts)
## (undefined contrasts, NaN, arise in RJ draws when zero rates appear on both
## sides of a contrast; they're counted in the caption)
long_all <- long
long <- long[!is.na(long$x), ]
## (posterior first, so that coord_flip() puts the prior above it)
long$type <- factor(long$type, levels = c("posterior", "prior"))
long$method <- factor(long$method, levels = method_levels)

viol <- long
viol$x <- pmin(pmax(viol$x, edges[1]), edges[2])
viol$converged <- converged[as.character(viol$method)]

## medians and 95% quantile intervals, from all draws
squish <- function(v) pmin(pmax(v, edges[1]), edges[2])
q <- aggregate(x ~ contrast + method + type, data = long, FUN = quantile,
               probs = c(0.025, 0.5, 0.975), names = FALSE)
q <- data.frame(q[c("contrast", "method", "type")],
                setNames(as.data.frame(q$x), c("lo", "mid", "hi")))
ml <- d$ml[d$ml$contrast %in% contrasts & d$ml$method %in% ml_methods, ]
ml_q <- data.frame(contrast = factor(ml$contrast, levels = contrasts),
                   method = factor(ml$method, levels = method_levels), type = "ML",
                   lo = ml$lower, mid = ml$estimate, hi = ml$upper)
## ML interval ends beyond the axis limits (while the estimate isn't) get
## arrows: the interval is unbounded, or at least runs off the plot
ml_seg <- with(ml_q, rbind(
  data.frame(contrast, method, mid, end = lo, arrow = lo < edges[1] & mid >= edges[1]),
  data.frame(contrast, method, mid, end = hi, arrow = hi > edges[2] & mid <= edges[2])))
ml_seg[c("mid", "end")] <- lapply(ml_seg[c("mid", "end")], \(v) exp(pmin(pmax(v, edges[1]), edges[2])))
q_all <- rbind(q, ml_q)
q_all[c("lo", "mid", "hi")] <- lapply(q_all[c("lo", "mid", "hi")], squish)
q_all$type <- factor(q_all$type, levels = c("posterior", "prior", "ML"))

## RJ point masses, for the caption
rj_long <- long_all[grepl("RJ", long_all$method), ]
masses <- unlist(lapply(contrasts, function(cn) {
  vapply(c("prior", "posterior"), function(type) {
    x <- rj_long$x[rj_long$type == type & rj_long$contrast == cn]
    undef <- mean(is.na(x))
    sprintf("%s%s P(1) = %.2f, P(Inf) = %.2f, P(0) = %.2f%s", if (length(contrasts) > 1)
      paste0(contrast_labels[[cn]], ", ") else "", type,
      mean(x %in% 0), mean(x %in% Inf), mean(x %in% -Inf),
      if (undef > 0) sprintf(", undefined %.2f", undef) else "")
  }, "")
}))
## footnotes (caption in the figure, off unless --add-footnotes): the
## circles, RJ point-mass probabilities, clamping, convergence and
## divergence counts. Paragraphs are wrapped to the figure width (8 in per
## column; ~14 characters per inch at the caption's 8 pt)
wrap <- function(s) paste(strwrap(s, width = 14 * 8 * (if (length(contrasts) > 1) 2 else 1)),
                          collapse = "\n")
caption <- if (add_footnotes) paste0(wrap(paste0("Circles: point masses at ratio 1 (equal rates) and at the axis limits ",
                              "(draws below 0.001 or above 100,000, including ratios of 0 or Inf), ",
                              "with areas commensurate with the violin areas. ",
                              "RJ hyperprior point masses (ratio 1: equal rates; Inf or 0: a rate is 0; ",
                              "undefined: zero rates on both sides of the contrast, not plotted):")), "\n  ",
                  paste(masses, collapse = "\n  "),
                  ".\n", wrap("Interval ends and medians below 0.001 or above 100,000 are drawn at 0 or Inf."),
                  if (!all(converged)) paste0("\n", wrap(paste0(
                    "Not converged (dashed outlines): tail ESS > 1000 and rank-normalized ",
                    "R-hat < 1.01 not reached at the longest run length (see diagnostics.csv)."))),
                  if (length(divergent)) paste0("\n", wrap(paste0(
                    "Divergent transitions after warm-up (* any, ** more than 3% of draws): ",
                    paste(sprintf("%s, %d of %d draws (%.1f%%)", divergent,
                                  div[divergent, "n_divergent"], div[divergent, "n_draws"],
                                  100 * div[divergent, "n_divergent"] / div[divergent, "n_draws"]),
                          collapse = "; "), "."))))

## posterior P(ratio > 1) for each method (RJ: including +Inf), placed
## at log ratio p_pos_at in the posterior's dodged slot (posterior is the first
## dodge group, so 0.2 below the method's position)
p_pos_at <- 10
p_pos <- aggregate(x ~ contrast + method, data = subset(long, type == "posterior"),
                   FUN = function(x) mean(x > 0))
p_pos$label <- sprintf("P(>1) = %.2f", p_pos$x)
p_pos$slot <- as.numeric(p_pos$method) - 0.2
## RJ: the posterior's +Inf blob sits at log ratio log(1e5) = 11.5 and is
## about +/-1 wide, so its label goes in the gap between the prior and
## posterior slots
p_pos$slot[grepl("RJ", p_pos$method)] <- p_pos$slot[grepl("RJ", p_pos$method)] + 0.2

## to the ratio scale
viol$x <- exp(viol$x)
q_all[c("lo", "mid", "hi")] <- lapply(q_all[c("lo", "mid", "hi")], exp)
ratio_labels <- vapply(ratio_breaks, format, "", big.mark = ",", scientific = FALSE, trim = TRUE)
## (two lines, so that they don't run into their neighbours in narrow panels)
ratio_labels[c(1, length(ratio_labels))] <- c("0\n(<0.001)", "Inf\n(>100K)")

dodge <- position_dodge(width = 0.8)
gg <- ggplot(viol, aes(method, x)) +
  geom_hline(yintercept = 1, linetype = "dotted") +
  ## (scale = "width": every violin at full width; each circle is
  ## commensurate with its own violin)
  geom_violin_hybrid(aes(fill = method, colour = method, alpha = type, linetype = converged,
                         group = interaction(method, type)),
                     discrete = point_masses, position = dodge, width = 0.8, scale = "width",
                     linewidth = 0.3) +
  geom_linerange(data = subset(q_all, type != "ML"),
                 aes(y = mid, ymin = lo, ymax = hi, group = type),
                 position = dodge, linewidth = 0.5) +
  ## ML intervals: each half drawn from the estimate outwards, so that
  ## either end can carry an arrow
  geom_segment(data = subset(ml_seg, !arrow),
               aes(x = method, xend = method, y = mid, yend = end), linewidth = 0.5) +
  geom_segment(data = subset(ml_seg, arrow),
               aes(x = method, xend = method, y = mid, yend = end), linewidth = 0.5,
               arrow = arrow(length = unit(0.12, "inches"), type = "closed")) +
  geom_point(data = q_all, aes(y = mid, group = type, shape = type), position = dodge,
             size = 1.6, fill = "white") +
  geom_label(data = p_pos, aes(x = slot, y = exp(p_pos_at), label = label, colour = method),
             inherit.aes = FALSE, size = 3.6, linewidth = 0, label.padding = unit(0.1, "lines"),
             fill = alpha("white", 0.8), show.legend = FALSE) +
  scale_x_discrete(limits = method_levels, labels = method_labels) +
  scale_linetype_manual(values = c(`TRUE` = "solid", `FALSE` = "22"), guide = "none") +
  scale_fill_manual(values = method_cols, guide = "none") +
  scale_colour_manual(values = method_cols, guide = "none") +
  scale_alpha_manual(values = c(prior = 0.25, posterior = 0.85), breaks = c("prior", "posterior"),
                     name = NULL) +
  scale_shape_manual(values = c(prior = 21, posterior = 16, ML = 15), guide = "none") +
  guides(alpha = guide_legend(override.aes = list(fill = "grey30", colour = NA))) +
  scale_y_log10(breaks = ratio_breaks, labels = ratio_labels) +
  coord_flip(ylim = exp(ylim)) +
  ## (talk only: the slide title names the contrast)
  labs(x = NULL, y = "transition rate ratio",
       caption = caption) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        legend.position = "top", plot.caption = element_text(hjust = 0, size = 8),
        plot.caption.position = "plot", panel.spacing = grid::unit(0, "pt"))

## one panel per contrast (two columns: gain, loss)
n_col <- if (length(contrasts) > 1) 2 else 1
n_row <- ceiling(length(contrasts) / n_col)
if (length(contrasts) > 1) {
  gg <- gg + facet_wrap(~ contrast, ncol = n_col, dir = "v",
                        labeller = as_labeller(contrast_labels))
}
width <- as.numeric(opt_arg("width", 8 * n_col))
## lines of footnote text (0 without them)
n_foot <- if (add_footnotes) length(masses) + 3 else 0
height <- if (length(contrasts) == 1) 6 else 1.5 + 4.5 * n_row + 0.15 * n_foot
if (!is.null(aspect <- opt_arg("aspect"))) {
  aspect <- as.numeric(aspect)
  gg <- gg + theme(aspect.ratio = aspect)
  ## panel width: the figure width less the method labels (~3 in); height:
  ## panels plus legend, axis title, strips and caption
  panel_w <- (width - 3) / n_col
  height <- panel_w * aspect * n_row + 1.2 + 0.3 * n_row + 0.15 * n_foot
}

out_file <- opt_arg("out", file.path(out_dir, paste0(out_name, ".png")))
ggsave(out_file, gg, width = width, height = height, dpi = 300)
