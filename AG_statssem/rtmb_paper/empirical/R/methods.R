## Bayesian methods of an empirical case (the names of draws.rds$posterior,
## e.g. "RTMB-HMC-eigen (U(0, 100))", "BayesTraits (RJ hyperprior)"): their
## priors and colours, the one-sampler-per-prior choice and the cached fit
## that each method comes from. Used by plot_case.R and plot_counts.R.

## the prior: the text in parentheses
prior_of <- function(m) sub("^[^(]*\\((.*)\\)$", "\\1", m)

## Okabe-Ito hues, one per prior, so that a prior has the same colour in
## every case and RTMB-HMC with a BayesTraits prior shares its colour with
## BayesTraits; other priors (e.g. Eckert et al., wide) are grey
## (the Okabe-Ito hues run out at six: the horseshoe, which mimics RJ, is
## a dark wine red)
std_priors <- c("Eckert et al.", "May & Moore", "U(0, 100)", "Exp(mean 10)", "hyperprior",
                "RJ hyperprior", "horseshoe")
prior_cols <- setNames(c("#D55E00", "#CC79A7", "#0072B2", "#009E73", "#E69F00", "#56B4E9",
                         "#882255"),
                       std_priors)
prior_colour <- function(p) ifelse(is.na(prior_cols[p]), "#999999", prior_cols[p])

## final-run diagnostics of the non-constant parameters (diagnostics.csv)
read_diagnostics <- function(dir) {
  dg <- read.csv(file.path(dir, "diagnostics.csv"), check.names = FALSE)
  dg <- dg[!as.logical(dg$constant), ]
  dg[dg$run_length_mult == ave(dg$run_length_mult, dg$method, FUN = max), ]
}

## One method per prior: RTMB-HMC if it passed the convergence criteria with
## no divergent transitions; otherwise whichever sampler did better, ranked
## by (passed with no divergences, passed, minimum tail ESS over the
## non-constant parameters at the final run length). d: draws.rds contents;
## dg: read_diagnostics(). Returns the chosen methods, in the order given
one_sampler <- function(methods, d, dg) {
  min_ess <- tapply(dg$ess_tail, dg$method, min)
  conv <- (d$converged %||% setNames(rep(TRUE, length(methods)), methods))[methods]
  n_div <- setNames(rep(0, length(methods)), methods)
  if (!is.null(d$divergent)) {
    nd <- d$divergent[intersect(methods, rownames(d$divergent)), "n_divergent"]
    n_div[names(nd)] <- ifelse(is.na(nd), 0, nd)
  }
  score <- data.frame(method = methods, prior = prior_of(methods), clean = conv & n_div == 0,
                      conv = conv, ess = min_ess[methods], rtmb = grepl("^RTMB", methods))
  score <- score[order(score$prior, -score$clean, -(score$clean & score$rtmb), -score$conv,
                       -score$ess, -score$rtmb), ]
  methods[methods %in% score$method[!duplicated(score$prior)]]
}

## name of the cached fit (results/<case>/fits/<name>.rds, as written by
## run_case()) behind a method: RTMB-HMC with a BayesTraits prior or the
## horseshoe is the native-model fit, with an "_ad<adapt_delta>" suffix unless adapt_delta is
## Stan's 0.95 (adapt_delta from dg)
bt_prior_names <- c("U(0, 100)", "Exp(mean 10)", "hyperprior", "horseshoe")
fit_name <- function(m, dg) {
  p <- prior_of(m)
  if (grepl("^BayesTraits", m)) return(paste0("bt_", make.names(p)))
  if (!p %in% bt_prior_names) return(paste0("hmc_", make.names(p)))
  ad <- unique(dg$adapt_delta[dg$method == m])
  paste0("hmc_native_", make.names(p), if (length(ad) == 1 && ad != 0.95) sprintf("_ad%g", ad))
}
