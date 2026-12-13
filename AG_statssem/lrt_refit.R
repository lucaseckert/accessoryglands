## Refit the nested accessory-gland models from scratch with the current corHMM
## (RTMB back end) and compare them by likelihood ratio tests.
## usage: Rscript lrt_refit.R  (writes AG_statssem/lrt_refit.rda)
##
## Three sets of fits:
##  (a) native: rate.mat constraints, bounds, root state and tree exactly as in
##      the targets pipeline (_targets.R); only the back end differs (RTMB).
##      No additive model: it is not expressible as equality constraints.
##  (b) native_wide: as (a), with wide bounds on the rates
##  (c) formula: formula interface, all five models, wide bounds on the
##      (log-scale) coefficients. pcsc/pc/sc/indep are the same models as in
##      (a)/(b), so they should match (b).
##  (d) best: for each model, the better of (b) and (c); used for the figure.
## Differences from the pipeline's additive model ('ag_model_pcsc_add', fitted
## by fit_contrast.corhmm() in R/utils.R): that fit used bounds of
## [log(0.001), log(10000)] on the contrasts, a different contrast
## parameterization and a different optimizer (nloptwrap).

library(corHMM)
library(ape)
set.seed(20261213)

## (1) phylogeny: Fish Tree of Life tree for our species (data/accessTree.R;
## the same tree as the pipeline's 'fishtree_phylo'), rescaled to total
## branch length 1 as by scale_phylo()
phy <- readRDS(here::here("data", "treeSingle.rds"))
phy$edge.length <- phy$edge.length / sum(phy$edge.length)

## (2) trait data: ag = accessory glands, pc = male care, sc = group spawning;
## missing values coded "?" (unknown), as by get_ag_data()
dd <- read.csv(here::here("data", "binaryTraitData.csv"))
dd <- data.frame(species = dd$species, ag = dd$ag, pc = dd$care, sc = dd$spawning)
dd[-1] <- lapply(dd[-1], function(x) ifelse(is.na(x), "?", as.character(x)))
dd <- dd[dd$species %in% phy$tip.label, ]
phy <- keep.tip(phy, dd$species)

## pipeline bounds on the rates: 0.1 transitions per tree, 100 per species
bounds <- c(lower = 0.1, upper = 100 * Ntip(phy))
wide <- c(lower = exp(-25), upper = exp(25))

## (3a, b) native models: the same constraints as in _targets.R (pc and sc
## gain/loss rates independent of the other traits; ag gain/loss rates
## depending on pc*sc, pc, sc or neither). The rate matrix is built from the
## state labels, because _targets.R's hard-coded parameter indices assume the
## state order of the corHMM version used then (sc varying fastest); the
## current getStateMat4Dat() orders states with ag varying fastest.
sm <- getStateMat4Dat(dd)
trait_names <- strsplit(sm$legend, "|", fixed = TRUE)[[1]]  ## ag, pc, sc
st <- do.call(rbind, strsplit(rownames(sm$rate.mat), "|", fixed = TRUE))
colnames(st) <- trait_names
make_ratemat <- function(ag_by) {
    R <- sm$rate.mat
    key <- matrix(NA_character_, nrow(R), ncol(R))
    for (i in seq_len(nrow(R))) for (j in seq_len(ncol(R))) {
        if (R[i, j] == 0) next
        k <- which(st[i, ] != st[j, ])  ## trait that changes
        dir <- if (st[j, k] == "1") "gain" else "loss"
        key[i, j] <- if (trait_names[k] != "ag") {
            paste(trait_names[k], dir)
        } else {
            paste("ag", dir, paste(st[i, ag_by], collapse = ""))
        }
    }
    R[] <- ifelse(is.na(key), 0L, as.integer(factor(key)))
    R
}
native_ag_by <- list(pcsc = c("pc", "sc"), pc = "pc", sc = "sc", indep = character(0))
## root: ag 0, pc 0, sc 1 (as in _targets.R)
root_native <- as.numeric(rownames(sm$rate.mat) == "0|0|1")

fit_native <- function(ag_by, b) {
    corHMM(phy, dd, rate.cat = 1,
           rate.mat = make_ratemat(ag_by),
           node.states = "none", root.p = root_native,
           lower.bound = b[["lower"]], upper.bound = b[["upper"]],
           use_RTMB = TRUE)
}
fits_native <- lapply(native_ag_by, fit_native, b = bounds)
fits_native_wide <- lapply(native_ag_by, fit_native, b = wide)

## (3c) formula models: ag gain and loss rates depend on pc and sc as given;
## pc and sc each have one gain and one loss rate. Joint states are ordered
## as expand.grid(ag, pc, sc) and labelled "ag|pc|sc".
ag_forms <- list(pcsc = ag ~ pc * sc,
                 pcsc_add = ag ~ pc + sc,
                 pc = ag ~ pc,
                 sc = ag ~ sc,
                 indep = ag ~ 1)
states <- do.call(paste, c(expand.grid(ag = 0:1, pc = 0:1, sc = 0:1), sep = "|"))
root_formula <- as.numeric(states == "0|0|1")

fit_formula <- function(f) {
    corHMM(phy, dd, rate.cat = 1,
           model = list(f, pc ~ 1, sc ~ 1),
           node.states = "none", root.p = root_formula,
           lower.bound = wide[["lower"]], upper.bound = wide[["upper"]],
           nstarts = 10)
}
fits_formula <- lapply(ag_forms, fit_formula)

## (3d) best fit for each model: the higher log-likelihood of the unbounded
## native and the formula fit. The likelihood surface is nearly flat in some
## directions (e.g. ag loss rate when pc = 0, sc = 1), and the two
## parameterizations can stop at different optima.
fits_best <- lapply(setNames(names(ag_forms), names(ag_forms)), function(n) {
    nat <- fits_native_wide[[n]]
    frm <- fits_formula[[n]]
    if (!is.null(nat) && nat$loglik > frm$loglik) nat else frm
})
best_source <- sapply(fits_best, function(m) if (isTRUE(m$formula_model)) "formula" else "native_wide")

## log-likelihoods: pipeline (stored targets) vs refits
stored <- sapply(names(ag_forms), function(n) {
    m <- targets::tar_read_raw(paste0("ag_model_", n), store = here::here("_targets"))
    if (inherits(m, "corhmm_contrast")) -m$fval else m$loglik
})
ll <- function(fits) sapply(names(ag_forms),
                            function(n) if (is.null(fits[[n]])) NA else fits[[n]]$loglik)
ll_tab <- data.frame(npar = sapply(fits_formula, function(m) length(coef(m))),
                     pipeline = stored,
                     native = ll(fits_native),
                     native_wide = ll(fits_native_wide),
                     formula = ll(fits_formula),
                     best = ll(fits_best),
                     best_source = best_source)
print(ll_tab, digits = 6)

## estimates at a bound (rates for native fits, log-scale coefficients for formula fits)
at_bound <- function(p, b) names(p)[p <= b[1] * 1.01 | p >= b[2] * 0.99]
cat("\nnative fits, rates at pipeline bounds:\n")
str(lapply(fits_native, function(m) {
    s <- na.omit(c(m$solution)); s[s <= bounds[1] * 1.01 | s >= bounds[2] * 0.99]
}))
cat("formula fits, coefficients at wide bounds:\n")
str(lapply(fits_formula, function(m) at_bound(coef(m), log(wide))))

## nested comparisons (pcsc vs indep omitted, as in the figure);
## anova.corhmm() gives the sequential LRT for a pair of models
pairs <- list(c("pcsc", "pcsc_add"), c("pcsc", "pc"), c("pcsc", "sc"),
              c("pcsc_add", "pc"), c("pcsc_add", "sc"), c("pcsc_add", "indep"),
              c("pc", "indep"), c("sc", "indep"))
lrt <- function(fits) {
    do.call(rbind, lapply(pairs, function(p) {
        if (any(!p %in% names(fits))) return(NULL)
        a <- anova(fits[[p[1]]], fits[[p[2]]])
        data.frame(from = p[1], to = p[2], ddf = a$delta_df[2],
                   ddev = a$delta_dev[2], pval = a$pval[2])
    }))
}
lrt_tabs <- list(native = lrt(fits_native), formula = lrt(fits_formula),
                 best = lrt(fits_best))
print(lrt_tabs, digits = 3)

save(fits_native, fits_native_wide, fits_formula, fits_best, ll_tab, lrt_tabs,
     file = here::here("AG_statssem", "lrt_refit.rda"))
