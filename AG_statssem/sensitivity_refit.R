## Contrasts for the sensitivity-analysis figure (supplement, "Sensitivity
## analyses"), with the MLE-based rows recomputed from correctly constrained fits.
## usage: Rscript sensitivity_refit.R  (writes AG_statssem/sensitivity_refit.rda)
##
## - MCMC rows (mcmc_tb, mcmc_0, mcmc_tb_nogainloss, full): the 2022 chains,
##   summarized by the targets pipeline (all_contr_ci)
## - model_pcsc: 12-parameter MLE, pipeline bounds (fits_native$pcsc from
##   lrt_refit.R), Wald intervals
## - model_pcsc_add: additive model (interaction contrasts fixed at 0), fitted in
##   contrast space on the same likelihood, starting from the formula-interface
##   fit in lrt_refit.R
## - model_pcsc_prior: MAP fit with the priors of the Bayesian analysis
##   (corhmm_logpostfun() in R/utils.R)
## - model_pcsc_prior_nomiss: as model_pcsc_prior, species with complete trait
##   data only (as rescue/fit_subsamples.R)
##
## Parameters are matched to the contrast matrix (contr_invertible.csv) by
## label, built from each fit's state labels and index matrix: the order of
## corHMM's parameter vector depends on its state order, which has changed
## between corHMM versions.

library(corHMM)
library(bbmle)
library(dplyr)
set.seed(20261213)
source(here::here("R", "utils.R"))  ## make_nllfun(), corhmm_logpostfun()

load(here::here("AG_statssem", "lrt_refit.rda"))
trait_names <- c("ag", "pc", "sc")

## label of each parameter of a native fit, in the notation of the contrast
## matrix (gain.sc, loss.ag_pc0_sc1, ...); index.mat[i, j] is the rate from
## state i to state j, states labelled "ag|pc|sc"
par_labels <- function(fit) {
    im <- fit$index.mat
    st <- do.call(rbind, strsplit(rownames(fit$solution), "|", fixed = TRUE))
    colnames(st) <- trait_names
    lab1 <- function(i, j) {
        k <- which(st[i, ] != st[j, ])
        dir <- if (st[j, k] == "1") "gain" else "loss"
        if (trait_names[k] == "ag") {
            sprintf("%s.ag_pc%s_sc%s", dir, st[i, "pc"], st[i, "sc"])
        } else paste(dir, trait_names[k], sep = ".")
    }
    vapply(seq_len(max(im, na.rm = TRUE)), function(k) {
        w <- which(im == k, arr.ind = TRUE)
        labs <- unique(mapply(lab1, w[, 1], w[, 2]))
        stopifnot(length(labs) == 1)
        labs
    }, "")
}

## contrast matrix: rows = labelled log-rates, columns = contrasts
cmat0 <- read.csv(here::here("contr_invertible.csv"), row.names = 1, check.names = FALSE)
contr_mat <- function(labels) as.matrix(cmat0[labels, ])

## estimates and Wald intervals of the contrasts, given log-rates p (labelled)
## and their covariance matrix V (NA intervals where V is unusable)
wald_contr <- function(p, V, method, conf.level = 0.95) {
    C <- contr_mat(names(p))
    est <- drop(p %*% C)
    sds <- suppressWarnings(sqrt(diag(t(C) %*% V %*% C)))
    qq <- qnorm((1 + conf.level) / 2)
    tibble(method = method, term = names(est), estimate = est,
           std.error = sds, lwr = est - qq * sds, upr = est + qq * sds)
}
safe_vcov <- function(H) {
    V <- try(solve(H), silent = TRUE)
    if (inherits(V, "try-error")) matrix(NA, nrow(H), ncol(H)) else V
}

## (1) 12-parameter MLE (pipeline bounds)
fit_mle <- fits_native$pcsc
labs <- par_labels(fit_mle)
nll <- make_nllfun(fit_mle)
p_mle <- setNames(fit_mle$args.list$p, labs)
stopifnot(all.equal(nll(p_mle), -fit_mle$loglik))
H_mle <- numDeriv::hessian(nll, p_mle)
res_mle <- wald_contr(p_mle, safe_vcov(H_mle), "model_pcsc")

## (2) additive model: optimize over the contrasts, interactions fixed at 0.
## Start from the formula-interface fit (ag ~ pc + sc, treatment coding):
## its log-rates for each labelled parameter, computed from the coefficients
C <- contr_mat(labs)
Cinv <- solve(C)  ## log-rates = contrasts %*% Cinv
fit_frm <- fits_best$pcsc_add
b <- coef(fit_frm)
p_frm <- vapply(labs, function(l) {
    if (!grepl("\\.ag_", l)) {  ## gain.sc -> sc_gain:(Intercept)
        tr <- strsplit(l, ".", fixed = TRUE)[[1]]
        return(b[[sprintf("%s_%s:(Intercept)", tr[2], tr[1])]])
    }
    dir <- sub("\\..*", "", l)
    pc <- as.numeric(sub(".*_pc([01]).*", "\\1", l))
    sc <- as.numeric(sub(".*_sc([01])$", "\\1", l))
    pre <- paste0("ag_", dir, ":")
    b[[paste0(pre, "(Intercept)")]] + pc * b[[paste0(pre, "pc")]] + sc * b[[paste0(pre, "sc")]]
}, 0)
stopifnot(all.equal(nll(p_frm), -fit_frm$loglik, tolerance = 1e-6))
free <- setdiff(colnames(C), c("pcxsc_gain", "pcxsc_loss"))
c_start <- drop(p_frm %*% C)
stopifnot(all(abs(c_start[c("pcxsc_gain", "pcxsc_loss")]) < 1e-6))
nll_add <- function(cf) {
    cc <- setNames(numeric(ncol(C)), colnames(C))
    cc[free] <- cf
    nll(drop(cc %*% Cinv))
}
opt_add <- nlminb(c_start[free], nll_add, lower = -25, upper = 25)
H_add <- numDeriv::hessian(nll_add, opt_add$par)
V_add <- safe_vcov(H_add)
qq <- qnorm(0.975)
res_add <- tibble(method = "model_pcsc_add", term = free, estimate = opt_add$par,
                  std.error = suppressWarnings(sqrt(diag(V_add))),
                  lwr = estimate - qq * std.error, upr = estimate + qq * std.error)

## (3) MAP fits, priors as in _targets.R (ag_model_pcsc_prior): log-Normal on
## each rate (1 to 10 N changes on the tree, +/- 3 SD) and on each gain/loss
## ratio (sc 1/5 to 10, pc 1/10 to 5, ag 1/1000 to 10); N = number of tips of
## the full data set (as in fit_subsamples.R, also for the subset)
n_full <- ape::Ntip(fit_mle$phy)
gl_bounds <- list(sc = log(c(1/5, 10)), pc = log(c(1/10, 5)), ag = log(c(1/1000, 10)))
fit_map <- function(fit, method) {
    labs <- par_labels(fit)
    gains <- grep("^gain", labs)
    pairs <- lapply(gains, function(g) c(g, match(sub("^gain", "loss", labs[g]), labs)))
    trait <- sub("^gain\\.([a-z]+).*", "\\1", labs[gains])
    nllf <- make_nllfun(fit)
    negpost <- function(p) corhmm_logpostfun(p, nllfun = nllf, negative = TRUE,
                                             lb = log(1), ub = log(10 * n_full),
                                             gainloss_pairs = pairs,
                                             lb_gainloss = sapply(gl_bounds[trait], `[`, 1),
                                             ub_gainloss = sapply(gl_bounds[trait], `[`, 2))
    ## start at 0 (as the pipeline) and at the MLE; keep the better optimum
    opts <- lapply(list(rep(0, length(labs)), fit$args.list$p), function(s)
        optim(s, negpost, method = "BFGS", control = list(maxit = 1e4)))
    opt <- opts[[which.min(sapply(opts, `[[`, "value"))]]
    p <- setNames(opt$par, labs)
    res <- wald_contr(p, safe_vcov(numDeriv::hessian(negpost, opt$par)), method)
    attr(res, "opt") <- sapply(opts, `[[`, "value")
    res
}
res_map <- fit_map(fit_mle, "model_pcsc_prior")

## (4) complete-data subset: drop species with any missing trait; the tree is
## pruned but not rescaled (as get_ag_data(include_missing = FALSE))
dd_all <- fit_mle$data
dd_nomiss <- dd_all[rowSums(dd_all[-1] == "?") == 0, ]
phy_nomiss <- ape::keep.tip(fit_mle$phy, dd_nomiss[[1]])
## (no species has state ag 1, pc 0, sc 1; collapse = FALSE keeps all 8 states)
fit_nomiss <- corHMM(phy_nomiss, dd_nomiss, rate.cat = 1,
                     rate.mat = fit_mle$index.mat,
                     node.states = "none", root.p = fit_mle$root.p,
                     lower.bound = 0.1, upper.bound = 100 * n_full,
                     collapse = FALSE, use_RTMB = TRUE)
stopifnot(identical(rownames(fit_nomiss$solution), rownames(fit_mle$solution)),
          identical(par_labels(fit_nomiss), labs))
res_nomiss <- fit_map(fit_nomiss, "model_pcsc_prior_nomiss")

## MCMC summaries (2022 chains) from the targets store
mcmc_ci <- targets::tar_read(all_contr_ci, store = here::here("_targets")) |>
    filter(method %in% c("mcmc_tb", "mcmc_0", "mcmc_tb_nogainloss", "full")) |>
    dplyr::select(method, term, estimate, std.error, lwr, upr)

sens_contr <- bind_rows(mcmc_ci, res_mle, res_add, res_map, res_nomiss)

## checks
cat(sprintf("logLik: MLE %.4f; additive %.4f (formula fit %.4f); complete-data MLE %.4f (%d species)\n",
            -nll(p_mle), -opt_add$objective, fit_frm$loglik, fit_nomiss$loglik, nrow(dd_nomiss)))
cat("MAP optima (start 0, start MLE):", attr(res_map, "opt"), "/", attr(res_nomiss, "opt"), "\n")
print(sens_contr |>
      filter(!grepl("intercept|\\.", term)) |>
      mutate(across(c(estimate, lwr, upr), exp)) |>
      dplyr::select(method, term, estimate, lwr, upr) |>
      as.data.frame(), digits = 3)

save(sens_contr, file = here::here("AG_statssem", "sensitivity_refit.rda"))
