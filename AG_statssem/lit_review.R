## Summary counts from the corHMM_RTMB_paper literature survey, for the
## "digression: BayesTraits" slide of AG_Jyväskylä.qmd
## usage: Rscript lit_review.R [output.rds] [lit_review_dir]

suppressPackageStartupMessages(library(tidyverse))

args <- commandArgs(trailingOnly = TRUE)
out_file <- if (length(args) >= 1) args[1] else "lit_review.rds"
lr_dir <- if (length(args) >= 2) args[2] else
              file.path(Sys.getenv("HOME"), "projects", "corHMM_RTMB_paper", "lit_review")

## Run the setup chunk of lit_review.qmd, so that papers are classified exactly
## as in the survey document. Its `lr()` helper uses here::here(), which would
## resolve to this repository, so it's replaced by one pointing at lr_dir.
src <- readLines(file.path(lr_dir, "lit_review.qmd"))
chunk_start <- grep("^```\\{r setup\\}", src)
chunk_end <- which(src == "```" & seq_along(src) > chunk_start)[1]
setup <- src[(chunk_start + 1):(chunk_end - 1)]
stopifnot(sum(grepl("^lr <-", setup)) == 1)
setup <- setup[!grepl("^lr <-", setup)]
lr <- \(f) file.path(lr_dir, f)
eval(parse(text = setup))

## papers with full text: Bayesian vs ML-only correlated analyses
## (same definitions as the "ML vs Bayesian" summary point of lit_review.qmd)
n_bayes <- sum(ft$final == "bayes_corr")
n_ml <- sum(ft$final %in% c("ml_corr", "ml_corr (keyword, confirmed)"))
n_total <- n_bayes + n_ml
years <- range(ft$year[ft$final %in% c("bayes_corr", "ml_corr",
                                       "ml_corr (keyword, confirmed)")],
               na.rm = TRUE)

## MCMC algorithm among the coded Bayesian papers
mcmc_counts <- count(tab, mcmc_class, name = "papers")
n_rj <- sum(tab$mcmc_class == "RJ")
n_rj_any <- sum(tab$mcmc_class %in% c("RJ", "MH + RJ sensitivity/secondary"))
n_mcmc_stated <- sum(tab$mcmc_class != "not stated")

res <- list(
    n_bayes = n_bayes,
    n_ml = n_ml,
    n_total = n_total,
    years = years,
    frac_bayes = n_bayes / n_total,
    frac_ml = n_ml / n_total,
    n_coded = n_inc,
    mcmc_counts = mcmc_counts,
    n_rj = n_rj,
    n_rj_any = n_rj_any,
    n_mcmc_stated = n_mcmc_stated,
    ## RJ (primary analysis only), out of all coded Bayesian papers
    frac_rj = n_rj / n_inc,
    ## RJ in primary or secondary analysis, out of papers stating the algorithm
    frac_rj_any_stated = n_rj_any / n_mcmc_stated,
    source = sub(Sys.getenv("HOME"), "~", lr_dir, fixed = TRUE),
    date = Sys.Date()
)

saveRDS(res, out_file)
with(res, cat(sprintf(
    "%d papers (%d-%d): %.0f%% Bayesian (%d), %.0f%% ML (%d)\nRJ: %d/%d coded (%.0f%%); RJ incl. secondary, of those stating the algorithm: %d/%d (%.0f%%)\n",
    n_total, years[1], years[2], 100 * frac_bayes, n_bayes, 100 * frac_ml, n_ml,
    n_rj, n_coded, 100 * frac_rj, n_rj_any, n_mcmc_stated, 100 * frac_rj_any_stated)))
