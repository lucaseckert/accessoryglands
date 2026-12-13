# Plan: rerun the pipeline with the RTMB back end and HMC (deferred)

Status: **planning only**. Start once the prerequisites below are implemented and shown to work.

## Why, and what is already known (Dec 2026)

- Goal: replace the custom adaptive Metropolis sampler (`R/mcmc.R`: `corhmm_mcmc()`, `metropolis()`) with corHMM's RTMB back end and HMC (`corHMM(..., prior = , mcmc = )` → `tmbstan`). Rerun the whole pipeline and compare with earlier runs and with Eckert et al. (2025).
- The corHMM state-order bug (see `TODO.md`) contaminated only the **MLE fits and their summaries**:

  | targets | built | status |
  |---|---|---|
  | `ag_mcmc_0`, `ag_mcmc_tb`, `ag_mcmc_tb_nogainloss`, `ag_mcmc_full` | May–Jul 2022 (`cue = never`) | correct (old corHMM); presumably the published chains |
  | `ag_model_*`, `ag_statemat_*`, `ag_model_pcsc_prior`, `ag_model_pcsc_add`, `states_df` | Jan 20–28, 2026 | **wrong** (constraints and root on the wrong transitions) |
  | `all_ci`, `all_contr_ci`, `comp_ci`, `full_contr_ci` | Jan 28, 2026 | mixed: correct chains combined with wrong MLE fits |
  | `ag_priorsamp`, `contr_long_*`, traceplots | Jan 28, 2026 | check: gain/loss pairs come from `gainloss_ind_prs(ag_model_pcsc)`, which uses the wrong fit's labels |

- Correct earlier results that are available without reruns:
  - `good_pcsc.rda` (2025-03-03): correct `ag_model_pcsc` (logLik −356.325) and `all_contr_ci` from that time
  - `rescue/subsamp_fits.rds`: subsample fits
  - `AG_statssem/lrt_refit.R` / `lrt_refit.rda`: corrected nested-model MLE fits and LRTs (current corHMM)

## Prerequisites (implement and prove first)

1. **Gain/loss-ratio priors in corHMM** (`~/R/pkgs/corHMM`, `more_priors` branch)
   - Add an optional normal prior on linear combinations of the log-rates, e.g. `prior$linear = list(L = <matrix>, mean = , sd = )`.
   - Add it to `prior_nll` in `mkdev.corhmm_rtmb()` (`R/RTMB_devcorhmm.R`, the `prior_nll` block); validate the input in `check_prior()` (`R/priors.R`).
   - Gain/loss pairs give rows of `L`: +1 for the gain log-rate, −1 for the loss log-rate.
   - Hyperparameters as in `corhmm_logpostfun()` (`R/utils.R`): mean (lb+ub)/2, SD (ub−lb)/(2·range), range = 3. Ratio bounds from `maxgainloss`/`mingainloss` in `_targets.R`: sc 1/5–10, pc 1/10–5, ag 1/1000–10. Rate bounds: lb = log(1), ub = log(10 · Ntip) (tree rescaled to total length 1).
   - Proof:
     - On a small tree, corHMM's log-posterior equals `corhmm_logpostfun()` to numerical precision.
     - HMC draws from the prior alone match a direct multivariate-normal draw (the prior is Gaussian on the log scale).
2. **Phylogenetic uncertainty (tree block) under HMC.** The published runs draw a random tree at each posterior evaluation, which HMC can't do. Options:
   1. **Per-tree HMC, pooled**: built-in corHMM HMC on a random subset of the 100 trees (e.g. 20 trees × 2 chains), with draws pooled as a mixture over trees. About 6 min per tree at 607 tips (from the corHMM RTMB paper's accessory-gland run); run in parallel.
   2. **Ensemble HMC**: the tree-swapping prototype in `~/projects/corHMM_RTMB_paper/treeblock/R/ensemble_hmc.R` (`build_adfun_ensemble()`, `run_ensemble_hmc()`), which alternates NUTS segments with tree draws. Closer to the published scheme, but exploratory code outside corHMM.

   Proof: on the tree block, the chosen option agrees with the 2022 `ag_mcmc_tb` chains on the contrast posteriors (or the two options agree with each other).
3. **Pin corHMM**: `more_priors` (including prerequisite 1) via `renv`, plus a `stopifnot()` on the corHMM version/commit in `_targets.R`, so that a corHMM change can't silently alter results again.

## Pipeline changes (branch `RTMB_backend`)

- Build constraints and the root from state labels (`make_ratemat()` in `AG_statssem/lrt_refit.R`), or use the formula interface. This replaces the hard-coded `*_pars` indices and `r[2] <- 1` in `_targets.R`.
- MLE fits with `use_RTMB = TRUE`. Fit the additive model as `ag ~ pc + sc` (formula interface), replacing `fit_contrast.corhmm()`. Use the better of the native and formula fits, as `lrt_refit.R` does; the likelihood surface is nearly flat in some directions.
- Replace the `corhmm_mcmc()` targets (`ag_mcmc_0`, `_tb`, `_tb_nogainloss`, `_full`) with `corHMM(..., prior = , mcmc = mcmc.control(...))`. Replace `ag_priorsamp` with a direct multivariate-normal draw from the prior.
- Keep the downstream summaries (`contrast_mat_*`, `contr_long_*`, `my_tidy()`, traceplots, pairs plots, `states_df`). Check that the column order of the HMC draws matches `col_order_*`.
- Remove `R/mcmc.R` once nothing uses it.

## Comparisons to report

- **New HMC vs the 2022 chains** (correct): the six contrasts (median, 95% CI, pMCMC), R-hat, ESS and run times; for `0`, `tb`, `tb_nogainloss` and `full`.
- **New MLE vs** the stored Jan 2026 (wrong) fits, `good_pcsc.rda` (correct, 2025), and the `lrt_refit.R` LRTs.
- **Eckert et al. (2025), *Evolution*, doi:10.1093/evolut/qpaf062** (PDF in Zotero, item `2NX6RCUT`); ratios of rates, tree block, 12-parameter model:

  | contrast | median | 95% CI | pMCMC |
  |---|---|---|---|
  | ag gain: male care | 5.8 | 1.4–23.5 | 0.019 |
  | ag gain: group spawning | 0.254 | 0.06–1.06 | 0.061 |
  | ag loss: male care | 0.966 | 0.133–5.667 | 0.97 |
  | ag loss: group spawning | 0.687 | 0.117–4.698 | 0.68 |
  | ag gain: care × spawning | 0.511 | 0.119–2.118 | 0.36 |
  | ag loss: care × spawning | 0.496 | 0.074–2.832 | 0.44 |

  - Sensitivity analyses: in the full 24-parameter model no contrast is clear (all pMCMC > 0.05); the 12-parameter MLE has very wide CIs. Also compare the 478-tip (genetic-data-only) tree and the complete-data subset (234 species).

## Resources

- MLE fits: minutes with RTMB. HMC: about 6 min per fit per tree at 607 tips.
- Run the tree-block HMC on pop-os (32 cores). Use one BLAS/OpenMP thread per worker (`OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`), parallel-safe seeds, and cap workers at `detectCores() - 1`.
