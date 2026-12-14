## AG_statssem.html: AG_statssem.rmd corHMM.bib
##	Rscript -e 'rmarkdown::render("AG_statssem.rmd")'

## needs: diversitree, corHMM latest version 
ALL: AG_Jyväskylä.html

AG_%.html: AG_%.qmd corHMM.bib reflist2.csl
	quarto render $<

AG_Jyväskylä.html: talk.css section_bg.html

## corHMM.bib is a committed copy of the master in corHMM_RTMB_paper;
## refresh it when the master is available (otherwise use the copy as is)
MASTER_BIB = $(wildcard $(HOME)/projects/corHMM_RTMB_paper/corHMM.bib)
ifneq ($(MASTER_BIB),)
corHMM.bib: $(MASTER_BIB)
	cp $< $@
endif

## likelihood-ratio-test diagram (TikZ); standalone's border option crops it
## lrt_refit.R refits the models from the data (it also reads the stored
## targets fits, for comparison only)
lrt_refit.rda: lrt_refit.R ../data/treeSingle.rds ../data/binaryTraitData.csv
	Rscript $<
../pix/lrt_comp_tikz.tex: lrt_comp_tikz.R lrt_refit.rda
	Rscript $< $@
../pix/lrt_comp_tikz.pdf: ../pix/lrt_comp_tikz.tex
	cd ../pix && pdflatex -interaction=nonstopmode lrt_comp_tikz.tex && rm -f lrt_comp_tikz.aux lrt_comp_tikz.log
../pix/lrt_comp_tikz.png: ../pix/lrt_comp_tikz.pdf
	pdftocairo -png -r 300 -singlefile $< $(basename $@)

AG_Jyväskylä.html: ../pix/lrt_comp_tikz.png

## sensitivity analyses: MCMC rows from the 2022 chains (targets store),
## MLE/MAP rows refitted with label-based constraints (sensitivity_refit.R)
sensitivity_refit.rda: sensitivity_refit.R lrt_refit.rda ../contr_invertible.csv ../R/utils.R
	Rscript $<
pix/sensitivity_refit.png: sensitivity_refit_plot.R sensitivity_refit.rda
	Rscript $< $@
pix/sensitivity_refit_zoom.png: sensitivity_refit_plot.R sensitivity_refit.rda
	Rscript $< $@ --terms=pc_gain

AG_Jyväskylä.html AG_statssem.html: pix/sensitivity_refit.png pix/sensitivity_refit_zoom.png

## figures from the corHMM_RTMB_paper manuscript (Fig. 3, Fig. 5 and the
## accessory-gland half of Fig. 6). The inputs in rtmb_paper/ are committed
## copies, refreshed from the paper repo when it is available; the plotting
## scripts in rtmb_paper/ are local adaptations of the paper's scripts
RTMB_PAPER = $(HOME)/projects/corHMM_RTMB_paper
RP = rtmb_paper
RP_AG = $(RP)/results/accessory_glands
RP_INPUTS = $(RP)/results/hyperprior.rda \
	$(addprefix $(RP_AG)/, draws.rds diagnostics.csv transition_counts/maps.rds \
	  fits/rj_prior_draws.rds) \
	$(RP)/empirical/R/methods.R $(RP)/empirical/R/geom_violin_hybrid.R
ifneq ($(wildcard $(RTMB_PAPER)/manuscript.qmd),)
$(RP_INPUTS): $(RP)/%: $(RTMB_PAPER)/%
	mkdir -p $(dir $@) && cp $< $@
endif

pix/rtmb_prior_rates.png: $(RP)/hyperprior_plot.R $(RP)/results/hyperprior.rda \
		$(RP_AG)/fits/rj_prior_draws.rds ../data/treeBlock.rds \
		$(RP)/empirical/R/geom_violin_hybrid.R
	Rscript $< $@
## one contrast per plot (Fig. 5 has both, as two panels): % is ag_gain_care
## (effect of male care) or ag_gain_spawning (effect of group spawning)
pix/rtmb_%.png: $(RP)/plot_case.R $(RP)/empirical/R/methods.R \
		$(RP)/empirical/R/geom_violin_hybrid.R $(RP_AG)/draws.rds $(RP_AG)/diagnostics.csv
	Rscript $< $(RP_AG)/draws.rds --contrasts=$* --one-sampler --aspect=1 --width=10 --out=$@
pix/rtmb_ag_counts.png: $(RP)/plot_counts.R $(RP)/empirical/R/methods.R \
		$(RP_AG)/draws.rds $(RP_AG)/diagnostics.csv $(RP_AG)/transition_counts/maps.rds
	Rscript $< $@

## literature-survey counts (BayesTraits slide). lit_review.rds is committed;
## it is rebuilt only when the paper's lit_review/ directory is available
LIT_REVIEW = $(RTMB_PAPER)/lit_review
ifneq ($(wildcard $(LIT_REVIEW)/lit_review.qmd),)
lit_review.rds: lit_review.R $(addprefix $(LIT_REVIEW)/, lit_review.qmd priors_table.csv \
		screen_decisions.csv classify.csv inference_mode.csv inference_mode_excluded.csv \
		candidates.csv abstract_screen.csv)
	Rscript $< $@ $(LIT_REVIEW)
endif

AG_Jyväskylä.html: lit_review.rds

## posterior contrasts of the primary analysis (treeblock, 12-parameter model,
## gain/loss priors), from the targets store one level up
pix/results_contrasts.png: results_contrasts_plot.R ../_targets/objects/contr_long_ag_mcmc_tb
	Rscript $< $@

AG_Jyväskylä.html: pix/results_contrasts.png

AG_Jyväskylä.html: pix/rtmb_prior_rates.png pix/rtmb_ag_gain_care.png pix/rtmb_ag_gain_spawning.png \
	pix/rtmb_ag_counts.png

AG_csesem.html: AG_csesem.rmd ../corHMM.bib
	Rscript -e 'rmarkdown::render("AG_csesem.rmd")'

upload:
	scp AG_Jyväskylä.html ms.mcmaster.ca:~/public_html/misc




