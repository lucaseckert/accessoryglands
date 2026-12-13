## AG_statssem.html: AG_statssem.rmd corHMM.bib
##	Rscript -e 'rmarkdown::render("AG_statssem.rmd")'

## needs: diversitree, corHMM latest version 
ALL: AG_Jyväskylä.html

AG_%.html: AG_%.qmd corHMM.bib reflist2.csl
	quarto render $<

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
../pix/lrt_refit.rds: lrt_refit.R ../data/treeSingle.rds ../data/binaryTraitData.csv
	Rscript $<
../pix/lrt_comp_tikz.tex: lrt_comp_tikz.R ../pix/lrt_refit.rds
	Rscript $< $@
../pix/lrt_comp_tikz.pdf: ../pix/lrt_comp_tikz.tex
	cd ../pix && pdflatex -interaction=nonstopmode lrt_comp_tikz.tex && rm -f lrt_comp_tikz.aux lrt_comp_tikz.log
../pix/lrt_comp_tikz.png: ../pix/lrt_comp_tikz.pdf
	pdftocairo -png -r 300 -singlefile $< $(basename $@)

AG_Jyväskylä.html: ../pix/lrt_comp_tikz.png

AG_csesem.html: AG_csesem.rmd ../corHMM.bib
	Rscript -e 'rmarkdown::render("AG_csesem.rmd")'

upload:
	scp AG_statssem.html ms.mcmaster.ca:~/public_html/misc




