## AG_statssem.html: AG_statssem.rmd corHMM.bib
##	Rscript -e 'rmarkdown::render("AG_statssem.rmd")'

## needs: diversitree, corHMM latest version 
ALL: AG_Jyväskylä.html

AG_%.html: AG_%.qmd ../corHMM.bib reflist2.csl
	quarto render $<

AG_csesem.html: AG_csesem.rmd corHMM.bib
	Rscript -e 'rmarkdown::render("AG_csesem.rmd")'

upload:
	scp AG_statssem.html ms.mcmaster.ca:~/public_html/misc




