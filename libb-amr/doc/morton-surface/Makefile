# morton-surface.pdf: the tables and plot data are computed by msurf
DOC = morton-surface

all: $(DOC).pdf

msurf: msurf.c
	gcc -O2 -march=native -fopenmp -Wall -Wextra msurf.c -lm -o msurf

tab-uniform.tex: msurf
	./msurf 2> msurf.log && ./msurf worst

$(DOC).pdf: $(DOC).tex tab-uniform.tex
	pdflatex -interaction=nonstopmode -halt-on-error $(DOC).tex > /dev/null
	pdflatex -interaction=nonstopmode -halt-on-error $(DOC).tex > /dev/null

clean:
	rm -f $(DOC).pdf $(DOC).aux $(DOC).log $(DOC).out msurf msurf.log \
	  run.log tab-*.tex fig-*.tex *.dat

.PHONY: all clean
