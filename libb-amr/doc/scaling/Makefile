# scaling.pdf: the numbers come from tests/bench_scaling.sh (runs, mg) and
# scaling-model.py; the tables in scaling.tex are copied from its output
DOC = scaling

all: $(DOC).pdf

$(DOC).pdf: $(DOC).tex ops.tex memory.tex placement.tex
	pdflatex -interaction=nonstopmode -halt-on-error $(DOC).tex > /dev/null
	pdflatex -interaction=nonstopmode -halt-on-error $(DOC).tex > /dev/null

clean:
	rm -f $(DOC).pdf $(DOC).aux $(DOC).log $(DOC).out $(DOC).toc

.PHONY: all clean
