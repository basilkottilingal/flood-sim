# hmesh.pdf: libhmesh as it is, with the plans to come
# remesh.pdf: remeshing a surface: the operations, threads, a GPU, batches
#   of collapses without races, the partitioned rounds as built
# callgraph.pdf: who calls whom among the public functions, one landscape
#   page, from the sources (needs graphviz)
DOCS = hmesh remesh callgraph

all: $(DOCS:=.pdf)

%.pdf: %.tex
	pdflatex -interaction=nonstopmode -halt-on-error $< > /dev/null
	pdflatex -interaction=nonstopmode -halt-on-error $< > /dev/null

clean:
	rm -f $(DOCS:=.pdf) $(DOCS:=.aux) $(DOCS:=.log) $(DOCS:=.out) \
	  $(DOCS:=.toc) fig-part3d.tex fig-held3d.tex \
	  fig-callgraph.pdf fig-callgraph-legend.tex callgraph.dot

hmesh.pdf: fig-part3d.tex

remesh.pdf: $(wildcard remesh/*.tex) fig-held3d.tex

callgraph.pdf: fig-callgraph.pdf

# the call graph of the public functions, from the sources (graphviz)
fig-callgraph.pdf: callgraph.py $(wildcard ../*.c ../*.h)
	python3 callgraph.py
	dot -Tpdf callgraph.dot -o $@

fig-part3d.tex: fig-part3d.py
	python3 fig-part3d.py

fig-held3d.tex: fig-held3d.py fig-part3d.py
	python3 fig-held3d.py

.PHONY: all clean
