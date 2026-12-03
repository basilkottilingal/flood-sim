# hmesh.pdf: libhmesh as it is, with the plans to come
# remesh.pdf: remeshing a surface, serial, threads, GPU and MPI (a design)
# collapse-batch.pdf: batching collapses without races, an edge colouring
#   (a discussion)
# part-remesh.pdf: remeshing a partitioned mesh, the code as built
DOCS = hmesh remesh collapse-batch part-remesh

all: $(DOCS:=.pdf)

%.pdf: %.tex
	pdflatex -interaction=nonstopmode -halt-on-error $< > /dev/null
	pdflatex -interaction=nonstopmode -halt-on-error $< > /dev/null

clean:
	rm -f $(DOCS:=.pdf) $(DOCS:=.aux) $(DOCS:=.log) $(DOCS:=.out) \
	  $(DOCS:=.toc)

.PHONY: all clean
