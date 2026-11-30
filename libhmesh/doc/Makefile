# hmesh.pdf: libhmesh as it is, with the plans to come
# remesh.pdf: remeshing a surface, serial, threads, GPU and MPI (a design)
DOCS = hmesh remesh

all: $(DOCS:=.pdf)

%.pdf: %.tex
	pdflatex -interaction=nonstopmode -halt-on-error $< > /dev/null
	pdflatex -interaction=nonstopmode -halt-on-error $< > /dev/null

clean:
	rm -f $(DOCS:=.pdf) $(DOCS:=.aux) $(DOCS:=.log) $(DOCS:=.out) \
	  $(DOCS:=.toc)

.PHONY: all clean
