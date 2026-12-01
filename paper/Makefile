# Build the report PDF with Tectonic: make -C paper
PY ?= python3
SUPPLEMENT := $(wildcard supplement/*.tsv)

all: build/main.pdf build/submission.zip

build/main.pdf: main.tex references.bib sections/*.tex floats/*.tex figures/*.pdf oup-authoring-template.cls build/supplement-tables.tex
	mkdir -p build
	tectonic -X compile main.tex --outdir build

build/supplement-tables.tex: tools/make_supplement.py tools/make_floats.py $(SUPPLEMENT)
	mkdir -p build
	$(PY) tools/make_supplement.py > $@.tmp
	mv $@.tmp $@

build/submission.zip: build/main.pdf supplement/README.md $(SUPPLEMENT)
	$(PY) -m zipfile -c $@.tmp build/main.pdf supplement
	mv $@.tmp $@

# Regenerate figure floats and tables from captions/ and the step tables (run after redrawing figures).
floats:
	cd .. && $(PY) -I paper/tools/make_floats.py && $(PY) -I paper/tools/make_tables.py

# Redraw every figure from docs/reports (needs matplotlib, biopython, scipy and Liberation Sans),
# then copy the PDFs and captions into the paper.
figures:
	for d in figure-1 figure-2 figure-3 figure-4 figure-5 figure-6 figure-7 methods-1 methods-2 methods-3; do \
	  (cd figure-src/$$d && $(PY) draw_$$(echo $$d | tr - _).py) && cp figure-src/$$d/$$d.pdf figures/ && cp figure-src/$$d/caption.txt captions/$$d.txt; \
	done
	$(MAKE) floats

clean:
	rm -rf build

.PHONY: all floats figures clean
