LATEX = xelatex
LATEXFLAGS = -interaction=nonstopmode -halt-on-error

REPORT_NAME = HW6
TEX_SRC = $(REPORT_NAME).tex preamble.tex

DIAGRAMS = p1_qr_convergence.pdf p1_dispersion.pdf \
           p2_encut_convergence.pdf \
           p5a_coti_hull.pdf p5b_aucu_hull.pdf

.PHONY: all report plots p1 p2 p5 clean distclean

all: report

# Primary compilation target (two passes for cross-references)
report: $(REPORT_NAME).pdf

$(REPORT_NAME).pdf: $(TEX_SRC) $(DIAGRAMS)
	$(LATEX) $(LATEXFLAGS) $(REPORT_NAME).tex
	$(LATEX) $(LATEXFLAGS) $(REPORT_NAME).tex

# Generate all PDF figures from Python scripts
plots: $(DIAGRAMS)

p1_qr_convergence.pdf p1_dispersion.pdf: qr_lab.py
	python3 qr_lab.py --all --N=8

p2_encut_convergence.pdf: analyze_p2_si.py
	python3 analyze_p2_si.py

p5a_coti_hull.pdf p5b_aucu_hull.pdf: analyze_p5_hulls.py Co-Ti.csv Au-Cu.csv
	python3 analyze_p5_hulls.py

# Convenience targets for individual problems
p1:
	python3 qr_lab.py --all --N=8

p2:
	python3 analyze_p2_si.py

p5:
	python3 analyze_p5_hulls.py

clean:
	rm -f *.aux *.log *.out *.toc *.synctex.gz *.fls *.fdb_latexmk

distclean: clean
	rm -f $(REPORT_NAME).pdf $(DIAGRAMS)