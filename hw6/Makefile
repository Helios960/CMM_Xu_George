LATEX = xelatex
LATEXFLAGS = -interaction=nonstopmode -halt-on-error
PYTHON = python3

DOC = HW6
TEX_SRC = $(DOC).tex preamble.tex

P1_PLOTS = p1_qr_convergence.pdf p1_dispersion.pdf
P2_PLOTS = p2_encut_convergence.pdf
P5_PLOTS = p5a_coti_hull.pdf p5b_aucu_hull.pdf
PLOTS = $(P1_PLOTS) $(P2_PLOTS) $(P5_PLOTS)

HULL_CSVS = $(wildcard Co-Ti.csv code/hulls/Co-Ti.csv hulls/Co-Ti.csv \
                       Au-Cu.csv code/hulls/Au-Cu.csv hulls/Au-Cu.csv)

.PHONY: all plots report clean distclean

all: report

# Compile the PDF report using XeLaTeX (two passes for cross-references)
report: $(DOC).pdf

$(DOC).pdf: $(TEX_SRC) $(PLOTS)
	$(LATEX) $(LATEXFLAGS) $(DOC).tex
	$(LATEX) $(LATEXFLAGS) $(DOC).tex

# Generate all figures
plots: $(PLOTS)

# Problem 1: QR orthogonality and spring-chain iteration
$(P1_PLOTS): qr_lab.py
	$(PYTHON) qr_lab.py --all --N=8

# Problem 2(a): Silicon ENCUT convergence plot
$(P2_PLOTS): analyze_p2_si.py
	$(PYTHON) analyze_p2_si.py

# Problem 5: Co-Ti and Cu-Au convex hull plots
$(P5_PLOTS): Problem5.py $(HULL_CSVS)
	$(PYTHON) Problem5.py

# Remove LaTeX auxiliary files
clean:
	rm -f *.aux *.log *.out *.toc *.synctex.gz *.fls *.fdb_latexmk

# Remove all generated artifacts (run before committing to GitHub)
distclean: clean
	rm -f $(DOC).pdf $(PLOTS)