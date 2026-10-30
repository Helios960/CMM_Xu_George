.PHONY: all clean report rnumbers rwalk diffusion gases

REPORT_NAME = HW4

# Diagram dependencies
DIAGRAMS = p1a_uniform_histograms.pdf p1b_box_muller.pdf \
           p2a_walk_moments.pdf p2b_diffusive_fit.pdf \
           p3b_diffusion_snapshots.pdf \
           bonus_gaussian_comparison.pdf bonus_mixing.pdf

all: report

# Primary compilation target
report: $(REPORT_NAME).pdf

$(REPORT_NAME).pdf: $(REPORT_NAME).tex $(DIAGRAMS)
	xelatex -interaction=nonstopmode $(REPORT_NAME).tex
	xelatex -interaction=nonstopmode $(REPORT_NAME).tex

# Python execution rules to generate the diagrams
p1a_uniform_histograms.pdf: rnumbers.py
	python rnumbers.py --part 1a

p1b_box_muller.pdf: rnumbers.py
	python rnumbers.py --part 1b

bonus_gaussian_comparison.pdf: rnumbers.py
	python rnumbers.py --part bonus

p2a_walk_moments.pdf: rwalk.py
	python rwalk.py --part 2a

p2b_diffusive_fit.pdf: rwalk.py
	python rwalk.py --part 2b

p3b_diffusion_snapshots.pdf: diffusion.py
	python diffusion.py --part 3b

bonus_mixing.pdf: gases.py
	python gases.py --part bonus

# Manual execution targets for assignment requirements
rnumbers:
	python rnumbers.py --part $(PART)

rwalk:
	python rwalk.py --part $(PART)

diffusion:
	python diffusion.py --part $(PART)

gases:
	python gases.py --part $(PART)

clean:
	rm -f *.aux *.log *.out *.pdf