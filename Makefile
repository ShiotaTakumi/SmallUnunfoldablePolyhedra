# Everything here needs only Python 3.8 or later (standard library). See README.md.
PYTHON ?= python3

.PHONY: all check test docs figures clean

all: check test

# Check the four polyhedra: exit status 0 if every edge unfolding of each of them overlaps.
check:
	$(PYTHON) check.py --all

# The tests: the four polyhedra, polyhedra that do unfold, invalid inputs, the arithmetic.
test:
	$(PYTHON) -m unittest discover -s tests -v

# Regenerate docs/polyhedra.md from polyhedra/ and the results of check.py.
docs:
	$(PYTHON) tools/polyhedra_md.py > docs/polyhedra.md

# Regenerate the pictures: docs/img/four_polyhedra.svg (the four polyhedra turning, at the top of
# README.md); the animations of the edge unfoldings: docs/img/Q_unfoldings.svg (shown in README.md),
# and pages of 45 for the others in docs/img/<name>_unfoldings/; then the Markdown pages that show
# them on GitHub (docs/img/README.md and one page for each SVG). docs/unfoldings.html shows the same.
figures:
	$(PYTHON) tools/spin_svg.py
	for p in Q CF7 T7 ON7; do $(PYTHON) tools/unfoldings_svg.py polyhedra/$$p.json || exit 1; done
	$(PYTHON) tools/unfoldings_md.py

clean:
	rm -rf __pycache__ tests/__pycache__ tools/__pycache__
