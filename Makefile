# check.py, the tests and the tools need only Python 3.8 or later (standard library). The counting
# of Section 4 of the paper (counting/, `make zdd` and `make table`) also needs mpmath, git, CMake and a
# C++17 compiler, and the search of Section 3 (search/, `make search` and `make records`) NumPy and a
# C++17 compiler. See README.md, counting/README.md and search/README.md.
PYTHON ?= python3

# The ZDD program spanning_tree_zdd of CountingNonoverlappingUnfoldings (Shiota et al., CCCG 2025),
# at a fixed commit, with the libraries TdZdd and frontier_basic_tdzdd at the commits it records.
CNU_URL = https://github.com/ShiotaTakumi/CountingNonoverlappingUnfoldings.git
CNU_COMMIT = ec7ec96d0f656bac42d078d75818e2421b4c4c25
ZDD_DIR = counting/build

.PHONY: all check test docs figures zdd table search records clean distclean

all: check test

# Check the five polyhedra: exit status 0 if every edge unfolding of each of them overlaps (AT10 and ATS11 take
# minutes).
check:
	$(PYTHON) check.py --all

# The tests: the five polyhedra (AT10 and ATS11 without their edge unfoldings), whether they are stacked,
# polyhedra that do unfold, invalid inputs, the arithmetic.
test:
	$(PYTHON) -m unittest discover -s tests -v

# Regenerate docs/polyhedra.md from polyhedra/ and the results of check.py.
docs:
	$(PYTHON) tools/polyhedra_md.py > docs/polyhedra.md

# Regenerate the pictures: docs/img/polyhedra_turning.svg (the five polyhedra turning, at the top of
# README.md); the animations of the edge unfoldings: docs/img/Q_unfoldings.svg (shown in README.md),
# and pages of 45 for CF7 and T7 in docs/img/<name>_unfoldings/ (AT10 and ATS11 have too
# many edge unfoldings to animate); then the Markdown pages that show
# them on GitHub (docs/img/README.md and one page for each SVG). docs/unfoldings.html shows the same.
figures:
	$(PYTHON) tools/spin_svg.py
	for p in Q CF7 T7; do $(PYTHON) tools/unfoldings_svg.py polyhedra/$$p.json || exit 1; done
	$(PYTHON) tools/unfoldings_md.py

# Fetch and build the ZDD program (counting/build/spanning_tree_zdd).
zdd: $(ZDD_DIR)/spanning_tree_zdd

$(ZDD_DIR)/spanning_tree_zdd:
	rm -rf $(ZDD_DIR)/src $(ZDD_DIR)/cmake
	git clone -q $(CNU_URL) $(ZDD_DIR)/src
	git -C $(ZDD_DIR)/src -c advice.detachedHead=false checkout -q $(CNU_COMMIT)
	git -C $(ZDD_DIR)/src -c url."https://github.com/".insteadOf="git@github.com:" submodule update -q --init lib/tdzdd lib/frontier_basic_tdzdd
	cmake -S $(ZDD_DIR)/src/cpp/spanning_tree_zdd -B $(ZDD_DIR)/cmake -DCMAKE_BUILD_TYPE=Release
	cmake --build $(ZDD_DIR)/cmake
	cp $(ZDD_DIR)/cmake/spanning_tree_zdd $@

# Table 3 of the paper: rotational unfolding and the ZDD for Q, CF7, T7, AT10 and ATS11.
table: zdd
	$(PYTHON) counting/count.py --all

# Build the evaluators of the search (search/cpp/build/).
search:
	$(MAKE) -C search/cpp

# Check the records of the search that found the polyhedra (search/records/).
records: search
	$(PYTHON) search/python/negcurv/check_records.py

clean:
	rm -rf __pycache__ tests/__pycache__ tools/__pycache__ counting/__pycache__ counting/rotational/__pycache__ counting/out

# Also remove the fetched and built ZDD program and the built evaluators of the search.
distclean: clean
	rm -rf $(ZDD_DIR)
	$(MAKE) -C search/cpp clean
