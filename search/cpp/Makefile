# Shared libraries of the evaluators (called from Python with ctypes) and the counter of LR trees, in build/.
CXX ?= c++
CXXFLAGS = -O3 -std=c++17 -Wall -Wextra -fPIC -I./include
SRC = src/evaluator.cpp
HDR = include/geometry.hpp include/embedding.hpp

all: build/libufc.so build/liblr.so build/libufc_lr.so build/lr_count

# The evaluator of edge unfoldings (python/ceval.py)
build/libufc.so: $(SRC) $(HDR)
	mkdir -p build
	$(CXX) $(CXXFLAGS) -shared -o $@ $(SRC)

# The same evaluator for up to 40 vertices and 72 faces (python/acute/lr_eval.py uses it only for the
# test of the embedding and for the curvatures)
build/libufc_lr.so: $(SRC) $(HDR)
	mkdir -p build
	$(CXX) $(CXXFLAGS) -DUFC_MAXV=40 -DUFC_MAXF=72 -shared -o $@ $(SRC)

# The evaluator of the LR trees only (python/acute/lr_eval.py)
build/liblr.so: src/lr_eval.cpp include/geometry.hpp
	mkdir -p build
	$(CXX) $(CXXFLAGS) -pthread -shared -o $@ src/lr_eval.cpp

# The counter of the LR trees (python/acute/lr_count.py)
build/lr_count: src/lr_count.cpp
	mkdir -p build
	$(CXX) -O2 -std=c++17 -Wall -o $@ src/lr_count.cpp

clean:
	rm -rf build

.PHONY: all clean
