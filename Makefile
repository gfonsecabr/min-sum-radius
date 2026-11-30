# Builds the solvers kmsr (plane) and kmsr3d (R^3), and the brute-force
# solvers bruteK and bruteK3 used by check_brute.py and check_brute3d.py.
# pgl (a public header-only geometry library) is expected in ./pgl;
# `make pgl` (or the first `make`) clones it at the commit we used.

CXX      ?= g++
CC       ?= gcc
CXXFLAGS ?= -std=c++23 -O3 -march=native -DNDEBUG -Wall -Wextra
CFLAGS   ?= -O2
PGL      ?= pgl
PGL_URL   = https://github.com/gfonsecabr/pgl
PGL_COMMIT = af802fdd70a3b214f7caa9838375b1db4d6823c4

all: kmsr kmsr3d bruteK bruteK3

kmsr: kmsr.cpp | $(PGL)/include/pgl.hpp
	$(CXX) $(CXXFLAGS) -I$(PGL)/include -o $@ $<

kmsr3d: kmsr3d.cpp | $(PGL)/include/pgl.hpp
	$(CXX) $(CXXFLAGS) -I$(PGL)/include -o $@ $<

bruteK: bruteK.c
	$(CC) $(CFLAGS) -o $@ $< -lm

bruteK3: bruteK3.c
	$(CC) $(CFLAGS) -o $@ $< -lm

$(PGL)/include/pgl.hpp:
	git clone $(PGL_URL) $(PGL) && git -C $(PGL) checkout $(PGL_COMMIT)

pgl: $(PGL)/include/pgl.hpp

clean:
	$(RM) kmsr kmsr3d bruteK bruteK3

.PHONY: all pgl clean
