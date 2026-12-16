CXX ?= g++
CXXFLAGS = -O3 -march=native -std=c++17 -Wall -Wextra -Wpedantic -fPIC -ffp-contract=off
native.so: pair_newton.cpp graph_baselines.cpp baselines.cpp fast_check.cpp root.hpp $(wildcard *.hpp)
	$(CXX) $(CXXFLAGS) -shared pair_newton.cpp graph_baselines.cpp baselines.cpp fast_check.cpp -o native.so
clean:
	rm -f native.so
