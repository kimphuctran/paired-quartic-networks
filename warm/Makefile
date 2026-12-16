CXX ?= g++
CXXFLAGS = -O3 -march=native -std=c++17 -Wall -Wextra -Wpedantic -fPIC -ffp-contract=off -fno-math-errno
timing.so: timing.cpp root.hpp ray_step.hpp
	$(CXX) $(CXXFLAGS) -shared timing.cpp -o timing.so
clean:
	rm -f timing.so
