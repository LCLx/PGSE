CXX ?= c++
CXXFLAGS ?= -O2 -Wall -Wextra
HEADERS = $(wildcard ALGO/*.h)

build/pgse: ALGO/main.cpp $(HEADERS)
	@mkdir -p build
	$(CXX) -std=c++11 $(CXXFLAGS) $< -o $@

build/test_gravity: tests/test_gravity.cpp $(HEADERS)
	@mkdir -p build
	$(CXX) -std=c++11 $(CXXFLAGS) $< -o $@

.PHONY: test clean
test: build/test_gravity
	./build/test_gravity

clean:
	rm -rf build
