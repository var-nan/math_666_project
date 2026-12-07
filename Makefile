# Needs a C++20 compiler (GCC >= 10 or Clang >= 12).
CXX      ?= g++
CXXFLAGS ?= -std=c++20 -O3 -march=native -DNDEBUG -Wall -Wextra -pthread -Iinclude
DBGFLAGS  = -std=c++20 -O1 -g -fsanitize=address,undefined -Wall -Wextra -pthread -Iinclude

HEADERS = $(wildcard include/*.hpp)
TESTS   = test_balance_subtree \
          test_local_balance test_full_pipeline

all: octree_bench

octree_bench: $(HEADERS)
	$(CXX) $(CXXFLAGS) src/main.cpp -o $@

# Debug build of every test, with AddressSanitizer + UBSan; runs them all.
test: $(TESTS)
	@for t in $(TESTS); do printf "%-24s" $$t; ./$$t | tail -1 || exit 1; done

test_%: src/test_%.cpp $(HEADERS)
	$(CXX) $(DBGFLAGS) $< -o $@

clean:
	rm -f octree_bench $(TESTS)

.PHONY: all test clean