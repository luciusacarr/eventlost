# Copyright (c) 2026 EVENT LOST contributors
#
# Makefile adapted from UWCubeSat/lost (commit 2d94a69f), which is
# Copyright (c) 2020 Mark Polyakov, Karen Haining, Muki Kiboigo,
# released under the MIT license.
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.

# Simple makefile: Compile all .cpp files into .o files, generating "dependency" .d files too (see
# https://stackoverflow.com/q/2394609)

SRCS := $(wildcard src/*.cpp)
TESTS := $(wildcard test/*.cpp)
MANS := $(wildcard documentation/*.man)
MAN_TXTS := $(patsubst documentation/%.man, documentation/%.txt, $(MANS))
MAN_HS := $(patsubst documentation/%.man, documentation/man-%.h, $(MANS))
DOXYGEN_DIR := ./documentation/doxygen
OBJS := $(patsubst %.cpp,%.o,$(SRCS))
TEST_OBJS := $(patsubst %.cpp,%.o,$(TESTS) $(filter-out %/main.o, $(OBJS)))
DEPS := $(patsubst %.cpp,%.d,$(SRCS) $(TESTS)) # includes tests
BIN  := eventlost
TEST_BIN := ./eventlost-test

CATALOG := tycho2-color-catalog.tsv

LIBS     :=
CXXFLAGS := $(CXXFLAGS) -Ivendor -Isrc -Idocumentation -Wall -Wextra -Wno-missing-field-initializers -pedantic --std=c++17
RELEASE_CXXFLAGS := $(CXXFLAGS) -O3
# debug flags:
CXXFLAGS := $(CXXFLAGS) -ggdb -fno-omit-frame-pointer
ifndef LOST_DISABLE_ASAN
	CXXFLAGS := $(CXXFLAGS) -fsanitize=address
endif

RELEASE_LDFLAGS := $(LDFLAGS)

# debug link flags:
ifndef LOST_DISABLE_ASAN
	LDFLAGS := $(LDFLAGS) -fsanitize=address
endif

# Use Double Mode by default.
# If compiled with LOST_FLOAT_MODE=1, we will use floats.
ifdef LOST_FLOAT_MODE
	CXXFLAGS := $(CXXFLAGS) -Wdouble-promotion -Werror=double-promotion -D LOST_FLOAT_MODE
endif

all: $(BIN)

release: CXXFLAGS := $(RELEASE_CXXFLAGS)
release: LDFLAGS := $(RELEASE_LDFLAGS)
release: all

$(BIN): $(OBJS)
	$(CXX) $(LDFLAGS) -o $(BIN) $(OBJS) $(LIBS)

documentation/%.txt: documentation/%.man
	groff -mandoc -Tascii $< > $@
	printf '\0' >> $@

documentation/man-%.h: documentation/%.txt
	xxd -i $< > $@

src/main.o: $(MAN_HS)

docs:
	doxygen

lint:
	cpplint --recursive src test

%.o: %.cpp
	$(CXX) $(CXXFLAGS) -MMD -c $< -o $@

-include $(DEPS)

test: $(BIN) $(TEST_BIN)
	$(TEST_BIN)
	bash ./test/scripts/track-parity.sh

$(TEST_BIN): $(TEST_OBJS)
	$(CXX) $(LDFLAGS) -o $(TEST_BIN) $(TEST_OBJS) $(LIBS)

clean:
	rm -f $(OBJS) $(DEPS) $(TEST_OBJS) $(MAN_HS) $(MAN_TXTS)
	rm -rf $(DOXYGEN_DIR)

.PHONY: all release clean test docs lint
