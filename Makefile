# Makefile for xrate.
#
# Requires GNU make, a C++11 compiler and perl (used at build time to
# generate the list of logging tags).
#
#   make              build bin/xrate (optimized)
#   make DEBUG=1      build an unoptimized binary with extra run-time checks
#   make clean        remove build products
#
# Object files go in build/<variant>/, executables in bin/.

# ---------------------------------------------------------------------------
# Toolchain and flags

CXX      ?= g++
PERL     ?= perl
AR       ?= ar

# Optimization. The historical default for DART is -O3 -ffast-math.
ifeq ($(DEBUG),1)
VARIANT   = debug
OPTFLAGS  = -g -O0 -include src/util/dartdebug.h
else
VARIANT  ?= release
OPTFLAGS ?= -O3 -ffast-math
endif

BUILD    := build/$(VARIANT)
BINDIR   := bin

# DARTDIR_DEFAULT is where xrate looks for its data files when the DARTDIR
# environment variable is unset.
DARTDIR_DEFAULT ?= $(CURDIR)

CPPFLAGS += -Isrc -DDARTDIR_DEFAULT='"$(DARTDIR_DEFAULT)"'
CXXFLAGS += -std=c++11 $(OPTFLAGS) -Wall -Wno-overloaded-virtual
LDLIBS   += -lm

# Optional: link against libhmsbeagle for GPU-accelerated pruning (make BEAGLE=1).
ifeq ($(BEAGLE),1)
CPPFLAGS += -DBEAGLE_INCLUDED=1 $(shell pkg-config --cflags hmsbeagle-1.0)
LDLIBS   += $(shell pkg-config --libs hmsbeagle-1.0)
endif

# ---------------------------------------------------------------------------
# Sources

# Library modules, in dependency order (each depends only on those after it).
MODULES  := ecfg scfg hsm irrev tree seq util newmat randlib

LIB_SRCS := $(filter-out src/ecfg/xrate.cc,$(foreach m,$(MODULES),$(wildcard src/$(m)/*.cc)))
LIB_OBJS := $(patsubst src/%.cc,$(BUILD)/obj/%.o,$(LIB_SRCS))
LIBXRATE := $(BUILD)/libxrate.a

XRATE    := $(BINDIR)/xrate

# Generated header listing every logging tag (for 'xrate -loghelp').
LOGTAGS  := src/util/logtags.h
ALL_SRCS := $(foreach m,$(MODULES),$(wildcard src/$(m)/*.cc src/$(m)/*.h))

# ---------------------------------------------------------------------------
# Targets

.PHONY: all clean
.DEFAULT_GOAL := all

all: $(XRATE)

$(XRATE): $(BUILD)/obj/ecfg/xrate.o $(LIBXRATE) | $(BINDIR)
	$(CXX) $(CXXFLAGS) $(LDFLAGS) -o $@ $< $(LIBXRATE) $(LDLIBS)

$(LIBXRATE): $(LIB_OBJS)
	rm -f $@
	$(AR) rcs $@ $^

$(BUILD)/obj/%.o: src/%.cc | $(LOGTAGS)
	@mkdir -p $(dir $@)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -MMD -MP -c -o $@ $<

$(LOGTAGS): src/util/make-logtags.pl $(filter-out $(LOGTAGS),$(ALL_SRCS))
	$(PERL) src/util/make-logtags.pl src > $@.tmp && mv $@.tmp $@

$(BINDIR):
	mkdir -p $@

clean:
	rm -rf build $(XRATE) $(LOGTAGS)

-include $(LIB_OBJS:.o=.d) $(BUILD)/obj/ecfg/xrate.d
