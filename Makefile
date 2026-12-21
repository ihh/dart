# Makefile for xrate.
#
# Requires GNU make, a C++11 compiler, a C compiler and perl (used at build
# time to generate the list of logging tags and to embed Scheme sources).
#
#   make              build bin/xrate (optimized)
#   make DEBUG=1      build an unoptimized binary with extra run-time checks
#   make clean        remove build products
#
# Object files go in build/<variant>/, executables in bin/.

# ---------------------------------------------------------------------------
# Toolchain and flags

CXX      ?= g++
CC       ?= cc
PERL     ?= perl
AR       ?= ar

# Optimization. The historical default for DART is -O3 -ffast-math.
# The embedded Scheme interpreter (chibi-scheme, written in C) is always
# compiled without -ffast-math, which would break its arithmetic.
ifeq ($(DEBUG),1)
VARIANT   = debug
OPTFLAGS  = -g -O0 -include src/util/dartdebug.h
CHIBI_OPTFLAGS = -g -O0
else
VARIANT  ?= release
OPTFLAGS ?= -O3 -ffast-math
CHIBI_OPTFLAGS ?= -O2
endif

BUILD    := build/$(VARIANT)
BINDIR   := bin

# DARTDIR_DEFAULT is where xrate looks for its data files when the DARTDIR
# environment variable is unset.
DARTDIR_DEFAULT ?= $(CURDIR)

CHIBI_DIR      := third_party/chibi-scheme
# Build chibi without dynamic loading, its module system or green threads:
# xrate needs none of them, and they would tie the binary to files on disk.
CHIBI_CPPFLAGS := -I$(CHIBI_DIR)/include -DSEXP_USE_DL=0 -DSEXP_USE_MODULES=0 -DSEXP_USE_GREEN_THREADS=0
CHIBI_CFLAGS   ?= $(CHIBI_OPTFLAGS) -w

CPPFLAGS += -Isrc $(CHIBI_CPPFLAGS) -DDARTDIR_DEFAULT='"$(DARTDIR_DEFAULT)"'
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

# chibi-scheme core
CHIBI_SRCS := $(addprefix $(CHIBI_DIR)/,gc.c sexp.c bignum.c gc_heap.c opcodes.c vm.c eval.c simplify.c)
CHIBI_OBJS := $(patsubst $(CHIBI_DIR)/%.c,$(BUILD)/obj/chibi/%.o,$(CHIBI_SRCS))

# Scheme files compiled into the binary, as NAME=PATH (see tools/embed-scheme.pl)
SCHEME_EMBEDDED := \
  init-7.scm=$(CHIBI_DIR)/lib/init-7.scm \
  xrate-prelude.scm=scheme/xrate-prelude.scm \
  xrate-stdlib.scm=scheme/xrate-stdlib.scm \
  srfi/1.sld=$(CHIBI_DIR)/lib/srfi/1.sld \
  $(foreach f,$(notdir $(wildcard $(CHIBI_DIR)/lib/srfi/1/*.scm)),srfi/1/$(f)=$(CHIBI_DIR)/lib/srfi/1/$(f))
SCHEME_EMBEDDED_SRC := $(BUILD)/gen/scheme_embedded.cc
SCHEME_EMBEDDED_OBJ := $(BUILD)/obj/gen/scheme_embedded.o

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

$(LIBXRATE): $(LIB_OBJS) $(CHIBI_OBJS) $(SCHEME_EMBEDDED_OBJ)
	rm -f $@
	$(AR) rcs $@ $^

$(BUILD)/obj/%.o: src/%.cc | $(LOGTAGS)
	@mkdir -p $(dir $@)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -MMD -MP -c -o $@ $<

$(BUILD)/obj/chibi/%.o: $(CHIBI_DIR)/%.c
	@mkdir -p $(dir $@)
	$(CC) $(CHIBI_CPPFLAGS) $(CHIBI_CFLAGS) -MMD -MP -c -o $@ $<

$(SCHEME_EMBEDDED_OBJ): $(SCHEME_EMBEDDED_SRC) | $(LOGTAGS)
	@mkdir -p $(dir $@)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -MMD -MP -c -o $@ $<

$(SCHEME_EMBEDDED_SRC): tools/embed-scheme.pl $(foreach f,$(SCHEME_EMBEDDED),$(lastword $(subst =, ,$(f)))) Makefile
	@mkdir -p $(dir $@)
	$(PERL) tools/embed-scheme.pl $(SCHEME_EMBEDDED) > $@.tmp && mv $@.tmp $@

$(LOGTAGS): tools/make-logtags.pl $(filter-out $(LOGTAGS),$(ALL_SRCS))
	$(PERL) tools/make-logtags.pl src > $@.tmp && mv $@.tmp $@

$(BINDIR):
	mkdir -p $@

clean:
	rm -rf build $(XRATE) $(LOGTAGS)

-include $(LIB_OBJS:.o=.d) $(CHIBI_OBJS:.o=.d) $(SCHEME_EMBEDDED_OBJ:.o=.d) $(BUILD)/obj/ecfg/xrate.d
