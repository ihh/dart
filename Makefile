# Makefile for xrate.
#
# Requires GNU make, a C++17 compiler and a C compiler. The tests also need
# perl, as does 'make generate' (see "Generated sources" below).
#
#   make              build bin/xrate (optimized)
#   make DEBUG=1      build an unoptimized binary with extra run-time checks
#   make SANITIZE=1   build build/sanitize/xrate with AddressSanitizer and
#                     UndefinedBehaviorSanitizer, which stop xrate with a
#                     report on memory errors and undefined behaviour
#                     (needs gcc or clang)
#   make wasm         build xrate as WebAssembly (needs the Emscripten SDK);
#                     see doc/WebAssembly.md
#   make test         run the tests (see tests/README.md)
#   make test-wasm    run the tests on the WebAssembly build (needs Node.js)
#   make web          build the web page (web/) as a static site in build/web;
#                     see web/README.md
#   make test-web     test the web page (needs Node.js; uses Playwright and
#                     Chromium too, if installed)
#   make jbrowse      build the JBrowse 2 plugins (needs pnpm); see
#                     jbrowse/README.md
#   make check-gc     run the Scheme tests with chibi-scheme's garbage
#                     collector forced to run very often (slow)
#   make check-sanitize  run the tests on the SANITIZE=1 build (slow)
#   make generate     regenerate the generated sources (needs perl): run it
#                     after adding or removing logging tags, or changing the
#                     embedded Scheme files
#   make clean        remove build products
#
# Object files go in build/<variant>/, executables in bin/ (or, for the
# SANITIZE=1 and check-gc builds, in build/<variant>/).

# ---------------------------------------------------------------------------
# Toolchain and flags

PERL     ?= perl
PYTHON   ?= python3

# Optimization: -O3, and strict IEEE arithmetic. 'make FASTMATH=1' adds
# -ffast-math to the translation units in FASTMATH_SRCS, and to no others.
#
# -ffast-math is off because it buys nothing here and costs reproducibility. It
# lets the compiler reassociate and contract arithmetic, so each result differs
# between compilers by rounding. That is harmless where a number is the answer,
# and not where a comparison between two of them decides something:
# neighbour-joining takes its next join from the smallest distance in the
# matrix, so moving two near-equal distances either side of each other builds a
# different tree, and everything drawn on that tree follows. With it on, gcc and
# clang estimate different trees for the 602 sequences of
# python/XGram/data/rf00001.stk; with it off, they agree.
#
# What it buys is not measurable. A Score is an integer (util/score.h), so the
# recursions are mostly integer arithmetic and a table lookup, and -ffast-math
# has little to work on; what it does reach is the matrix exponentials and the
# distance estimation. Over five runs of codon EM the least CPU time was 6.56s
# with -ffast-math everywhere, 6.91s with it on the recursions alone, and 6.47s
# with it nowhere -- a spread this machine cannot resolve.
#
# -fno-finite-math-only goes with it wherever it is used, to keep the IEEE
# semantics of infinities and NaNs, which xrate relies on (log(0) = -inf is a
# valid score). The embedded Scheme interpreter (chibi-scheme, written in C)
# never gets -ffast-math, which would break its arithmetic.
#
# Under it the tree estimate agrees everywhere: for the 602 sequences of
# python/XGram/data/rf00001.stk, gcc, clang and the WebAssembly build compute
# the same 362404 pairwise distances and 'xrate -nj' writes the same tree, byte
# for byte. What differs between native and WebAssembly is the branch lengths
# the EM of -obl fits afterwards, in about the ninth significant digit, well
# inside the tolerance tests/tools/OutputCompare.pm applies. Tests that compare
# output drawn on a tree supply that tree (see tests/regression/cases).
FASTMATH ?=
ifeq ($(FASTMATH),1)
# override, because FASTMATH=1 arrives on the command line
override FASTMATH := -ffast-math -fno-finite-math-only
endif

# Where FASTMATH=1 puts it: the ECFG dynamic programming recursions, and
# nothing else. util/score.cc stays out even then, because it fills the lookup
# tables every Score goes through (util/score.h) using exp and log, so
# reassociating those moves every score in the program, the pairwise distances
# among them; tree/nj.cc, tree/subdistmat.cc and seq/distmat.cc stay out
# because they are the tree estimate itself.
FASTMATH_SRCS ?= src/ecfg/ecfgdp.cc src/ecfg/fastprune.cc src/ecfg/emitjob.cc
ifeq ($(WASM),1)
# WebAssembly, via Emscripten. Usually invoked as 'make wasm'.
VARIANT   = wasm
CXX       = em++
CC        = emcc
AR        = emar
OPTFLAGS ?= -O3
CHIBI_OPTFLAGS ?= -O2
# xrate relies on C++ exceptions, which Emscripten disables unless asked;
# native WebAssembly exception handling is supported by all current browsers
# and by Node.js 17 and later.
WASM_EH  ?= -fwasm-exceptions
OPTFLAGS += $(WASM_EH)
else ifeq ($(GC_STRESS),1)
# chibi-scheme instrumented for GC stress testing. Usually invoked as 'make check-gc'.
VARIANT   = gcstress
OPTFLAGS ?= -O1 -g
CHIBI_OPTFLAGS ?= -O1 -g
else ifeq ($(SANITIZE),1)
# AddressSanitizer and UndefinedBehaviorSanitizer, and the C++ library's
# checks (such as of vector indices; libstdc++ only). Usually invoked as
# 'make check-sanitize'. Memory leaks are not reported, since xrate does not
# free everything before it exits. chibi-scheme is not checked for unaligned
# accesses (its bytecode has unaligned operands) or signed overflow (its
# number reader checks for overflow after multiplying).
VARIANT   = sanitize
SANITIZERS ?= -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer
OPTFLAGS ?= -O1 -g $(SANITIZERS) -D_GLIBCXX_ASSERTIONS
CHIBI_OPTFLAGS ?= -O1 -g $(SANITIZERS) -fno-sanitize=alignment,signed-integer-overflow
export ASAN_OPTIONS ?= detect_leaks=0
export UBSAN_OPTIONS ?= print_stacktrace=1
else ifeq ($(DEBUG),1)
VARIANT   = debug
OPTFLAGS  = -g -O0 -include src/util/dartdebug.h
CHIBI_OPTFLAGS = -g -O0
else
VARIANT  ?= release
OPTFLAGS ?= -O3
CHIBI_OPTFLAGS ?= -O2
endif

BUILD    := build/$(VARIANT)
BINDIR   := bin

# XRATEDIR_DEFAULT is where xrate looks for its data files when the XRATEDIR
# environment variable is unset. (DARTDIR is still read, as a deprecated
# synonym; see src/util/unixenv.h.)
XRATEDIR_DEFAULT ?= $(CURDIR)

# Put every function and variable in its own section, and have the linker drop
# the ones nothing reaches. xrate was carved out of the larger DART toolkit, so
# a good deal of the retained code -- most of third_party/newmat, and much of the
# sequence and alignment API that the removed programs used -- has no caller
# left. On a release build this takes the native binary down by about a third,
# and it matters more for the WebAssembly build, which a browser has to
# download. It changes no behaviour: the linker removes only what it can prove
# unreachable, and keeps anything reached through a vtable.
SECTION_CFLAGS  := -ffunction-sections -fdata-sections
# Apple's linker spells it differently from GNU ld, lld and wasm-ld.
ifeq ($(shell uname -s),Darwin)
SECTION_LDFLAGS := -Wl,-dead_strip
else
SECTION_LDFLAGS := -Wl,--gc-sections
endif

CHIBI_DIR      := third_party/chibi-scheme
# Build chibi without dynamic loading, its module system or green threads:
# xrate needs none of them, and they would tie the binary to files on disk.
CHIBI_CPPFLAGS := -I$(CHIBI_DIR)/include -DSEXP_USE_DL=0 -DSEXP_USE_MODULES=0 -DSEXP_USE_GREEN_THREADS=0
CHIBI_CFLAGS   ?= $(CHIBI_OPTFLAGS) -w
CHIBI_CFLAGS   += $(SECTION_CFLAGS)

CPPFLAGS += -Isrc -Ithird_party $(CHIBI_CPPFLAGS) -DXRATEDIR_DEFAULT='"$(XRATEDIR_DEFAULT)"'
CXXFLAGS += -std=c++17 $(OPTFLAGS) -Wall $(SECTION_CFLAGS)
LDFLAGS  += $(SECTION_LDFLAGS)
LDLIBS   += -lm

# Optional: link against libhmsbeagle for GPU-accelerated pruning (make BEAGLE=1).
ifeq ($(BEAGLE),1)
CPPFLAGS += -DBEAGLE_INCLUDED=1 $(shell pkg-config --cflags hmsbeagle-1.0)
LDLIBS   += $(shell pkg-config --libs hmsbeagle-1.0)
endif

# ---------------------------------------------------------------------------
# Sources

# Library modules, in dependency order (each depends only on those after it).
MODULES  := ecfg scfg hsm irrev tree seq util

# Vendored libraries, built the same way but kept apart from xrate's own code.
# -Ithird_party is what keeps their "newmat/..." and "randlib/..." includes
# resolving from src/.
VENDOR_MODULES := newmat randlib

LIB_SRCS := $(filter-out src/ecfg/xrate.cc,$(foreach m,$(MODULES),$(wildcard src/$(m)/*.cc)))
LIB_OBJS := $(patsubst src/%.cc,$(BUILD)/obj/%.o,$(LIB_SRCS))

VENDOR_SRCS := $(foreach m,$(VENDOR_MODULES),$(wildcard third_party/$(m)/*.cc))
VENDOR_OBJS := $(patsubst third_party/%.cc,$(BUILD)/obj/vendor/%.o,$(VENDOR_SRCS))

# -ffast-math, for those objects only (see FASTMATH_SRCS above).
FASTMATH_OBJS := $(patsubst src/%.cc,$(BUILD)/obj/%.o,$(FASTMATH_SRCS))
$(FASTMATH_OBJS): CXXFLAGS += $(FASTMATH)

# chibi-scheme core
CHIBI_SRCS := $(addprefix $(CHIBI_DIR)/,gc.c sexp.c bignum.c gc_heap.c opcodes.c vm.c eval.c simplify.c)
CHIBI_OBJS := $(patsubst $(CHIBI_DIR)/%.c,$(BUILD)/obj/chibi/%.o,$(CHIBI_SRCS))

# Scheme files compiled into the binary, as NAME=PATH (see tools/embed-scheme.pl)
SCHEME_EMBEDDED := \
  init-7.scm=$(CHIBI_DIR)/lib/init-7.scm \
  xrate-prelude.scm=scheme/xrate-prelude.scm \
  xrate-stdlib.scm=scheme/xrate-stdlib.scm \
  xrate-r7rs.scm=scheme/xrate-r7rs.scm \
  scheme/define-values.scm=$(CHIBI_DIR)/lib/scheme/define-values.scm \
  scheme/extras.scm=$(CHIBI_DIR)/lib/scheme/extras.scm \
  srfi/9.scm=$(CHIBI_DIR)/lib/srfi/9.scm \
  srfi/39/syntax-no-threads.scm=$(CHIBI_DIR)/lib/srfi/39/syntax-no-threads.scm \
  srfi/1.sld=$(CHIBI_DIR)/lib/srfi/1.sld \
  $(foreach f,$(sort $(notdir $(wildcard $(CHIBI_DIR)/lib/srfi/1/*.scm))),srfi/1/$(f)=$(CHIBI_DIR)/lib/srfi/1/$(f))

LIBXRATE := $(BUILD)/libxrate.a

XRATE    := $(BINDIR)/xrate
ifneq ($(filter 1,$(GC_STRESS) $(SANITIZE)),)
XRATE    := $(BUILD)/xrate
endif

# C++ unit tests (tests/unit): one binary per tests/unit/test_*.cc
UNIT_TEST_SRCS := $(wildcard tests/unit/test_*.cc)
UNIT_TESTS := $(patsubst tests/unit/%.cc,$(BUILD)/%,$(UNIT_TEST_SRCS))
NODE     ?= node

# WebAssembly outputs (each .js/.mjs file loads the .wasm file of the same name):
#   xrate.js       command-line program for Node.js, with access to the host's
#                  files: node bin/xrate.js [xrate options] [files]
#   xrate-web.mjs  ES module for browsers (and Node.js), with an in-memory
#                  file system; exports a factory, createXrate()
WASM_NODE := $(BINDIR)/xrate.js
WASM_WEB  := $(BINDIR)/xrate-web.mjs
WASM_LDFLAGS ?= $(WASM_EH) -sALLOW_MEMORY_GROWTH=1 -sSTACK_SIZE=8MB -sEXIT_RUNTIME=1
WASM_NODE_LDFLAGS ?= -sNODERAWFS=1 -sENVIRONMENT=node
WASM_WEB_LDFLAGS  ?= -sMODULARIZE=1 -sEXPORT_ES6=1 -sEXPORT_NAME=createXrate -sINVOKE_RUN=0 \
  -sFORCE_FILESYSTEM=1 -sEXPORTED_RUNTIME_METHODS=callMain,FS -sENVIRONMENT=web,worker,node

# Generated sources. They are committed, so that building xrate doesn't need
# perl; 'make generate' regenerates them, and 'make test' checks that they
# are up to date.
#   logtags.h           every logging tag (CTAG and CLOG statements) with its
#                       description from src/util/logtags.txt, for
#                       'xrate -logtags' and '-logtaginfo'. Generating it
#                       fails if a tag has no description, or a description
#                       names no tag.
#   logTags.ts          the same tags and descriptions as a TypeScript module,
#                       for the JBrowse plugin's log panel
#   scheme_embedded.cc  the Scheme files in SCHEME_EMBEDDED, compiled into
#                       xrate so that it needs no files at run time
LOGTAGS  := src/util/logtags.h
LOGTAGS_TS := jbrowse/packages/plugin-xrate/src/logTags.ts
SCHEME_EMBEDDED_SRC := src/util/scheme_embedded.cc

# ---------------------------------------------------------------------------
# Targets

.PHONY: all wasm wasm-binaries web jbrowse aligner aligner-wasm aligner-test fasttree-wasm grammar-library test test-wasm test-web check-gc gc-stress-binaries check-sanitize generate check-generated doc doc-test clean
.DEFAULT_GOAL := all

all: $(XRATE)

$(XRATE): $(BUILD)/obj/ecfg/xrate.o $(LIBXRATE) | $(BINDIR)
	$(CXX) $(CXXFLAGS) $(LDFLAGS) -o $@ $< $(LIBXRATE) $(LDLIBS)

wasm:
	@command -v em++ >/dev/null || { echo "em++ not found: install the Emscripten SDK (https://emscripten.org) and run 'source emsdk_env.sh'" >&2; exit 1; }
	$(MAKE) WASM=1 wasm-binaries

wasm-binaries: $(WASM_NODE) $(WASM_WEB)

$(WASM_NODE): $(BUILD)/obj/ecfg/xrate.o $(LIBXRATE) | $(BINDIR)
	$(CXX) $(CXXFLAGS) $(LDFLAGS) $(WASM_LDFLAGS) $(WASM_NODE_LDFLAGS) -o $@ $< $(LIBXRATE) $(LDLIBS)

$(WASM_WEB): $(BUILD)/obj/ecfg/xrate.o $(LIBXRATE) | $(BINDIR)
	$(CXX) $(CXXFLAGS) $(LDFLAGS) $(WASM_LDFLAGS) $(WASM_WEB_LDFLAGS) -o $@ $< $(LIBXRATE) $(LDLIBS)

# Tests. TESTS selects some of them (see tests/run-tests.pl), e.g.
#   make test TESTS=scheme
test: $(XRATE) $(UNIT_TESTS) check-generated
	@for t in $(UNIT_TESTS); do echo "$$t"; $$t || exit 1; done
	$(PERL) tests/tools/test-chaindat.pl
	$(PERL) tests/run-tests.pl --xrate $(XRATE) $(TESTS)

test-wasm: wasm
	$(NODE) tests/web/test-runner.mjs $(WASM_WEB)
	$(PERL) tests/run-tests.pl --xrate "$(NODE) $(WASM_NODE)" $(TESTS)

# The web page, as a static site: serve $(WEBDIR) with any web server, e.g.
#   python3 -m http.server -d build/web
# WEB_EXAMPLES lists the example alignments, as NAME=SOURCE.
WEBDIR := build/web
WEB_SRC := $(wildcard web/*.html web/*.css web/*.js web/*.json)
WEB_EXAMPLES := mammals.stk=tests/data/tree.stk codons.stk=tests/data/codon.stk \
  purine.stk=data/xrate/Purine.stock lysine.stk=data/xrate/Lysine.stock \
  sh2.stk=python/XGram/data/pf00017_withtree.stk

# Nextclade's aligner (third_party/nextclade-align/), which supplies alignments to the
# JBrowse plugin and precomputes them off line. Separate from the xrate build:
# it needs a Rust toolchain, and nothing in xrate depends on it.
ALIGNER_DIR  := third_party/nextclade-align
ALIGNER_WASM := $(ALIGNER_DIR)/target/wasm32-unknown-unknown/release/nextclade_align.wasm

aligner:
	@command -v cargo >/dev/null || { echo "cargo not found: install Rust (https://rustup.rs)" >&2; exit 1; }
	cd $(ALIGNER_DIR) && cargo build --release

aligner-test:
	@command -v cargo >/dev/null || { echo "cargo not found: install Rust (https://rustup.rs)" >&2; exit 1; }
	cd $(ALIGNER_DIR) && cargo test --release

# grammars/library.json: the grammars the JBrowse plugin offers for training,
# decided by running xrate over grammars/. Regenerate it when a grammar is
# added, removed or changed; the file is committed, so a plugin build does not
# need xrate.
grammar-library: $(XRATE)
	$(PYTHON) tests/tools/grammar-library.py

# The WebAssembly build and its JavaScript bindings, in $(ALIGNER_DIR)/pkg/,
# which 'pnpm copy-xrate' copies into the plugin. wasm-bindgen's version has
# to match the wasm-bindgen crate's, so install it with
#   cargo install wasm-bindgen-cli --version 0.2.106 --locked
# FastTree, for the topology of a tree with many sequences; xrate then fits
# the branch lengths under the analysis's own model. It is GPL-2.0-or-later
# and xrate is dual-licensed, so this is deliberately not part of 'all' or
# 'wasm' and nothing depends on it: see third_party/fasttree/README.md.
FASTTREE_SRC  := third_party/fasttree/FastTree.c
FASTTREE_WASM := $(BINDIR)/fasttree-web.mjs
FASTTREE_LDFLAGS ?= -sMODULARIZE=1 -sEXPORT_ES6=1 -sEXPORT_NAME=createFastTree -sINVOKE_RUN=0 \
  -sFORCE_FILESYSTEM=1 -sEXPORTED_RUNTIME_METHODS=callMain,FS -sENVIRONMENT=web,worker,node \
  -sALLOW_MEMORY_GROWTH=1 -sEXIT_RUNTIME=1

fasttree-wasm: | $(BINDIR)
	@command -v emcc >/dev/null || { echo "emcc not found: install the Emscripten SDK (https://emscripten.org) and run 'source emsdk_env.sh'" >&2; exit 1; }
	emcc -O2 -DNO_SSE $(FASTTREE_LDFLAGS) -o $(FASTTREE_WASM) $(FASTTREE_SRC) -lm

aligner-wasm:
	@command -v cargo >/dev/null || { echo "cargo not found: install Rust (https://rustup.rs)" >&2; exit 1; }
	@command -v wasm-bindgen >/dev/null || { echo "wasm-bindgen not found: cargo install wasm-bindgen-cli --version 0.2.106 --locked" >&2; exit 1; }
	cd $(ALIGNER_DIR) && cargo build --release --features wasm --target wasm32-unknown-unknown --lib
	cd $(ALIGNER_DIR) && wasm-bindgen --target web --out-dir pkg --out-name nextclade-align \
	  target/wasm32-unknown-unknown/release/nextclade_align.wasm

web: wasm
	rm -rf $(WEBDIR)
	mkdir -p $(WEBDIR)/examples
	cp $(WEB_SRC) $(WASM_WEB) $(WASM_WEB:.mjs=.wasm) $(WEBDIR)/
	cp -R grammars $(WEBDIR)/grammars
	$(foreach e,$(WEB_EXAMPLES),cp $(lastword $(subst =, ,$(e))) $(WEBDIR)/examples/$(firstword $(subst =, ,$(e))) &&) true
	grep -v '^#=GF NH' tests/data/tree.stk > $(WEBDIR)/examples/no-tree.stk
	@echo "Built $(WEBDIR). To try it: python3 -m http.server -d $(WEBDIR)"

jbrowse: wasm
	cd jbrowse && pnpm install && pnpm build

test-web: web
	$(NODE) tests/web/test-bubbles.mjs
	$(NODE) tests/web/test-site.mjs $(WEBDIR)
	$(NODE) tests/web/test-browser.mjs $(WEBDIR)

# The LaTeX documentation. 'make doc' typesets it, which needs a LaTeX
# toolchain that nothing else in the build does, so it is a prerequisite of
# nothing. 'make doc-test' checks the source without typesetting it -- it needs
# only Python -- and is likewise kept out of 'make test', so that a document
# that loads a package the checker does not know about cannot fail the
# program's own test suite.
DOC_TEX := doc/EM-theory.tex

doc: $(DOC_TEX)
	@command -v pdflatex >/dev/null || { echo "pdflatex not found: install a LaTeX distribution (e.g. 'apt-get install texlive-latex-recommended') to build $(DOC_TEX)" >&2; exit 1; }
	@mkdir -p build/doc
	cd build/doc && pdflatex -interaction=nonstopmode -halt-on-error ../../$(DOC_TEX)
	cd build/doc && pdflatex -interaction=nonstopmode -halt-on-error ../../$(DOC_TEX)
	@echo "Built build/doc/$(notdir $(DOC_TEX:.tex=.pdf))"

doc-test:
	$(PYTHON) tests/tools/check-latex.py $(DOC_TEX)

# The GC stress test builds chibi-scheme with tools/chibi-gc-stress.patch
# (into build/gcstress), then runs the unit tests and the Scheme tests with a
# garbage collection forced on every allocation. This finds Scheme objects
# that C++ code has failed to protect from the collector (see Scheme_root in
# src/util/scheme.h).
check-gc:
	$(MAKE) GC_STRESS=1 gc-stress-binaries
	XRATE_GC_STRESS=1 build/gcstress/test_scheme
	XRATE_GC_STRESS=1 $(PERL) tests/run-tests.pl --xrate build/gcstress/xrate scheme/

gc-stress-binaries: $(XRATE) $(UNIT_TESTS)

# Runs all the tests on the sanitizer build (build/sanitize), which stops
# xrate with a report if it finds a memory error or undefined behaviour.
# The instrumentation changes rounding, so a test whose result is sensitive
# to it can fail: regression/nj-branch-lengths (whose distances tie exactly,
# so that rounding decides the tree).
check-sanitize:
	$(MAKE) SANITIZE=1 test

$(BUILD)/test_%: $(BUILD)/obj/tests/test_%.o $(LIBXRATE)
	$(CXX) $(CXXFLAGS) $(LDFLAGS) -o $@ $< $(LIBXRATE) $(LDLIBS)

$(BUILD)/obj/tests/%.o: tests/unit/%.cc
	@mkdir -p $(dir $@)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -MMD -MP -c -o $@ $<

ifeq ($(GC_STRESS),1)
$(BUILD)/chibi-src/gc.c: $(CHIBI_DIR)/gc.c tools/chibi-gc-stress.patch
	@mkdir -p $(dir $@)
	cp $(CHIBI_DIR)/gc.c $@
	patch $@ < tools/chibi-gc-stress.patch

$(BUILD)/obj/chibi/gc.o: $(BUILD)/chibi-src/gc.c
	@mkdir -p $(dir $@)
	$(CC) $(CHIBI_CPPFLAGS) $(CHIBI_CFLAGS) -I$(CHIBI_DIR) -MMD -MP -c -o $@ $<
endif

$(LIBXRATE): $(LIB_OBJS) $(VENDOR_OBJS) $(CHIBI_OBJS)
	rm -f $@
	$(AR) rcs $@ $^

$(BUILD)/obj/%.o: src/%.cc
	@mkdir -p $(dir $@)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -MMD -MP -c -o $@ $<

$(BUILD)/obj/vendor/%.o: third_party/%.cc
	@mkdir -p $(dir $@)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -MMD -MP -c -o $@ $<

$(BUILD)/obj/chibi/%.o: $(CHIBI_DIR)/%.c
	@mkdir -p $(dir $@)
	$(CC) $(CHIBI_CPPFLAGS) $(CHIBI_CFLAGS) -MMD -MP -c -o $@ $<

# The generated sources (see LOGTAGS and SCHEME_EMBEDDED_SRC above)
generate:
	$(PERL) tools/make-logtags.pl src third_party > $(LOGTAGS).tmp && mv $(LOGTAGS).tmp $(LOGTAGS)
	$(PERL) tools/make-logtags.pl --ts src third_party > $(LOGTAGS_TS).tmp && mv $(LOGTAGS_TS).tmp $(LOGTAGS_TS)
	$(PERL) tools/embed-scheme.pl $(SCHEME_EMBEDDED) > $(SCHEME_EMBEDDED_SRC).tmp && mv $(SCHEME_EMBEDDED_SRC).tmp $(SCHEME_EMBEDDED_SRC)

check-generated:
	@mkdir -p build/generated
	@$(PERL) tools/make-logtags.pl src third_party > build/generated/logtags.h
	@$(PERL) tools/make-logtags.pl --ts src third_party > build/generated/logTags.ts
	@$(PERL) tools/embed-scheme.pl $(SCHEME_EMBEDDED) > build/generated/scheme_embedded.cc
	@status=0; \
	for f in $(LOGTAGS) $(LOGTAGS_TS) $(SCHEME_EMBEDDED_SRC); do \
	  cmp -s build/generated/$$(basename $$f) $$f || { echo "$$f is out of date: run 'make generate' and commit the result" >&2; status=1; }; \
	done; exit $$status

$(BINDIR):
	mkdir -p $@

clean:
	rm -rf build $(XRATE) $(WASM_NODE) $(WASM_NODE:.js=.wasm) $(WASM_WEB) $(WASM_WEB:.mjs=.wasm) $(FASTTREE_WASM) $(FASTTREE_WASM:.mjs=.wasm)

-include $(LIB_OBJS:.o=.d) $(CHIBI_OBJS:.o=.d) $(BUILD)/obj/ecfg/xrate.d \
         $(patsubst tests/unit/%.cc,$(BUILD)/obj/tests/%.d,$(UNIT_TEST_SRCS))
