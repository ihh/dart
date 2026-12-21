# Builds xrate-emitjob, which writes emission jobs and xrate's reference
# emission log-likelihoods (see ../README.md). Build xrate first ('make' at
# the top of the repository; 'make wasm' for WASM=1).
#
#   make            build ../../build/release/xrate-emitjob
#   make WASM=1     build ../../build/wasm/xrate-emitjob.js (Node.js)

TOP      := ../..
ifeq ($(WASM),1)
VARIANT  := wasm
CXX      := em++
OPTFLAGS ?= -O3 -ffast-math -fno-finite-math-only -fwasm-exceptions
LDEXTRA  ?= -fwasm-exceptions -sALLOW_MEMORY_GROWTH=1 -sSTACK_SIZE=8MB -sEXIT_RUNTIME=1 -sNODERAWFS=1 -sENVIRONMENT=node
EXE      := $(TOP)/build/wasm/xrate-emitjob.js
else
VARIANT  := release
CXX      ?= g++
OPTFLAGS ?= -O3 -ffast-math -fno-finite-math-only
EXE      := $(TOP)/build/release/xrate-emitjob
endif

CPPFLAGS += -I$(TOP)/src -I$(TOP)/third_party/chibi-scheme/include \
            -DSEXP_USE_DL=0 -DSEXP_USE_MODULES=0 -DSEXP_USE_GREEN_THREADS=0
CXXFLAGS += -std=c++17 $(OPTFLAGS) -Wall
LIBXRATE := $(TOP)/build/$(VARIANT)/libxrate.a

$(EXE): xrate-emitjob.cc $(LIBXRATE)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(LDEXTRA) -o $@ $< $(LIBXRATE) -lm

$(LIBXRATE):
	$(MAKE) -C $(TOP) $(if $(filter 1,$(WASM)),WASM=1,) build/$(VARIANT)/libxrate.a

.PHONY: clean
clean:
	rm -f $(EXE) $(EXE:.js=.wasm)
