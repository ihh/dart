# chibi-scheme (vendored)

This directory holds the subset of [chibi-scheme](https://github.com/ashinn/chibi-scheme)
that xrate embeds as its Scheme interpreter.

- Upstream version: 0.12 (tag `0.12`, commit `08e23be118e7de8cf29d606bc4793371c0ace680`)
- License: BSD-style, see `COPYING` (authors in `AUTHORS`)

## What is included

| Path | Purpose |
| --- | --- |
| `*.c`, `include/chibi/*.h`, `opt/*` | The interpreter core (reader, GC, compiler, VM), unmodified apart from the patches below |
| `include/chibi/install.h` | Hand-written; replaces the file upstream generates at build time |
| `lib/init-7.scm` | The R7RS-small core environment. Compiled into the xrate binary |
| `lib/scheme/define-values.scm`, `lib/scheme/extras.scm`, `lib/srfi/9.scm`, `lib/srfi/39/syntax-no-threads.scm` | Most of the rest of R7RS `(scheme base)`: the Scheme sources of chibi's `(scheme base)`, `(srfi 9)` (records) and `(srfi 39)` (parameters) libraries. Compiled into the binary and loaded at startup, after `init-7.scm`; the C parts of those libraries, and the remaining definitions, are in xrate's `src/util/scheme.cc` and `scheme/xrate-r7rs.scm` |
| `lib/srfi/1.sld`, `lib/srfi/1/*.scm` | SRFI-1 list library. Compiled into the binary and loaded on demand by `(use-modules (srfi srfi-1))` or `(import (srfi 1))` |

Everything else in the upstream distribution (the module system, the standard
library modules, the `chibi-scheme` executable, the FFI generator, the tests)
is left out. xrate's Makefile builds the core with `SEXP_USE_DL=0`,
`SEXP_USE_MODULES=0` and `SEXP_USE_GREEN_THREADS=0`, so the interpreter never
touches the filesystem on its own, and the same build works natively and
under WebAssembly.

## Local patches

The files in `patches/` have been applied to the sources here. Each fixes a
bug that also exists upstream.

| Patch | Fix |
| --- | --- |
| `0001-root-child-context-in-generate_lambda.patch` | A garbage-collection race in the bytecode compiler that could crash the interpreter |
| `0002-clear-stack-slot-in-sexp_raise.patch` | A stale VM stack slot that the garbage collector could follow when a primitive such as `car` raised an error |

## Updating

Copy the same files from a newer upstream release and update the version and
commit above. Re-apply the patches in `patches/` that upstream has not yet
fixed (`patch -p1 < patches/NAME.patch` from this directory). Then run
`make test` and `make check-gc`.
