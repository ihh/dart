# The macro layer and embedded Scheme

A grammar file can be computed as well as written. Two systems do this: the
macro layer (`&define`, `&foreach...`, `&cat` and the rest, described in
[macros.md](macros.md)) and embedded Scheme (`&scheme` blocks, described in
[XrateScheme.md](XrateScheme.md)). They run in one pipeline, documented under
[order of expansion](macros.md#order-of-expansion). This note describes where
the two meet, which is where the behaviour of each is least obvious from its
own documentation.

The surface is small. Of the 70 grammars in `grammars/`, 28 use a macro and 5
use Scheme: `analyses/dnds-m0.eg`, `analyses/dnds-classes.eg`,
`autodiscgamma.eg`, `ny_phylohmm.eg` and `nielsen-yang.eg`. The last is the
extreme case, a file whose entire content, alphabet included, is the value of
one top-level block that loads the standard library and calls
`(xrate-NY-grammar)`.

## Names are shared

Macros are expanded inside Scheme code before the Scheme runs, and the
substitution is by name: it reaches into quoted data, binding forms and string
literals alike. That is load-bearing. `autodiscgamma.eg` and `ny_phylohmm.eg`
both depend on it, reaching a loop variable from inside Scheme:

```scheme
(&foreach-integer CLASS (1 CLASSES)
  ... (rate ((&scheme (list-ref RATES (&- CLASS 1))) * (&. p DEST))) ...)
```

The cost is that the two systems share one namespace, and a Scheme block is
correct in isolation and wrong only in the presence of a `&define` or a loop
variable elsewhere in the file:

```scheme
(&define kappa 2)
(&scheme-discard (define kappa 5))
```

expands to `(define 2 5)`. Two things address this. `xrate` compares what the
Scheme blocks bind before and after expansion, and reports a name that appears
only afterwards, naming the macro that put it there; where the macro's value
is itself a symbol the Scheme binds the wrong name silently, and the warning is
the only sign. And [`&literal`](macros.md#suppressing-expansion) keeps
expansion out of a subform, so a block can protect its own bindings:

```scheme
(&scheme-discard (&literal (define kappa 5)) ...)
```

## The alphabet is read at one of two points

A literal `alphabet` form is parsed before expansion, so its tokens are
available to `&TOKENS` and `&foreach-token` throughout. An alphabet produced by
macros or Scheme is parsed after expansion, and the two token macros are
expanded in a pass of their own at that point, so a grammar whose alphabet is a
Scheme value can still be written with them.

A function over the token count waits for that pass rather than reading the
macro's name as a number, so `(&div 1 &TOKENS)` gives the same value whichever
kind of alphabet the file has, and a `&define` can carry one since it holds the
text. An iteration cannot: it would have to run before the count is known, and
nothing runs an iteration a second time, so it is an error that says so rather
than a count of zero. The late pass is a full expansion pass rather than one
restricted to the two macros, so `&literal` contents are held back from it as
well, and the form is dropped once no pass is left.

## A surviving macro is reported

Every atom beginning with `&` is a macro or a mistake. Expansion leaves one it
does not recognize alone, and leaves one it does recognize alone when the data
it reports are missing — there is no alignment, or no tree. Either way the atom
would reach the parser and surface as a syntax complaint about whatever form
contains it, naming a line that is usually correct. `xrate` scans the expanded
tree instead and names the atom, distinguishing a misspelling from a macro that
survived with its name intact, which is what a macro returned by Scheme does:
Scheme output is not expanded, so a `&TOKENS` the interpreter produces stays as
it is. What a `&literal` holds is not reported, since the grammar asked to keep
it.

## Values cross into the grammar as text

A Scheme value becomes grammar by being written as text and read back by the
S-expression parser (`Scheme_interpreter::to_sexpr`). Numbers, symbols, strings
and lists survive this unchanged. A vector is written as a list, since the
grammar has no vector syntax. A boolean or a character is refused where the
value is produced and named there, rather than reaching the grammar as `#t` or
`#\a`, which no keyword accepts.

## Deliberate limits

Scheme output is **not** macro-expanded. Expanding it would make the pipeline
re-entrant, and a grammar that generates `&foreach` from Scheme would then
depend on how many passes ran. Generating the expanded form in Scheme is the
clearer instruction.

Scheme blocks are not allowed inside a literal `alphabet` form. The alphabet
must be known before the macros that depend on it run, which is the same
staging constraint that puts the token macros for a generated alphabet in a
pass of their own.

## Related

[macros.md](macros.md#known-issues) lists defects in the macro layer itself.
They are limitations of what the macros accept rather than faults that take the
program down, and each names the line it lives at.
