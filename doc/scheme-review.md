# Review: the embedded Scheme and macro layer

A grammar file can be computed as well as written. Two systems do this: the
macro layer (`&define`, `&foreach...`, `&cat` and the rest, described in
[macros.md](macros.md)) and embedded Scheme (`&scheme` blocks, described in
[XrateScheme.md](XrateScheme.md)). They run in one pipeline, documented under
[order of expansion](macros.md#order-of-expansion), and the questions this
review asks are where they meet badly and what could change without breaking
the grammars that exist.

The surface a change has to respect is small. Of the 70 grammars in
`grammars/`, 28 use a macro and 5 use Scheme:
`analyses/dnds-m0.eg`, `analyses/dnds-classes.eg`, `autodiscgamma.eg`,
`ny_phylohmm.eg` and `nielsen-yang.eg`. The last is the extreme case, a file
whose entire content, alphabet included, is the value of one top-level block
that loads the standard library and calls `(xrate-NY-grammar)`.

Each finding below stands alone; none depends on another being taken.

## 1. Macro names and Scheme variables share one namespace

Macros are expanded inside Scheme code before the Scheme runs, and the
substitution is textual, reaching into quoted data and binding forms alike.
A name used by both systems therefore collides:

```scheme
(&define kappa 2)
(&scheme-discard (define kappa 5))
```

expands to `(define 2 5)`, and the run stops with `Scheme error while
evaluating (define 2 5): can't define a non-symbol`. The message is accurate
but names neither the macro that did it nor the grammar line it came from, so
the cause has to be guessed.

This is the most likely thing to bite someone, because it is invisible at the
point of use: a Scheme block is correct in isolation and wrong only in the
presence of a `&define` or a loop variable elsewhere in the file. The
documentation warns against it, which is the right stopgap but puts the whole
burden on the reader.

The expansion itself is load-bearing and should stay. `autodiscgamma.eg` and
`ny_phylohmm.eg` both depend on it, reaching a loop variable from inside
Scheme:

```scheme
(&foreach-integer CLASS (1 CLASSES)
  ... (rate ((&scheme (list-ref RATES (&- CLASS 1))) * (&. p DEST))) ...)
```

Two changes would help without removing it.

- **Report the collision.** When a substitution would replace a symbol that
  Scheme is about to bind — the name in a `define`, or a parameter of a
  `lambda` or `let` — say so, naming the macro and the value. This is a
  warning at expansion time, costs one check per substitution inside a Scheme
  block, and cannot change the meaning of any grammar that works today.
- **Offer an escape.** A marker that suppresses expansion for one subform
  would let a Scheme block protect its own bindings. It is additive, so
  nothing existing changes, and it gives the documentation something better to
  say than "don't do that".

## 2. A Scheme-generated alphabet is invisible to the token macros

The alphabet is read at one of two points. A literal `alphabet` form is parsed
early, before expansion, and its tokens become `&TOKENS` and `&foreach-token`.
An alphabet produced by macros or Scheme is parsed late, after expansion, so
those two macros were never registered and are left in the output untouched.

The failure is not reported as one. This grammar, whose alphabet is a Scheme
value:

```scheme
(&scheme '(alphabet (name DNA) (token (a c g t)) ...))
(grammar ... (&foreach-token TOK (initial (state (TOK)) (prob 0.25))) ...)
```

produces `Syntax warning: the following does not look like a TerminalList:
(&foreach-token TOK ...)` and then an error about an unrelated transform rule.
Neither mentions the alphabet, and the second points at a line that is
correct.

Two options, and the cheaper one is worth taking even if the other is not.

- **Say what happened.** After expansion, an unexpanded `&foreach-token` or
  `&TOKENS` means exactly this situation. Reporting it in those terms costs a
  scan of the expanded tree and replaces two misleading messages with one
  true one.
- **Make it work.** Once Scheme has run and an `alphabet` form exists, the
  tokens are known, and a second expansion pass restricted to just these two
  macros would let a generated alphabet drive them. Restricting the pass is
  what makes it safe: those macros are untouched in this case precisely
  because they were unregistered, so no grammar that works today has anything
  for the pass to find. This is the change that would let a
  `nielsen-yang.eg`-style grammar use the macro layer at all.

## 3. A misspelt macro is not an error

An atom beginning with `&` that names no macro is passed through unchanged,
and surfaces as a syntax complaint about whatever form contains it. Since
every such atom is either a macro or a mistake, a scan of the expanded tree
for surviving `&` atoms would name the mistake directly. Grammars that work
today contain none, so the scan changes nothing for them.

## 4. Values cross into the grammar as text

A Scheme value becomes grammar by being written as text and read back by the
S-expression parser (`Scheme_interpreter::to_sexpr`). Numbers, symbols,
strings and lists survive this, which covers what grammars need. Three types
survive the writing but not the reading: a vector is written `#(1 2)`, which
the reader takes as the symbol `#` followed by a list; booleans and characters
arrive as `#t` and `#\a`, which no grammar keyword accepts.

Converting vectors to lists on the way out would remove the sharpest edge,
since `#(1 2)` currently fails far from its cause. Rejecting a boolean or a
character where the value is produced, naming it, would be clearer than the
grammar-level message that follows. Both are additive.

## What should not change

The asymmetry whereby Scheme output is **not** macro-expanded is worth
keeping. Expanding it would make the pipeline re-entrant, and a grammar that
generates `&foreach` from Scheme would then depend on how many passes ran.
Generating the expanded form in Scheme is the clearer instruction.

Allowing Scheme blocks inside a literal `alphabet` form would reintroduce the
staging problem in finding 2 from the other side, since the alphabet must be
known before the macros that depend on it run.

## Related

[macros.md](macros.md#known-issues) lists defects in the macro layer itself.
They are limitations of what the macros accept rather than faults that take
the program down, and each names the line it lives at.
