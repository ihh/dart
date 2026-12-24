# Macros

`xrate` expands macros in a grammar file before it parses the grammar. Macros let one short file describe a large grammar: they include other files, define constants, repeat a template for every alphabet token, tree node or alignment column, and do simple arithmetic and logic. Macro names start with `&`; most macros are lists such as `(&include FILE)`, and the special constants are atoms such as `&COLUMNS`. Expansion is a one-off rewriting of the S-expression; a grammar saved with `-x` or `-t` contains the expanded result, not the macros.

This page covers the macro preprocessor. The grammar language itself is described in [grammar format](grammar-format.md), and embedded Scheme code in [Scheme in grammars](XrateScheme.md).

## Contents

- [Order of expansion](#order-of-expansion)
- [Including files](#including-files)
- [Printing warnings](#printing-warnings)
- [Definitions](#definitions)
- [Iterations](#iterations)
- [Functions](#functions)
- [Special constants](#special-constants)
- [Suppressing expansion](#suppressing-expansion)
- [Scheme blocks](#scheme-blocks)
- [Macro debugging](#macro-debugging)
- [Known issues](#known-issues)

## Order of expansion

`xrate` reads the alignment files first, then the grammar file. The grammar file goes through these stages, in this order (`init_grammars` and `expand_macros` in `src/ecfg/ecfgsexpr.cc`):

1. **Includes.** Each `&include` form is replaced by the contents of the files it names.
2. **Literal alphabet.** If the file now contains a top-level `alphabet` form, it is parsed. Macros inside it are not expanded. Its tokens provide `&TOKENS` and `&foreach-token`.
   The contents of each [`&literal`](#suppressing-expansion) are taken out of the tree here and put back after stage 4, so stages 3 and 4 never see them.
3. **Definitions, iterations and substitution.** One top-down, left-to-right pass processes `&define`, `&warn` and all `&foreach...` forms, and replaces defined names, loop variables and the [special constants](#special-constants) with their values.
4. **Functions.** One bottom-up pass (innermost first) evaluates `&cat`, `&sum`, `&if` and the other [functions](#functions).
5. **Scheme blocks.** Each `&scheme` and `&scheme-discard` block is evaluated, depth first and left to right, and its value is spliced into the S-expression.
6. **Generated alphabet.** If there was no literal alphabet in stage 2, the `alphabet` form is parsed now, so it may be produced by macros or Scheme. `&TOKENS` and `&foreach-token` are then expanded over the whole file, since this is the first point at which the tokens are known, and the functions are evaluated as in stage 4 — both those that expanding the token macros exposes, and those that stage 4 left alone because an argument was still one of them. Stages 3 and 4 having run already, this pass finds nothing else to do, except in a [`&literal`](#suppressing-expansion), whose contents it is held back from in the same way.
7. **Grammars.** Each `grammar` form is syntax-checked and parsed.

Some consequences of this order:

- Functions run after iterations, so a function can use a loop variable: `(&foreach-integer I (1 3) (&cat p I))` expands to `p1 p2 p3`.
- `&if` is a function, so it runs after every `&define`, `&warn` and `&foreach` in both of its branches has already been processed. It cannot stop a loop from being expanded or a warning from being printed. Its branches are single S-expressions and are not spliced: `(&if 1 ((&foreach I (1 2) I)) z)` gives `(1 2)`, and `(&if 1 (&foreach I (1 2) I) z)` is an error, because the loop has turned the `&if` into `(&if 1 1 2 z)`.
- Three places get early function evaluation, during stage 3: the list of a `&foreach`, the two bounds of a `&foreach-integer`, and the text of a `&warn`.
- Macros are expanded inside Scheme code before the Scheme runs: `(&scheme '(&cat a b))` gives `ab`. Values returned by Scheme are not macro-expanded.
- `&TOKENS` and `&foreach-token` work with an alphabet from either source. With a generated one they are expanded in stage 6, and a function over one of them waits for that pass rather than reading the macro's name as a number, so `(&div 1 &TOKENS)` gives the same value whichever kind of alphabet the file has. A `&define` can carry one too, since it holds the text rather than a value.
- An iteration cannot be driven by the token count of a generated alphabet. `(&foreach-integer I (1 &TOKENS) ...)` would have to run in stage 3, before the count is known, and nothing runs an iteration a second time, so it is an error that says as much. `&foreach-token` itself does run against a generated alphabet, and is usually what was wanted.
- A name starting with `&` that is not a known macro is left unchanged, and so is a macro that Scheme returned, since what Scheme produces is not expanded. Either way `xrate` says which name it was once expansion is over, rather than leaving stage 7 to complain about whatever form contains it.

## Including files

```scheme
(&include grammars/dna_alphabet.eg)
```

`&include` replaces itself with the S-expressions in the named file, like `#include` in C. It takes one or more file names. Each name is expanded as a shell glob: `*`, `?` and `[...]` match file names (sorted alphabetically), and on most systems `~` and brace patterns such as `grammars/{jukescantor,kimura2}.eg` also work. Tilde and brace expansion are GNU extensions and are not available in the [WebAssembly](WebAssembly.md) build. A pattern that matches nothing is an error (`SExpr_file: input file '...' not found`).

Relative file names are resolved against the current working directory of the `xrate` process, not against the directory of the grammar file. The example above works when `xrate` runs in the top-level directory of the repository.

Includes are expanded before anything else, so `&define` cannot supply a file name. The alphabet files [grammars/dna_alphabet.eg](../grammars/dna_alphabet.eg), [grammars/rna_alphabet.eg](../grammars/rna_alphabet.eg) and [grammars/protein_alphabet.eg](../grammars/protein_alphabet.eg) are intended for inclusion.

An included file may itself contain `&include` forms inside lists, but an `&include` at the top level of an included file is not expanded (see [known issues](#known-issues)).

## Printing warnings

```scheme
(&foreach-integer COLUMN (1 3)
  (&warn Generating column COLUMN of &COLUMNS ...))
```

`&warn` prints its arguments, separated by spaces, to standard error, and is then removed. Macros and functions in the arguments are expanded first; the arguments must then all be atoms. With a 46-column alignment the example prints:

```text
Generating column 1 of 46 ...
Generating column 2 of 46 ...
Generating column 3 of 46 ...
```

[grammars/site_specific.eg](../grammars/site_specific.eg) uses `&warn` to report progress while it generates one state per alignment column.

## Definitions

```scheme
(&define X yellow)
(curious X)
(mellow X)
```

expands to

```scheme
(curious yellow)
(mellow yellow)
```

`(&define NAME VALUE)` makes the preprocessor replace every atom equal to `NAME` with `VALUE`, and is then removed. Both `NAME` and `VALUE` must be atoms; `(&define X (bright yellow))` is an error. Replacement is by whole atom, including quoted atoms: `"X"` becomes `"yellow"`, but `p_X` is unchanged. To build a name from parts, use `&cat`: `(&cat p_ X)` gives `p_yellow`.

A definition is not scoped. It takes effect when the preprocessor reaches it and stays in force for the rest of the pass, which has these effects:

- A top-level `&define` applies to the whole file, including forms before it. Top-level definitions are the safest kind.
- A `&define` nested inside a list applies only to the parts of the file the preprocessor has not yet entered. For example, `(test (a (b Y)) (c (&define Y blue)) (d Y))` expands to `(test (a (b Y)) (c) (d blue))`.
- A name cannot usefully be redefined. The second `&define` of a name is itself rewritten by the first, so `(&define X 1) (&define X 2) (test X 1)` gives `(test 2 2)`.
- Definitions also apply inside Scheme blocks, so a defined name should not be reused as a Scheme variable. A quoted symbol such as `'X` is read as the single atom `'X`, so it is not replaced: to use a defined name as a Scheme symbol, write `(quote X)`.

`&define` is static substitution only. For anything that needs computation, use [functions](#functions) or a [Scheme block](#scheme-blocks).

## Iterations

Each iteration macro inserts copies of a template, once for every value in a list, with a variable replaced by that value. The copies replace the macro in the enclosing list; they are spliced, not wrapped in a new list. The template may have several elements.

| Macro | Values iterated over |
| --- | --- |
| `(&foreach VAR (V1 V2 ...) TEMPLATE...)` | the listed atoms |
| `(&foreach-integer VAR (MIN MAX) TEMPLATE...)` | the integers from `MIN` to `MAX` inclusive |
| `(&foreach-token VAR TEMPLATE...)` | the alphabet tokens |
| `(&foreach-node VAR TEMPLATE...)` | the named tree nodes |
| `(&foreach-branch VAR TEMPLATE...)` | the named tree nodes other than the root |
| `(&foreach-leaf VAR TEMPLATE...)` | the named leaf nodes |
| `(&foreach-ancestor VAR TEMPLATE...)` | the named internal nodes |

`VAR` must be an atom. Substitution follows the same rules as `&define`: whole atoms only, anywhere in the template. Uppercase variable names avoid accidental matches with grammar keywords.

### foreach

```scheme
(&foreach VAR (1 2 3) (VAR + 1))
(&foreach VAR (1 2 3) VAR *)
```

expand to

```scheme
(1 + 1) (2 + 1) (3 + 1)
1 * 2 * 3 *
```

The list elements must be atoms once macros and functions in the list have been expanded; `((&cat a b) c)` is a valid list. An empty list produces nothing.

### foreach-integer

```scheme
(&foreach-integer VAR (1 3) VAR *)
```

expands to `1 * 2 * 3 *`. If `MIN` is greater than `MAX`, nothing is produced. Each bound must be an atom before expansion: a number, a defined name, or a special constant such as `&COLUMNS` is accepted, but a function call such as `(&sum 1 2)` is rejected with `Bad format for integer range iteration`.

### foreach-token

```scheme
(&foreach-token TOK (initial (state (TOK)) (prob 0.25)))
```

expands, with the DNA alphabet, to

```scheme
(initial (state (a)) (prob 0.25))
(initial (state (c)) (prob 0.25))
(initial (state (g)) (prob 0.25))
(initial (state (t)) (prob 0.25))
```

The tokens are those of the alphabet's `token` list, in order, as written there (degenerate characters, wildcards and gaps are not included). `&foreach-token` needs a literal alphabet (see [order of expansion](#order-of-expansion)).

### Tree iterations

`&foreach-node`, `&foreach-branch`, `&foreach-leaf` and `&foreach-ancestor` iterate over the names of nodes in the tree of the first alignment (its `#=GF NH` line), in the order the tree stores them. Unnamed nodes are skipped. With the tree of [tests/data/tree.stk](../tests/data/tree.stk),

```text
#=GF NH ((human:0.1,chimp:0.12)hc:0.05,(mouse:0.3,rat:0.28)mr:0.07)root;
```

the macros produce:

| Macro | Values |
| --- | --- |
| `&foreach-node` | `root hc human chimp mr mouse rat` |
| `&foreach-branch` | `hc human chimp mr mouse rat` |
| `&foreach-leaf` | `human chimp mouse rat` |
| `&foreach-ancestor` | `root hc mr` |

These macros make a grammar depend on its input data. See [tree-dependent macros](#tree-dependent-macros) for what happens when the alignment has no tree. [grammars/ancestral_gc.eg](../grammars/ancestral_gc.eg) uses `&foreach-branch` to give every branch its own substitution model.

### Nested iterations

Loops can be nested; use a different variable for each level.

```scheme
(&foreach I (a b) (&foreach J (1 2) (&cat I J)))
```

expands to `a1 a2 b1 b2`. A common pattern generates all off-diagonal rate-matrix entries:

```scheme
(&foreach-token A
  (&foreach-token B
    (&if (&eq A B)
      ()
      (mutate (from (A)) (to (B)) (rate 0.3)))))
```

Because `&if` returns exactly one S-expression, the diagonal case leaves an empty list `()` in the chain. The parser ignores it, with a harmless `Syntax warning: the following does not look like a TerminalList: ()`. To produce several forms conditionally, use one `&if` per form.

## Functions

Functions are evaluated innermost first, so their arguments may be other function calls. Except for `&eq`, `&neq` and the branches of `&if`, each argument must be an atom after expansion.

| Function | Value |
| --- | --- |
| `(&cat A ...)` | the arguments concatenated into one atom |
| `(&sum A ...)` | the sum of the arguments |
| `(&mul A ...)` | the product of the arguments |
| `(&sub A B)` | `A - B` |
| `(&div A B)` | `A / B` |
| `(&mod A B)` | the remainder of `A / B`, after truncating both to integers; a zero `B` is an error |
| `(&int A)` | `A` truncated towards zero |
| `(&chr N)` | the character with ASCII code `N` |
| `(&ord C)` | the ASCII code of the first character of `C` |
| `(&eq X Y)` | `1` if the S-expressions `X` and `Y` are identical, else `0` |
| `(&neq X Y)` | `1` if `X` and `Y` differ, else `0` |
| `(&gt A B)`, `(&lt A B)`, `(&geq A B)`, `(&leq A B)` | `1` if `A > B`, `A < B`, `A >= B`, `A <= B`, else `0` |
| `(&and A ...)` | `1` if every argument is true, else `0` (`1` with no arguments) |
| `(&or A ...)` | `1` if any argument is true, else `0` (`0` with no arguments) |
| `(&not A)` | `1` if `A` is false, else `0` |
| `(&if C X Y)` | `X` if `C` is true, else `Y` |

Details:

- Arithmetic is in floating point. Results are written with up to six significant digits: `(&sum 1 10 -5)` gives `6`, `(&div 1 3)` gives `0.333333`, and `(&mul 123456789 1)` gives `1.23457e+08`. Division by zero gives `inf`.
- An atom that is not a number counts as 0: `(&sum abc 2)` gives `2`.
- A value is true if its integer part is nonzero, so `0.5` is false. `C` in `&if` must be an atom.
- `&eq` and `&neq` compare text and structure, not numeric value: `(&eq (a b) (a b))` is `1`, and `(&eq 1 1.0)` is `0`.
- The branches of `&if` can be atoms or lists. The chosen branch replaces the `&if` form as it is; `(&if 0 x ())` gives `()`.

More examples, as expanded by `xrate`:

| Expression | Value |
| --- | --- |
| `(&cat a b c)` | `abc` |
| `(&mul 2 3 5)` | `30` |
| `(&sub 5.5 2)` | `3.5` |
| `(&mod 7 3)` | `1` |
| `(&int 2.7)` | `2` |
| `(&chr 65)` | `A` |
| `(&ord A)` | `65` |
| `(&if (&gt 3 2) big small)` | `big` |

[grammars/conservation_phylohmm.eg](../grammars/conservation_phylohmm.eg) uses `&chr` and `&ord` to turn a loop counter into a one-character annotation label. For `CLASS` from 1 to 3, `(&chr (&sum (&sub 3 CLASS) (&ord 0)))` gives `2`, `1` and `0`.

### Shorthand forms

Some functions have symbolic shorthands. They work, but the first use of each prints a warning such as `Preprocessor warning: Macro shorthand (&? ARGS) can be confusing; consider (&if ARGS) instead`. Several bundled grammars still use them.

| Shorthand | Function |
| --- | --- |
| `&.` | `&cat` |
| `&+` | `&sum` |
| `&*` | `&mul` |
| `&-` | `&sub` |
| `&/` | `&div` |
| `&%` | `&mod` |
| `&=` | `&eq` |
| `&!=` | `&neq` |
| `&>` | `&gt` |
| `&<` | `&lt` |
| `&>=` | `&geq` |
| `&<=` | `&leq` |
| `&?` | `&if` |

## Special constants

These atoms are replaced by numbers during stage 3. The values shown are those for [tests/data/tree.stk](../tests/data/tree.stk) with a DNA alphabet.

| Constant | Value | Example |
| --- | --- | --- |
| `&TOKENS` | number of alphabet tokens (needs a literal alphabet) | `4` |
| `&COLUMNS` | number of columns in the first alignment | `46` |
| `&NODES` | number of nodes in the first alignment's tree | `7` |
| `&BRANCHES` | number of nodes other than the root | `6` |
| `&LEAVES` | number of leaf nodes | `4` |
| `&ANCESTORS` | number of internal nodes | `3` |

The tree counts include unnamed nodes, unlike the [tree iterations](#tree-iterations), which skip them.

### Data-dependent macros

`&COLUMNS`, the tree constants and the tree iterations take their values from the first alignment read by `xrate`. If there are several alignments, the others are ignored. If no alignment is given, or the alignment has no tree, the corresponding macros are left unexpanded, and usually cause syntax warnings or errors when the grammar is parsed.

### Tree-dependent macros

When the alignment has no tree, `xrate` estimates one before training or annotation. By default it loads the grammar file a first time for tree estimation, without a tree, so tree macros are not expanded; a grammar that depends on them then fails with an error such as `term not found`. The grammar file is loaded again, with the estimated tree, once tree estimation is done. To make a tree-dependent grammar work on an alignment without a tree, either add a tree to the alignment or give a tree-independent grammar for tree estimation with `-e`:

```sh
xrate -g grammars/ancestral_gc.eg -e grammars/hky85.eg alignment.stk
```

See the [command-line reference](xrate.md) for the tree estimation options.

## Suppressing expansion

`(&literal FORM ...)` leaves its contents alone and puts them where the
`&literal` was. Nothing inside is substituted or evaluated by the macros: a
`&define`d name, a loop variable and a function call all pass through as
written.

The reason to want this is that substitution is by name and reaches everywhere,
including into [Scheme code](XrateScheme.md#scheme-blocks) and into strings, so
a Scheme block cannot otherwise protect its own variables from a `&define`
elsewhere in the file:

```scheme
(&define kappa 2)
(&scheme-discard (&literal (define kappa 5)) ...)   ; binds kappa, not 2
```

Without the `&literal` the block reads `(define 2 5)` and the run stops.
`xrate` reports that case rather than leaving the Scheme error to explain it:
it compares what the Scheme blocks bind before and after expansion, and a name
that appears only afterwards is one a macro put there. Protected contents are
not at risk, so they are not reported.

A `&literal` inside another is redundant and is dropped with the outer one.
Inside a Scheme block the contents are put back before the interpreter runs,
since it has to see the code itself; elsewhere they are held back from the late
pass over a [generated alphabet](#order-of-expansion) as well, and the form is
dropped once no pass is left.

## Scheme blocks

For computations beyond the macro language, a grammar file can contain Scheme code. `(&scheme EXPR ...)` evaluates each expression and splices the printed values into the S-expression; `(&scheme-discard EXPR ...)` evaluates them and discards the values. Values that are unspecified, such as the value of `define`, produce nothing. Within the code, `alignment` is bound to the first input alignment, and the `xrate` Scheme primitives are available.

```scheme
(blakes
 (&scheme
  (define x 3)
  (define (y a) (+ a 5)))
 (&scheme (y 2)))
(columns (&scheme (stockholm-column-count alignment)))
```

expands, with [tests/data/tree.stk](../tests/data/tree.stk), to

```scheme
(blakes 7)
(columns 46)
```

so the second block is equivalent to `&COLUMNS`. Scheme blocks run after all other macros (see [order of expansion](#order-of-expansion)), may appear anywhere in the file including the top level, and share one Scheme environment. See [Scheme in grammars](XrateScheme.md) for the full description and the list of primitives; [grammars/autodiscgamma.eg](../grammars/autodiscgamma.eg) is a complete example.

## Macro debugging

Three tools show what the preprocessor produced.

`-x FILE` writes the grammar to `FILE` after expansion and parsing. Combined with `--noannotate`, which skips the dynamic programming, it gives a quick check:

```sh
xrate -g grammars/ancestral_gc.eg -x expanded.eg --noannotate tests/data/tree.stk >/dev/null
```

Because `-x` writes the parsed grammar, anything the parser did not recognize is missing from `FILE`, and the layout is the parser's, not yours.

`-log ECFG_MACROS` prints the whole S-expression after stage 5, before parsing, on one line, under the heading `Grammar S-expression following macro expansion:`. Unlike `-x`, this shows misplaced or misspelt forms:

```sh
xrate -g mygrammar.eg --noannotate -log ECFG_MACROS tests/data/tree.stk >/dev/null
```

Finer-grained logging is available with `-log SEXPR_EXPAND`, which prints a line such as `Expanding VAR to 1` for each loop iteration, and `-log SEXPR_MACROS`, which traces every node the preprocessor visits and every file it includes. `-log SEXPR_SYNTAX` prints the syntax rules used in stage 7.

## Known issues

- An `&include` at the top level of an included file is not expanded, so the contents of the file it names are missing. Includes nested inside a list in the included file work (`SExpr_file_operations::visit`, `src/util/svisitor.cc:129`).
- `&define` cannot redefine a name, and its effect on forms nested before it depends on traversal order (`src/util/svisitor.cc:174`, `:194`).
- The bounds of `&foreach-integer` cannot be function calls (`src/util/svisitor.cc:219`).
- Reusing a loop variable in a nested loop is not reported as an error, although the code intends to (`src/util/svisitor.cc:262`): the inner variable name is replaced by the outer value before the check.
