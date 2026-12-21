# `xrate` tutorial

This tutorial builds a sequence of `xrate` grammars, starting with the
Jukes-Cantor substitution model written out by hand and ending with a
phylo-HMM whose hidden rate classes follow a discretized gamma distribution.
Each step adds one feature of the grammar language: macros, a different
alphabet, hidden states with annotation, and Scheme function calls. The
approach is described in more detail by Westesson and Holmes (2012).

The [grammar format](grammar-format.md), [macros](macros.md) and
[Scheme in grammars](XrateScheme.md) pages are the full references for the
features used here; the [command-line reference](xrate.md) describes the
options.

## Contents

- [Before you start](#before-you-start)
- [A Jukes-Cantor model by hand](#a-jukes-cantor-model-by-hand)
- [Macro loops](#macro-loops)
- [A protein alphabet](#a-protein-alphabet)
- [Hidden rate classes](#hidden-rate-classes)
- [Gamma-distributed rate classes, using Scheme](#gamma-distributed-rate-classes-using-scheme)
- [Next steps](#next-steps)
- [References](#references)

## Before you start

Build `xrate` with `make` (see the [README](../README.md)). The commands
below are run from the top of the repository, and assume that each grammar
is saved there, in the grammar file (`.eg`) named in the text.

The examples use the small DNA alignment `tests/data/tree.stk`, which has
four sequences and a tree in its `#=GF NH` line:

```text
# STOCKHOLM 1.0
#=GF NH ((human:0.1,chimp:0.12)hc:0.05,(mouse:0.3,rat:0.28)mr:0.07)root;
human  acgtacgtaatgcgtacgatgcagctagcatgcatcgatcgaatgc
chimp  acgtacgtaatgcgtacgatgcagctagcatgcatcgatcgaatgc
mouse  acgtatgtaatgcgcacgatgcagttagcatgcatcgattgaatgc
rat    acgtatgtaatgcgcacgatgaagttagcatgcgtcgattgaatgc
//
```

See [file formats](formats.md) for the Stockholm format.

## A Jukes-Cantor model by hand

The Jukes-Cantor model is a continuous-time Markov chain on the four
nucleotides in which every substitution has the same rate, *u*. As an
`xrate` grammar it needs:

- an **alphabet**, listing the tokens (`a c g t`);
- a **chain**, the substitution model: its pseudoterminal (`X`), the
  initial (equilibrium) distribution, and the rate of each substitution;
- **production rules**, which say how alignment columns are generated.
  Here every column is emitted independently by `X`: the rule `S → X S*`
  emits a column and moves to `S*`, from which the grammar either continues
  (`S* → S`) or ends (`S* → ()`);
- the **rate parameter** `u`, here with the starting value 0.3333.

Save this as `jc.eg`:

```scheme
;; Jukes-Cantor model, written out by hand
(grammar
 (name JukesCantorByHand)
 (parametric)

 ;; Production rules: every column is emitted by the chain X
 (transform (from (S)) (to (X S*)))
 (transform (from (S*)) (to (S)) (prob 1))
 (transform (from (S*)) (to ()) (prob 1))

 ;; The single rate parameter
 (rate (u .3333))

 (chain
  (update-policy parametric)
  (terminal (X))

  ;; initial (equilibrium) probability distribution
  (initial (state (a)) (prob .25))
  (initial (state (c)) (prob .25))
  (initial (state (g)) (prob .25))
  (initial (state (t)) (prob .25))

  ;; mutation rates
  (mutate (from (a)) (to (c)) (rate u))
  (mutate (from (a)) (to (g)) (rate u))
  (mutate (from (a)) (to (t)) (rate u))
  (mutate (from (c)) (to (a)) (rate u))
  (mutate (from (c)) (to (g)) (rate u))
  (mutate (from (c)) (to (t)) (rate u))
  (mutate (from (g)) (to (a)) (rate u))
  (mutate (from (g)) (to (c)) (rate u))
  (mutate (from (g)) (to (t)) (rate u))
  (mutate (from (t)) (to (a)) (rate u))
  (mutate (from (t)) (to (c)) (rate u))
  (mutate (from (t)) (to (g)) (rate u))
 )  ;; end chain
)  ;; end grammar

(alphabet
 (name DNA)
 (token (a c g t))
 (wildcard *))
```

Every grammar needs a `name`, and every chain an `update-policy`. The
policy `parametric` says that the chain's rates and initial probabilities
are [functions](grammar-format.md#functions) of the grammar's parameters
(here, just `u`), so that training estimates `u` rather than each rate
separately. The rates for staying in the same state (the diagonal of the
rate matrix) are not given: `xrate` fills them in.

Setting both `S* → S` and `S* → ()` to probability 1 means that the
grammar does not model the length of the alignment. The `(parametric)` line
tells `xrate` that rule probabilities are fixed functions, so training leaves
them at 1. Without it (or an equivalent `(update-rules 0)`), training would
re-estimate them as a length distribution, which adds a length term to the
likelihood; for this example the trained likelihood becomes −149.547 bits
instead of −142.629 bits. See
[parametric grammars](grammar-format.md#parametric-grammars-and-update-directives).

Score the alignment with `-s`, which reports the log-likelihood (summed over
all parses, in bits) as a `#=GF SC_sum_` line:

```sh
bin/xrate tests/data/tree.stk -g jc.eg -s
```

```text
# STOCKHOLM 1.0
#=GF NH                       ((human:0.1000000000,chimp:0.1200000000)hc:0.0500000000,(mouse:0.3000000000,rat:0.2800000000)mr:0.0700000000)root;
#=GF SC_sum_JukesCantorByHand -173.696 bits
human                         acgtacgtaatgcgtacgatgcagctagcatgcatcgatcgaatgc
...
//
```

Estimate `u` by expectation maximization (EM) with `-t`, which writes the
trained grammar to a file. `-noa` suppresses the annotated alignment:

```sh
bin/xrate tests/data/tree.stk -g jc.eg -t jc-trained.eg -noa
```

```text
EM iteration #1: log-likelihood = -173.835 bits
EM iteration #2: log-likelihood = -144.394 bits
EM iteration #3: log-likelihood = -142.643 bits
EM iteration #4: log-likelihood = -142.63 bits
EM iteration #5: log-likelihood = -142.629 bits
Failed EM improvement threshold for the 2th time; stopping
...
Best log-likelihood: -142.629
```

(The first iteration's figure differs slightly from the `-s` score because
EM and `-s` use different dynamic-programming code; see
[caveats](xrate.md#caveats).) The trained grammar `jc-trained.eg` is a
complete grammar file with the new value of `u`, plus the expected counts
that EM collected:

```scheme
 (rate
  (u 0.0496866)
  )  ;; end rate
```

The tree's branch lengths are in the same time units as the rates, so `u`
and the branch lengths are confounded; only their product is identifiable
from one alignment.

[grammars/jukescantor.eg](../grammars/jukescantor.eg) is the same model
with the rates fixed at 0.3333, and
[grammars/jukescantor-parametric.eg](../grammars/jukescantor-parametric.eg)
writes the rates as `.25 * R` with a trainable `R`; both use
`(update-rules 0)` rather than `(parametric)`.

## Macro loops

Writing out every rate becomes tedious for larger alphabets. The macro
preprocessor generates repetitive parts of a grammar before `xrate` reads
it. `&foreach-token` repeats an expression once for each token of the
alphabet, substituting the token for a placeholder name; `&if` and `&eq`
select between expressions. With them, the grammar above becomes
(`jc-macro.eg`):

```scheme
;; Jukes-Cantor model, using macro loops over the alphabet
(grammar
 (name JukesCantorMacro)
 (parametric)

 (transform (from (S)) (to (X S*)))
 (transform (from (S*)) (to (S)) (prob 1))
 (transform (from (S*)) (to ()) (prob 1))

 (rate (u .3333))

 (chain
  (update-policy parametric)
  (terminal (X))

  ;; uniform initial distribution
  (&foreach-token TOK
   (initial (state (TOK)) (prob .25)))

  ;; equal rates between every pair of distinct tokens
  (&foreach-token TOK1
   (&foreach-token TOK2
    (&if (&eq TOK1 TOK2)
	 ()  ;; xrate fills in the diagonal of the rate matrix itself
	 (mutate (from (TOK1)) (to (TOK2)) (rate u)))))))

(alphabet
 (name DNA)
 (token (a c g t))
 (wildcard *))
```

The alphabet may come after the grammar: macros that need it (such as
`&foreach-token`) are expanded once the whole file has been read.
`(&if TEST THEN ELSE)` is replaced by `THEN` or `ELSE`. For identical tokens
the result is an empty list, which produces a harmless warning:

```text
Syntax warning: the following does not look like a TerminalList: ()
3 duplicate syntax warnings
```

The score is the same as before, −173.696 bits. To see what the macros
expanded to, write out the grammar with `-x` (no alignment is needed):

```sh
bin/xrate -g jc-macro.eg -x jc-expanded.eg -noa < /dev/null
```

The chain in `jc-expanded.eg` is the one written by hand above:

```scheme
 (chain
  (update-policy parametric)
  (term (X))

  ;; initial probability distribution
  (initial (state (a)) (prob 0.25))
  (initial (state (c)) (prob 0.25))
  ...
  ;; mutation rates
  (mutate (from (a)) (to (c)) (rate u))
  (mutate (from (a)) (to (g)) (rate u))
  ...
 )  ;; end chain X
```

See [macros](macros.md) for all the macros.

## A protein alphabet

Because the loops run over whatever tokens the alphabet declares, the same
chain works for proteins. Only the alphabet and the initial probabilities
change: `&TOKENS` is the number of tokens in the alphabet, and
`(&div 1 &TOKENS)` evaluates to 0.05. Save this as `jc-protein.eg`:

```scheme
;; Jukes-Cantor-style model for proteins: the same loops, a different alphabet
(grammar
 (name JukesCantorProtein)
 (parametric)

 (transform (from (S)) (to (X S*)))
 (transform (from (S*)) (to (S)) (prob 1))
 (transform (from (S*)) (to ()) (prob 1))

 (rate (u .01))

 (chain
  (update-policy parametric)
  (terminal (X))

  ;; uniform initial distribution: 1/(number of tokens)
  (&foreach-token TOK
   (initial (state (TOK)) (prob (&div 1 &TOKENS))))

  (&foreach-token TOK1
   (&foreach-token TOK2
    (&if (&eq TOK1 TOK2)
	 ()
	 (mutate (from (TOK1)) (to (TOK2)) (rate u)))))))

(alphabet
 (name Protein)
 (token (a r n d c q e g h i l k m f p s t w y v))
 (wildcard *))
```

The expanded chain has 20 initial probabilities and 380 rates. Scoring an
alignment of 58 SH2 domains that comes with the Python package:

```sh
bin/xrate python/XGram/data/pf00017_truncated.stk -g jc-protein.eg -s
```

```text
#=GF SC_max_null_grammar       -15281.2
#=GF SC_sum_JukesCantorProtein -3519.64 bits
```

(the `SC_max_null_grammar` line was already in the input file). Training
with `-t` raises the log-likelihood from −3523.55 to −3079.69 bits and
sets `u` to 0.0490705.

## Hidden rate classes

Substitution rates vary along an alignment. A phylo-HMM models this with a
hidden state for each column that selects the substitution model for that
column. Summing over the hidden states accounts for the rate variation;
the most likely sequence of hidden states (the CYK parse) predicts which
regions evolve slowly or quickly. The model below, like that of Felsenstein
and Churchill (1996) or PhastCons (Siepel et al. 2005), has three classes:
slow, medium and fast. Each class has its own Jukes-Cantor chain, whose
rates are `u` multiplied by a class-specific rate `r_1`, `r_2` or `r_3`.
Save this as `rate-classes.eg`:

```scheme
;; Phylo-HMM with three hidden rate classes (slow, medium, fast),
;; each a Jukes-Cantor model scaled by a class-specific rate multiplier.
(&define CLASSES 3)

(grammar
 (name RateClassPhyloHMM)
 (parametric)

 ;; Overall substitution rate (trainable)
 (rate (u .3333))

 ;; Rate multipliers for the classes (held constant during training)
 (const-rate (r_1 .25) (r_2 1) (r_3 4))

 ;; Probability that the next column stays in the same class, or moves to
 ;; another one (trainable). Initially, all three classes are equally likely.
 (pgroup ((stay .3333) (move .6667)))

 ;; START chooses the class of the first column
 (&foreach-integer CLASS (1 CLASSES)
  (transform (from (START)) (to ((&cat S CLASS))) (prob (&div 1 CLASSES))))

 (&foreach-integer CLASS (1 CLASSES)

  ;; Substitution model for this class
  (chain
   (update-policy parametric)
   (terminal ((&cat X CLASS)))
   (&foreach-token TOK
    (initial (state (TOK)) (prob .25)))
   (&foreach-token TOK1
    (&foreach-token TOK2
     (&if (&eq TOK1 TOK2)
	  ()
	  (mutate (from (TOK1)) (to (TOK2)) (rate (u * (&cat r_ CLASS))))))))

  ;; State S{CLASS} emits a column using chain X{CLASS},
  ;; and labels it with the class number in a #=GC RATE_CLASS line
  (transform
   (from ((&cat S CLASS)))
   (to ((&cat X CLASS) (&cat S CLASS *)))
   (annotate (row RATE_CLASS) (column (&cat X CLASS)) (label CLASS)))

  ;; After each column: end the alignment, or move to any class
  (transform (from ((&cat S CLASS *))) (to ()) (prob 1))
  (&foreach-integer NEXT (1 CLASSES)
   (transform
    (from ((&cat S CLASS *)))
    (to ((&cat S NEXT)))
    (prob (&if (&eq CLASS NEXT) stay (move / (&sub CLASSES 1))))))))

(alphabet
 (name DNA)
 (token (a c g t))
 (complement (t g c a))
 (wildcard *))
```

New features:

- `(&define CLASSES 3)` defines a macro constant, used for the loop bounds
  and the probabilities.
- `(&foreach-integer CLASS (1 CLASSES) ...)` repeats an expression for
  CLASS = 1, 2, 3. `(&cat X CLASS)` joins atoms into one, giving `X1`, `X2`
  and `X3`; `(&cat S CLASS *)` gives `S1*`, and so on. `&sub` and `&div` do
  arithmetic.
- `const-rate` declares rate parameters that training does not change. The
  `pgroup` declares a group of probability parameters, `stay` and `move`,
  that sum to 1 and are trained.
- Rates and probabilities can be expressions in the parameters, with the
  operators separated by spaces: `(rate (u * r_2))`, `(prob (move / 2))`.
  Without the spaces, `u*r_2` is read as a single name, and `xrate` stops
  with "Undefined parameter or malformed expression: u*r_2".
- The `annotate` clause labels each column emitted by `X1` with the
  character `1` on an annotation row called `RATE_CLASS`; when `xrate`
  annotates an alignment it writes the CYK parse as a `#=GC RATE_CLASS`
  line.

The expanded production rules for class 1, written by `-x`, are:

```scheme
 (transform (from (START)) (to (S1)) (prob 0.333333))
 ...
 (transform (from (S1)) (to (X1 S1*)) (gaps-ok)
  (annotate (row RATE_CLASS) (column X1) (label 1)))
 (transform (from (S1*)) (to ()) (prob 1))
 (transform (from (S1*)) (to (S1)) (prob stay))
 (transform (from (S1*)) (to (S2)) (prob move / 2))
 (transform (from (S1*)) (to (S3)) (prob move / 2))
```

Annotating and scoring the alignment with the untrained grammar (`-s` adds
the `SC_sum_` line; `SC_max_` is the score of the CYK parse):

```sh
bin/xrate tests/data/tree.stk -g rate-classes.eg -s
```

```text
# STOCKHOLM 1.0
#=GF NH                       ((human:0.1000000000,...)root;
#=GF SC_max_RateClassPhyloHMM -207.947 bits
#=GF SC_sum_RateClassPhyloHMM -174.529 bits
human                         acgtacgtaatgcgtacgatgcagctagcatgcatcgatcgaatgc
chimp                         acgtacgtaatgcgtacgatgcagctagcatgcatcgatcgaatgc
mouse                         acgtatgtaatgcgcacgatgcagttagcatgcatcgattgaatgc
rat                           acgtatgtaatgcgcacgatgaagttagcatgcgtcgattgaatgc
#=GC RATE_CLASS               1111131111111131111112113111111112111113111111
//
```

Training estimates `u`, `stay` and `move`:

```sh
bin/xrate tests/data/tree.stk -g rate-classes.eg -t rate-classes-trained.eg -noa
```

```text
EM iteration #1: log-likelihood = -174.529 bits
EM iteration #2: log-likelihood = -156.118 bits
...
EM iteration #7: log-likelihood = -143.074 bits
Best log-likelihood: -143.073
```

```scheme
 (pgroup
  ((stay 0.44227)
   (move 0.55787))
  )  ;; end pgroup

 (rate
  (u 0.0294212)
  )  ;; end rate
```

Annotating with the trained grammar groups the variable columns into a
fast region:

```sh
bin/xrate tests/data/tree.stk -g rate-classes-trained.eg -s
```

```text
#=GF SC_max_RateClassPhyloHMM -191.676 bits
#=GF SC_sum_RateClassPhyloHMM -143.073 bits
...
#=GC RATE_CLASS               1111131111111131111113333111111113111113111111
```

Add `-c` for the posterior probability of the CYK parse at each column (a
`#=GC PC_RateClassPhyloHMM` line, one digit per column, and GFF lines), or
`-pp` for the posterior probability of every nonterminal on every
subsequence (GFF lines); see
[the examples](xrate.md#posterior-probabilities-and-confidence). With the
trained grammar, `-c` gives:

```text
#=GC PC_RateClassPhyloHMM     3333373333333373333337337333333337333337333333
#=GC RATE_CLASS               1111131111111131111113333111111113111113111111
```
[grammars/conservation_phylohmm.eg](../grammars/conservation_phylohmm.eg)
is a related grammar, with different parameters, that also writes a
conservation wiggle track.

## Gamma-distributed rate classes, using Scheme

Where should the rate multipliers come from? They could be trained (declare
them with `rate` instead of `const-rate`), but a common alternative is to
take them from a gamma distribution, discretized into equally probable
classes (Yang 1994). A phylo-HMM over such classes approximates Yang's
(1995) model of autocorrelated rates.

The macro language cannot compute gamma quantiles, but grammar files can
call Scheme. `xrate` provides the function
`(discrete-gamma-medians ALPHA BETA K)`, which returns a list of K rates:
the medians of K equally probable categories of the gamma distribution with
shape ALPHA and rate BETA, scaled so that their mean is ALPHA/BETA. With
ALPHA = BETA, the mean rate is 1. Save this as `gamma-classes.eg`:

```scheme
;; Phylo-HMM whose hidden rate classes follow a discretized gamma
;; distribution (cf. Yang's discrete-gamma and "space-time" models).
(&define CLASSES 4)
(&define SHAPE 0.5)

;; Compute the class rates once, in Scheme. The macro preprocessor replaces
;; SHAPE and CLASSES by their values before Scheme sees this expression.
;; (discrete-gamma-medians ALPHA BETA K) returns a list of K rates.
(&scheme-discard
 (define RATES (discrete-gamma-medians SHAPE SHAPE CLASSES)))

(grammar
 (name GammaClassPhyloHMM)
 (parametric)

 (rate (u .3333))
 (pgroup ((stay .25) (move .75)))

 (&foreach-integer CLASS (1 CLASSES)
  (transform (from (START)) (to ((&cat S CLASS))) (prob (&div 1 CLASSES))))

 (&foreach-integer CLASS (1 CLASSES)

  ;; r_CLASS is the CLASS'th element of RATES (list-ref counts from zero)
  (const-rate ((&cat r_ CLASS) (&scheme (list-ref RATES (&sub CLASS 1)))))

  (chain
   (update-policy parametric)
   (terminal ((&cat X CLASS)))
   (&foreach-token TOK
    (initial (state (TOK)) (prob .25)))
   (&foreach-token TOK1
    (&foreach-token TOK2
     (&if (&eq TOK1 TOK2)
	  ()
	  (mutate (from (TOK1)) (to (TOK2)) (rate (u * (&cat r_ CLASS))))))))

  (transform
   (from ((&cat S CLASS)))
   (to ((&cat X CLASS) (&cat S CLASS *)))
   (annotate (row RATE_CLASS) (column (&cat X CLASS)) (label CLASS)))

  (transform (from ((&cat S CLASS *))) (to ()) (prob 1))
  (&foreach-integer NEXT (1 CLASSES)
   (transform
    (from ((&cat S CLASS *)))
    (to ((&cat S NEXT)))
    (prob (&if (&eq CLASS NEXT) stay (move / (&sub CLASSES 1))))))))

(alphabet
 (name DNA)
 (token (a c g t))
 (complement (t g c a))
 (wildcard *))
```

`(&scheme-discard EXPR ...)` evaluates Scheme expressions for their side
effects (here, defining `RATES`) and removes itself from the grammar.
`(&scheme EXPR)` evaluates an expression and puts the result in its place.
Definitions persist for the rest of the file. The macro preprocessor runs
first, so `SHAPE`, `CLASSES` and `(&sub CLASS 1)` are replaced by numbers
before Scheme sees them. The expanded parameters are:

```scheme
 (const-rate
  (r_1 0.0290778)
  (r_2 0.280715)
  (r_3 0.924773)
  (r_4 2.76543)
  )  ;; end const-rate
```

With `stay` = 0.25 and `move` = 0.75, each of the four classes is equally
likely at the next column, whatever the class of the current column, so
the starting grammar has no autocorrelation between neighbouring columns;
training can introduce it.

```sh
bin/xrate tests/data/tree.stk -g gamma-classes.eg -s
bin/xrate tests/data/tree.stk -g gamma-classes.eg -t gamma-trained.eg -noa
bin/xrate tests/data/tree.stk -g gamma-trained.eg -s
```

```text
#=GF SC_max_GammaClassPhyloHMM -215.104 bits
#=GF SC_sum_GammaClassPhyloHMM -158.532 bits
#=GC RATE_CLASS                1111141111111141111113114111111113111114111111

EM iteration #1: log-likelihood = -158.532 bits
...
Best log-likelihood: -142.939

#=GF SC_max_GammaClassPhyloHMM -217.637 bits
#=GF SC_sum_GammaClassPhyloHMM -142.939 bits
#=GC RATE_CLASS                1111141111111141111114114111111114111114111111
```

The trained grammar has `stay` = 0.260255, `move` = 0.740207 and
`u` = 0.0524469: on this short alignment there is little evidence of
autocorrelation.

To see the Scheme expressions as they are evaluated, add `-log SCHEME`.
Older grammars, such as
[grammars/autodiscgamma.eg](../grammars/autodiscgamma.eg), begin their
Scheme code with `(use-modules (srfi srfi-1))`; this is still accepted but
is not needed. `autodiscgamma.eg` also trains the equilibrium distribution
and uses a different parametrization of the class transitions. See
[Scheme in grammars](XrateScheme.md) for the other functions available,
including `discrete-gamma-means`.

## Next steps

- [grammars/ny_phylohmm.eg](../grammars/ny_phylohmm.eg) applies the same
  idea to codons: ten hidden classes whose dN/dS ratios follow a
  discretized gamma distribution. Its codon chains are generated by Scheme
  functions from `scheme/xrate-stdlib.scm`.
- The [grammar catalogue](grammars.md) describes the grammars in
  `grammars/`.
- The [grammar format](grammar-format.md) describes the rest of the
  language: hidden classes inside a chain, hybrid chains that vary across
  the tree, RNA base-pair emissions, GFF output and wiggle tracks.

## References

- Felsenstein J, Churchill GA. A hidden Markov model approach to variation
  among sites in rate of evolution. *Molecular Biology and Evolution*
  13:93–104 (1996). PMID 8583911.
- Siepel A, Bejerano G, Pedersen JS, et al. Evolutionarily conserved
  elements in vertebrate, insect, worm, and yeast genomes. *Genome Research*
  15:1034–1050 (2005).
- Westesson O, Holmes I. Developing and applying heterogeneous phylogenetic
  models with XRate. *PLoS ONE* 7:e36898 (2012).
  doi:10.1371/journal.pone.0036898. PMID 22693624.
- Yang Z. Maximum likelihood phylogenetic estimation from DNA sequences with
  variable rates over sites: approximate methods. *Journal of Molecular
  Evolution* 39:306–314 (1994).
- Yang Z. A space-time process model for the evolution of DNA sequences.
  *Genetics* 139:993–1005 (1995). PMID 7713447.
