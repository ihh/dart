# Grammar catalogue

The `grammars/` directory contains example phylo-grammars for `xrate`: point
substitution models, phylo-HMMs and phylo-SCFGs that annotate alignments,
lineage-specific and site-specific models, the grammars of the analyses
planned for the JBrowse plugin (`analyses/`), grammars from published papers,
and the templates and scripts used to generate some of them. Each `.eg` file holds a
grammar and its alphabet, written in the [grammar format](grammar-format.md);
many use [macros](macros.md) and five use [Scheme](XrateScheme.md). To use a
grammar, give it to `xrate` with `-g`:

```sh
xrate -g grammars/hky85.eg alignment.stk                   # annotate (the default) and print the alignment
xrate -g grammars/hky85.eg -s -noa alignment.stk           # add the log-likelihood (#=GF SC_sum_...), no annotation
xrate -g grammars/hky85.eg -t trained.eg alignment.stk     # train the parameters by EM; save the trained grammar
xrate -g grammars/ancestral_gc.eg -x expanded.eg -noa alignment.stk   # write the macro-expanded grammar
```

The alignment is a [Stockholm](formats.md) file. If it has no tree (`#=GF NH`
line), `xrate` estimates one by BIONJ and optimizes its branch
lengths, using the main grammar or the one given with `-e` (for example
`-e grammars/jukescantor.eg`). See the [command-line reference](xrate.md)
and the [tutorial](tutorial.md) for the options, and
[../tests/README.md](../tests/README.md) for the test that loads every grammar
here.

## Contents

- [Conventions](#conventions)
- [Alphabets and chain fragments](#alphabets-and-chain-fragments)
- [Point substitution models](#point-substitution-models)
  - [Nucleotide models](#nucleotide-models)
  - [Amino acid models](#amino-acid-models)
  - [Codon models](#codon-models)
  - [Context-dependent models](#context-dependent-models)
- [Hidden-class models](#hidden-class-models)
- [Phylo-HMMs and phylo-SCFGs](#phylo-hmms-and-phylo-scfgs)
  - [Protein](#protein)
  - [Genes and coding regions](#genes-and-coding-regions)
  - [Conservation](#conservation)
  - [RNA secondary structure](#rna-secondary-structure)
  - [Genome simulation](#genome-simulation)
- [Lineage-specific models](#lineage-specific-models)
- [Site-specific models](#site-specific-models)
- [Analysis grammars](#analysis-grammars)
- [Grammars that use Scheme](#grammars-that-use-scheme)
- [Grammars from published papers](#grammars-from-published-papers)
- [Templates and generators](#templates-and-generators)
- [Grammars that fail to load](#grammars-that-fail-to-load)
- [Presets and tests](#presets-and-tests)
- [Checking the grammars](#checking-the-grammars)

## Conventions

Each entry gives the model, its alphabet and structure, its main use, and a
reference where one is known. The structural terms are those of the
[grammar format](grammar-format.md):

- A *point substitution model* has a single emitting nonterminal,
  `S -> X S*`, `S* -> S | end`: every column is generated independently by
  the rate matrix (`chain`) of the pseudoterminal `X`.
- A *phylo-HMM* has several emitting nonterminals, each with its own rate
  matrix; annotation labels each column with the state that emitted it.
  A *phylo-SCFG* also has pair emissions (`LNUC ... RNUC`) and bifurcations,
  as in RNA folding grammars.
- A *lineage-specific* model uses a `hybrid-chain`, which selects a different
  rate matrix on different branches of the tree; a *site-specific* model has a
  separate rate matrix for each alignment column.
- *Parametric* grammars (`(parametric)` or `(update-policy parametric)`)
  express probabilities and rates as functions of named parameters, which
  training estimates; `rev` and `irrev` chains have every rate free.

A `pgroup` or `const-pgroup` is a probability distribution, and `xrate`
rescales each one to sum to 1 when it loads a grammar. Published parameter
sets, and the grammars `xrate` itself writes after training, are rounded to
six figures, so most arrive a few parts in 10^4 away from 1; left alone they
make likelihoods slightly wrong, which shows up as the warning about a
positive emit log-likelihood. A group that is far from 1 is rescaled too,
keeping its members' proportions, but `xrate` says so: that usually means a
template grammar whose parameters are all seeded with the same placeholder
value (`rnadecoder.eg` seeds each `nulprob` with `SEED`), in which case the
rescaled group is the uniform distribution the seed implies. A `rate` or
`const-rate` is a single value, not a distribution, and is never rescaled.

Most DNA grammars accept `u` as a synonym for `t`, and RNA grammars accept `t`
for `u` (through `extend` in the alphabet), so either kind of sequence can be
used. Unless an entry says otherwise, the grammar loads with the current
`xrate`, both with and without an alignment; the grammars that do not are
listed in [Grammars that fail to load](#grammars-that-fail-to-load). Messages
that some grammars print while loading, and what they mean, are listed in
[Checking the grammars](#checking-the-grammars).

## Alphabets and chain fragments

These files contain no `grammar` block. Given one of them alone, `xrate` reads
the alphabet, ignores the rest, and prints the alignment unchanged without a
warning. Copy their contents into a grammar, or include them with
`(&include grammars/dna_alphabet.eg)` (the path is relative to the working
directory; see [macros](macros.md)).

- [dna_alphabet.eg](../grammars/dna_alphabet.eg) — the DNA alphabet: tokens
  `a c g t`, complements, IUPAC ambiguity codes (`n`, `r`, `y`, ...), `u` as a
  synonym for `t`, and the wildcard `*`.
- [rna_alphabet.eg](../grammars/rna_alphabet.eg) — the RNA alphabet: tokens
  `a c g u`, with `t` as a synonym for `u`.
- [protein_alphabet.eg](../grammars/protein_alphabet.eg) — the 20 amino acids,
  with `x` (any), `b` (`n` or `d`) and `z` (`q` or `e`).
- [pfold-loopmodel.eg](../grammars/pfold-loopmodel.eg) — RNA alphabet and the
  Pfold loop (unpaired nucleotide) rate matrix `NUC`, as a bare `chain`
  outside any grammar. The same matrix is the `NUC` chain of
  [pfold.eg](../grammars/pfold.eg) and the chain of
  [nullrna.eg](../grammars/nullrna.eg).
- [pfold-stemmodel.eg](../grammars/pfold-stemmodel.eg) — RNA alphabet and the
  Pfold stem (base-pair) rate matrix `LNUC RNUC`, a 16-state chain, as a bare
  `chain`.

## Point substitution models

These grammars have the trivial structure described in
[Conventions](#conventions); their content is the rate matrix. They are used
to score alignments, to estimate trees (`-e`) and branch lengths, to
reconstruct ancestral sequences (`-ar`), and as templates for writing rate
matrices.

### Nucleotide models

- [jukescantor.eg](../grammars/jukescantor.eg) — Jukes–Cantor model: uniform
  base frequencies and all twelve rates equal (0.3333). The chain is
  `parametric` with constant rates, so it has no trainable parameters. Used
  for tree estimation (`-e`) and by the `nj-branch-lengths` and `nj-no-tree`
  regression tests. Reference: Jukes TH, Cantor CR (1969), in *Mammalian
  Protein Metabolism*, Academic Press.
- [jukescantor-parametric.eg](../grammars/jukescantor-parametric.eg) —
  Jukes–Cantor with one trainable replacement rate `R`: every rate, including
  the four mutations of a nucleotide to itself, is `0.25 * R`, so the
  observable substitution rate is `0.75 * R`.
- [kimura2.eg](../grammars/kimura2.eg) — Kimura's two-parameter model:
  uniform base frequencies, transition rate `alpha` and transversion rate
  `beta` (trainable). Its comments explain the boilerplate of a point
  substitution grammar. Reference: Kimura M (1980), J Mol Evol 16:111–120.
- [fels81.eg](../grammars/fels81.eg) — Felsenstein's 1981 model: base
  frequencies `piA`...`piT` and one rate `R`; the rate from *i* to *j* is
  `pi_j * R`. It includes mutations of each nucleotide to itself, which EM
  needs to accumulate the expected counts for the frequencies correctly.
  Reference: Felsenstein J (1981), J Mol Evol 17:368–376.
- [hky85.eg](../grammars/hky85.eg) — the HKY85 model: base frequencies,
  transition rate `alpha` and transversion rate `beta`, all trainable. As in
  fels81.eg there are mutations to self; in their rates `alpha` and `beta` are
  wrapped in `(const ...)`, so that these terms do not add to the expected
  counts for `alpha` and `beta`. Used by the
  `hky85-train` regression test. Reference: Hasegawa M, Kishino H, Yano T
  (1985), J Mol Evol 22:160–174.
- [2rate_hky85.eg](../grammars/2rate_hky85.eg) — as
  [hky85.eg](../grammars/hky85.eg), but with `alpha` = `beta` = 1 initially and
  without the mutations to self.
- [sqrt.eg](../grammars/sqrt.eg) — a modification of HKY85 in which the rate
  from *i* to *j* is proportional to sqrt(pi_j / pi_i) instead of pi_j. The
  matrix is still reversible with equilibrium pi.
- [rev.eg](../grammars/rev.eg) — the general reversible model: base
  frequencies and all exchangeabilities are free (`update-policy rev`). The
  same model as the default preset `-p rev`, with initial rates 0.01 instead
  of 0.25.
- [irrev.eg](../grammars/irrev.eg) — intended as the general irreversible
  model (`update-policy irrev`), the counterpart of `-p irrev`. **Fails to
  load**: it is a copy of rev.eg with `t` replaced by `u`, which is not a token
  of its DNA alphabet (see [below](#grammars-that-fail-to-load)). Its grammar
  is also named `rev`.
- [nullrna.eg](../grammars/nullrna.eg) — a general reversible RNA model with
  the trained values of the Pfold loop matrix: a null model for RNA
  alignments.
- [dna_symmetric_gapsub.eg](../grammars/dna_symmetric_gapsub.eg) — a
  strand-symmetric model with the gap as a fifth character (`_`):
  parameters for AT and GC content and gap frequency, six strand-symmetric
  substitution rates (e.g. `X_a2c_u2g` for a→c and its complement u→g) and
  four gap insertion and deletion rates. **Fails to load**: the alphabet is
  DNA but the chain uses `u` (see [below](#grammars-that-fail-to-load)).

### Amino acid models

- [nullprot.eg](../grammars/nullprot.eg) — a general reversible 20×20 amino
  acid matrix with trained values; the same grammar as the preset `-p aa`.
  Use it to estimate trees for protein alignments, or train it to estimate a
  new matrix: `xrate -g grammars/nullprot.eg -t matrix.eg -noa proteins.stk`.

### Codon models

See also [nielsen-yang.eg](#grammars-that-use-scheme), which builds a codon
model in Scheme, the dN/dS models [analyses/dnds-m0.eg and
analyses/dnds-classes.eg](#analysis-grammars), the empirical codon models in
[kosiol-holmes-goldman-2007/](#grammars-from-published-papers), and the
lineage-specific codon models in [Lineage-specific models](#lineage-specific-models).

- [sn.eg](../grammars/sn.eg) — an approximation to CodeML's f4x3 codon
  model: 61 sense codons over the DNA alphabet (terminals `COD0 COD1 COD2`),
  single-nucleotide changes only, nucleotide frequencies for each codon
  position (`pa0`...`pt2`), synonymous and nonsynonymous rates `s` and `n`,
  and the probability `k` of accepting a transversion. Generated by
  [generators/sn.pl](../grammars/generators/sn.pl) from
  [generators/sn.tmpl.eg](../grammars/generators/sn.tmpl.eg) (see
  [Templates and generators](#templates-and-generators)).
- [akaksgc.eg](../grammars/akaksgc.eg) — a codon model like sn.eg with four
  rates: synonymous and nonsynonymous transitions and transversions (`Rsi`,
  `Rsv`, `Rni`, `Rnv`), and position-specific nucleotide frequencies. Its
  grammar is named `Ancestral_GC_content`. Generated by
  [generators/akaksgc.pl](../grammars/generators/akaksgc.pl) from an earlier
  version of [generators/akaksgc.tmpl.eg](../grammars/generators/akaksgc.tmpl.eg)
  (parameter names differ from the current template's output).
- [ecm-tokenized.eg](../grammars/ecm-tokenized.eg) — a 61-state codon model
  over a "tokenized" alphabet in which each sense codon is one character (the
  comments give the codon and amino acid of each token, e.g. `F` = `ttt`).
  It has the same 3532 nonzero rates, including multiple-nucleotide changes,
  as the unrestricted empirical codon model
  ([ecm-unrest.eg](#grammars-from-published-papers)), with different values.
  The grammar is named `testTokenization`; it shows that a codon model can be
  written over a 61-letter alphabet. Alignments must be recoded with one
  character per codon; no converter ships with `xrate`.

### Context-dependent models

In these grammars the emitting rule carries its left neighbor as context,
`(transform (from (PREV S)) (to (PREV EMIT S*)))`, so each nucleotide
evolves conditionally on the one before it: a dinucleotide rate matrix in
which only the second position is emitted.

- [dinuc.eg](../grammars/dinuc.eg) — a 16-state dinucleotide model with all
  rates free (`update-policy rev`) and uniform initial values; RNA alphabet.
  The same grammar as the preset `-p dinuc`, except that the preset's chain
  is `irrev`. Use it for training, e.g. to measure CpG effects.
- [cpg-dinuc-r4p16.eg](../grammars/cpg-dinuc-r4p16.eg) — a parametric
  dinucleotide model with 4 rates and 16 probabilities (hence the name):
  single-nucleotide transition and transversion rates, an extra rate `cpg` for
  CpG→CpA and CpG→TpG, a rate `dinuc` for simultaneous changes of both
  nucleotides, and 16 dinucleotide frequencies.
- [cpg-gapped-dinuc-r8p25.eg](../grammars/cpg-gapped-dinuc-r8p25.eg) — as
  cpg-dinuc-r4p16.eg with the gap as a fifth character `_`: 25 dinucleotide
  frequencies and 8 rates (the four above, plus creation and removal of a
  first and a second gap character). Since `_` is one of `xrate`'s default
  gap characters, run it with `-gc -.` so that `_` is read as a character.

## Hidden-class models

A hidden class is part of a rate matrix's state that is not observed in the
alignment; it lets the rate vary from site to site and along the tree (Holmes
I, Rubin GM (2002), J Mol Biol 317:753–764, PMID 11955022). With `-hc -ar`,
`xrate` writes the most likely class at each node of the tree as a
`#=GR NODE CLASS` row.
The presets `-p aa2`, `-p aa3` and `-p aa4` are hidden-class protein models.

- [binary-dna.eg](../grammars/binary-dna.eg) — DNA model with two hidden
  classes ("slow" and "fast"), each a Felsenstein-81 matrix with its own rate
  (`slow_substitution`, `fast_substitution`), shared base frequencies, class
  frequencies `p1`, `p2`, and a rate `rate_shift` for switching class.
- [binary-dna-rich.eg](../grammars/binary-dna-rich.eg) — as binary-dna.eg
  with a general substitution model: twelve free baseline rates (`a2c`, ...),
  initial base frequencies allowed to differ from the equilibrium, and class 1
  accepting substitutions with probability `accept1`.

Rate variation by a discretized gamma distribution is in
[autodiscgamma.eg](#grammars-that-use-scheme), and by a phylo-HMM over rate
classes in [conservation_phylohmm.eg](#conservation).

## Phylo-HMMs and phylo-SCFGs

These grammars predict features: annotation (the default action) labels
each column with the state, and `-c`, `-pp` give posterior probabilities.

### Protein

- [prot3.eg](../grammars/prot3.eg) — a trained three-state protein phylo-HMM
  for secondary structure, in the manner of Thorne, Goldman and Jones: states
  for helix, strand and loop, each with its own reversible 20×20 matrix,
  annotating `#=GC DSSP` with `H`, `E` and `L`. Reference: Thorne JL,
  Goldman N, Jones DT (1996), Mol Biol Evol 13:666–673.
- [prot3gap.eg](../grammars/prot3gap.eg) — prot3.eg with the gap `-` as a
  21st character in each matrix: parametric chains with the prot3 rates as
  constants plus trainable rates for gap creation and removal in each state
  (`gap2char0`, `char2gap0`, ...). Since `-` is one of `xrate`'s default gap
  characters, it is read as a gap unless the gap characters are set with `-gc`
  (for example `-gc ._`, which leaves `.` and `_` as gaps).
- [prot4.eg](../grammars/prot4.eg) — two grammars. `prot4` is an untrained
  four-state phylo-HMM whose states have the nullprot matrix scaled by 0.4,
  0.8, 1.2 and 1.6 and uniform transitions, annotating `#=GC State` with
  `0`–`3`: a starting point for training a model of rate variation along the
  sequence. `nullprot` is the one-state model, annotating `State` with `0`.
  `xrate` runs both in turn; because the second must agree with the `State`
  row written by the first, its likelihood is zero (reported as about
  −1.4e100 bits) unless every column was labeled `0`.

### Genes and coding regions

- [codon.eg](../grammars/codon.eg) — a three-state phylo-HMM over the RNA
  alphabet: single nucleotides (`NUC`, a reversible 4×4 matrix), forward-strand
  codons and reverse-strand codons (`POS1 POS2 POS3`, one reversible 64×64
  matrix in which every codon can change to every other). Annotates
  `#=GC Codon` with `012` (or `210` on the reverse strand). The rates are
  uniform, so train it before use. The same grammar as the preset `-p codon`.
- [exon.eg](../grammars/exon.eg) — an exon-finding phylo-HMM on both strands:
  a dinucleotide null model, exons flanked by splice sites (`AG`...`GT`, or
  their reverse complements, each splice-site nucleotide with a chain of its
  own), codon states, phase padding and frameshifts; RNA alphabet. Annotates
  `#=GC Null`, `Splice` and `Codon`. **Fails to load**: undefined parameters `XMN`,
  `XME` (see [below](#grammars-that-fail-to-load)).
- [overprinter.eg](../grammars/overprinter.eg) — a phylo-HMM for overlapping
  genes (overprinting) on the forward strand, over the DNA alphabet: states
  for non-coding sequence, for the three codon positions of a single gene
  (`S0`, `S1`, `S2`), for columns in two genes in different frames (`S01`,
  `S12`, `S20`: position 0 of one codon and 1 of the other, and so on) and in
  three (`S012`), with ATG start codons and stop codons. Each state has an
  HKY-like matrix with its own transition and transversion rates (`i0`, `v0`,
  `i01`, ...). Row `#=GC k` (k = 0, 1, 2) marks the columns that are at codon
  position k of some gene, with `A`, `T`, `G` in start codons and `!` in stop
  codons. All parameters have pseudocounts.
- [rgene.eg](../grammars/rgene.eg) — a combined gene finder: dinucleotide
  intergenic model, conserved elements, protein-coding genes on both strands
  (with gaps for introns) and Pfold-like RNA genes on both strands; RNA
  alphabet. **Fails to load**: it lacks the `(parametric)` flag (see
  [below](#grammars-that-fail-to-load)).

The RNA-structure grammars rnadecoder.eg and XDecoder.eg below also model
coding regions.

### Conservation

- [conservation_phylohmm.eg](../grammars/conservation_phylohmm.eg) — a
  phylo-HMM in the manner of PhastCons, written with macros: ten states whose
  Felsenstein-81 matrices are scaled by 1/10, 2/10, ... 1 of a trainable rate
  `lambda`, with trainable base frequencies and probabilities of staying in a
  state. Annotates `#=GC CONSERVATION` with `0` (fastest) to `9` (slowest), and
  writes a `Conservation` wiggle track. Used by the `conservation-phylohmm`
  regression test. Reference: Siepel A *et al.* (2005), Genome Res
  15:1034–1050 (PhastCons); see also the rate phylo-HMM of Felsenstein and
  Churchill (1996), PMID 8583911.

For conserved and accelerated regions (rate classes on both sides of the
neutral rate, on a trained HKY85 model), see
[analyses/conservation-acceleration.eg](#analysis-grammars).

### RNA secondary structure

The Pfold grammar has nonterminals `S` (start), `L` (loop or stem), `F`
(stem: emits a base pair `LNUC RNUC`), `B` (bifurcation) and `U` (unpaired
nucleotide `NUC`), with a 16-state base-pair matrix and a 4-state loop
matrix. Reference: Knudsen B, Hein J (1999), Bioinformatics 15:446–454.
These grammars are slower than HMMs: time grows with the cube of the
alignment length.

- [pfold.eg](../grammars/pfold.eg) — the Pfold grammar with its published
  parameters, annotating `#=GC PFOLD` with `<`, `>` (paired) and `.`;
  `(fold-string-tag PFOLD)` makes a `#=GC PFOLD` line in the input constrain
  the structure. Essentially the preset `-p pfold` (which also labels unpaired
  columns `_`). Used by the `pfold` regression test, e.g.
  `xrate -g grammars/pfold.eg data/xrate/Purine.stock`.
- [pfold-mix80.eg](../grammars/pfold-mix80.eg) — Pfold with irreversible
  (`irrev`) matrices, retrained (the file does not describe the training
  data); the rule probabilities were not trained (`update-rules 0`, all 0.5).
  Annotates `#=GC SS_cons` with `<`, `>`, `_`. Contains `observed-counts`
  blocks from an older `xrate`, which are ignored.
- [pfold-mix80-param.eg](../grammars/pfold-mix80-param.eg) — the same model
  written parametrically, with a named parameter for every probability and
  rate (`Saa`, `Saa2ca`, `TS2L`, ...), as a starting point for editing or
  constraining the model.
- [loopstem.eg](../grammars/loopstem.eg) — Pfold with its matrices fixed and
  scaled by two trainable rates, `loopRate` and `stemRate`. Training it on
  alignments with a known structure measures the relative rates of loop and
  stem evolution. The structure comes from `#=GC SS_cons`, whose unpaired
  columns must be marked `_` rather than `.`, for example with
  `perl -pe 's/\./_/g if /^#=GC SS_cons/'`.
- [rfam.eg](../grammars/rfam.eg) — Pfold trained on Rfam as described in
  Klosterman *et al.* (2006): the grammar that maximized log P(D,A|θ) in
  Table 5 of that paper. Annotates `#=GC SS_cons`. It was also used to
  measure ncRNA substitution rates for the 12 Drosophila genomes project.
  Reference: Klosterman PS *et al.* (2006), BMC Bioinformatics 7:428,
  PMID 17018148.
- [ncRnaDualStrand.eg](../grammars/ncRnaDualStrand.eg) — an ncRNA gene finder
  similar to EvoFold: an intergenic state with its own matrix, and Pfold
  subgrammars for genes on the forward and the reverse strand (the latter
  emitting complemented, reversed columns). Annotates `#=GC SS_cons` (`n` in
  intergenic sequence) and `#=GC STRAND` (`+`, `-`). Used by the `dualstrand`
  and `dualstrand-basepair` regression tests. Reference: Pedersen JS *et al.*
  (2006), PLoS Comput Biol 2:e33 (EvoFold).
- [rnadecoder.eg](../grammars/rnadecoder.eg) — the RNA-Decoder grammar for
  RNA structure within protein-coding regions: non-structural regions with
  three rate classes, and structural regions in which base pairs and loop
  nucleotides are modeled according to their codon positions. The file
  begins with an overview of its nonterminals, terminals and parameters, and
  builds the grammar with nested macro loops. Annotates `#=GC SS_cons`,
  `RdFrame` and `SubRate`. Reference: Pedersen JS, Meyer IM, Forsberg R,
  Simmonds P, Hein J (2004), Nucleic Acids Res 32:4925–4936, PMID 15448187.
- [XDecoder.eg](../grammars/XDecoder.eg) — a revised RNA-Decoder grammar by
  Oscar Westesson: parametric, with most rates fixed at the values of the
  RNA-Decoder paper and the base-pair probabilities trainable, four rate
  classes in non-structural regions, and a top-level structure that differs
  from RNA-Decoder's so that length constraints can be used in genome-wide
  scans. Annotates `SS_cons`, `RdFrame` and `SubRate`;
  `(fold-string-tag SS_cons)`.

### Genome simulation

- [simgenome.eg](../grammars/simgenome.eg) — a generative model of a genome
  alignment, written for simulating synthetic alignments: submodels for
  neutral sequence (strand-symmetric, gap as fifth character `_`), conserved
  regions, protein-coding genes with UTRs and introns, unprocessed pseudogenes
  (codons drawn from the distribution of Kosiol, Holmes and Goldman 2007),
  ncRNAs, and DNA transposons with terminal inverted repeats. Training is
  switched off (`update-rates 0`, `update-rules 0`). Its `meta` block
  describes each submodel and names external programs that a simulator can
  call to generate some features; `xrate` ignores it, but can score and
  annotate with the grammar. Run with `-gc -.` so that `_` is read as a
  character.
- [simgenome-12fly-ncrna-pipeline.eg](../grammars/simgenome-12fly-ncrna-pipeline.eg)
  — identical to simgenome.eg.
- [simgenome-original.eg](../grammars/simgenome-original.eg) — the earlier
  version of simgenome.eg, with different feature probabilities: it generates
  ncRNAs (probability 0 in simgenome.eg), fewer conserved regions, more introns
  and longer coding regions. The first lines of simgenome.eg list some of the
  changes.

## Lineage-specific models

These grammars give each branch of the tree its own rate matrix or
parameters, using a `hybrid-chain` whose components are selected by
`#=GS` annotations of the tree's nodes. `xrate` defines some of these
annotations implicitly: `?` has the node's name as its value, `=NODE` is 1 on
the branch above `NODE` and 0 elsewhere, and `:NODE` is 1 on the subtree
rooted at `NODE`. The tree macros (`&foreach-branch`, `&foreach-node`,
`&BRANCHES`) are expanded from the alignment's tree, so most of these
grammars need an alignment with a tree; and since there are per-branch
parameters, `xrate` trains them for that tree.

- [rescaled_branch_phylohmm.eg](../grammars/rescaled_branch_phylohmm.eg) — a
  phylo-HMM in the manner of DLESS: a `REGULAR` state, and for each branch a
  state in which the rate on that branch is multiplied by `rescaled_rate`
  instead of `regular_rate`. Annotates one row per branch, `#=GC
  NODE_rescaled` (e.g. `human_rescaled`), with `1` where that branch is
  rescaled; RNA alphabet. Without an alignment it loads, but has no branch
  states. The transitions out of `START` and out of each state (other than
  to the end, which have probability 1, as usual for annotation) sum to 1
  if every node of the tree is named. For per-branch posterior
  probabilities, training, and simulation,
  use [analyses/lineage-acceleration.eg](#analysis-grammars).
  Reference: Siepel A, Pollard KS, Haussler D (2006), "New methods for
  detecting lineage-specific selection", RECOMB 2006 (DLESS).
- [ancestral_gc.eg](../grammars/ancestral_gc.eg) — measures GC content along
  each branch: for each branch, a Felsenstein-81 matrix with frequencies
  `pGC_NODE`, `pAT_NODE` and rate `RATE_NODE`; RNA alphabet. Training
  estimates the GC content of each lineage. Needs an alignment.
- [ancestral_gc3.eg](../grammars/ancestral_gc3.eg) — as ancestral_gc.eg for
  codons: per-branch GC content at each of the three codon positions, over
  all 64 codons (any codon can change to any other). Needs an alignment; slow
  to load, and prints a message for every codon and branch.
- [ancestral_codon_bias.eg](../grammars/ancestral_codon_bias.eg) — per-branch
  codon usage: a frequency for each of the 64 codons on each branch
  (`Paaa_NODE`, ...) and a per-branch rate. Needs an alignment; prints a
  message for every codon and branch.
- [template.eg](../grammars/template.eg) — an early design sketch of the macro
  system (described in its comments), with a hybrid chain on each branch using
  the implicit `=NODE` and `:NODE` annotations. **Fails to load**: it predates
  the `&` prefix of the macros, and uses an undeclared rate `lambda` (see
  [below](#grammars-that-fail-to-load)).

The templates in [generators/](#templates-and-generators) are also
lineage-specific codon models.

## Site-specific models

These phylo-HMMs have one state per alignment column (`&COLUMNS` states, a
chain for each), so they need an alignment, and each grammar fits only
alignments of that length. Column *c* has a Felsenstein-81 matrix with its
own rate `Rate<c>` (gamma prior through pseudocounts) and residue frequencies
`Freq<c><residue>` (Dirichlet prior); `minlen` and `maxlen` restrict each
state to its column so that dynamic programming stays fast. Train with `-t` to
estimate site-specific rates and frequencies. The construction follows Bruno's
model of site-specific residue frequencies: Bruno WJ (1996), Mol Biol Evol
13:1368–1374.

- [site_specific.eg](../grammars/site_specific.eg) — DNA.
- [site_specific_protein.eg](../grammars/site_specific_protein.eg) — amino
  acids. Slow to load for long alignments (a 20×20 matrix per column).

## Analysis grammars

The grammars in [analyses/](../grammars/analyses/) are the models of the
analyses planned for the JBrowse plugin ([../jbrowse/DESIGN.md](../jbrowse/DESIGN.md)).
They differ from the older grammars in three ways:

- **They are templates.** The parts that an analysis changes (the trained
  parameters of an earlier stage, the classes, starting values, the null
  model) are `&define`s at the top of the file, below the line
  `;; ---- The parts an analysis fills in ----`; a program fills them in by
  replacing the value in each `(&define NAME VALUE)`. Each file's header
  comment gives the model, its parameters (fixed and trained), its outputs
  (annotation rows and their labels, wiggle tracks), the recommended
  options and the alphabet.
- **They are generative.** Their rule probabilities are proper
  probabilities, with a geometric number of columns (`pEnd`, `pCont`), so
  they can be trained and can also [simulate](xrate.md#simulating-alignments)
  alignments with their true annotation, which is how they were validated
  (below). The annotation and the posterior probabilities do not depend on
  `pEnd`. (Most of the older annotation grammars give their transitions to
  the end probability 1, which is harmless for annotation but makes the
  simulator stop after a column or two.)
- **They are self-contained.** Each includes its alphabet (DNA) and uses
  only the Scheme library built into `xrate`, so it works from any directory
  and in the [WebAssembly](WebAssembly.md) build.

| Grammar | Analysis | States | Annotation rows | Wiggle tracks |
|---|---|---|---|---|
| [neutral-hky85.eg](../grammars/analyses/neutral-hky85.eg) | the neutral model, trained first for the next two | 1 | none | none |
| [conservation-acceleration.eg](../grammars/analyses/conservation-acceleration.eg) | conserved and accelerated regions | 5 rate classes | `RATE`: `1`–`5` (slowest first) | `Conserved`, `Accelerated`, `MeanRate` |
| [lineage-acceleration.eg](../grammars/analyses/lineage-acceleration.eg) | lineage-specific acceleration | *B* + 2 for *B* branches | `CLASS`: `c` `n` `a`; `ACC_NODE` for each branch: `1` | `Conserved`, `Accelerated`, `ACC_NODE` for each branch |
| [dnds-m0.eg](../grammars/analyses/dnds-m0.eg) | dN/dS of a gene, and the likelihood-ratio test of ω = 1 | 1 (61 codons) | none | none |
| [dnds-classes.eg](../grammars/analyses/dnds-classes.eg) | dN/dS along a gene | 6 ω classes (61 codons each) | `OMEGA`: `1`–`6` (lowest ω first), on the three columns of each codon | `MeanOmega`, `Positive` |

- **neutral-hky85.eg** — HKY85 for every column: transversions at rate
  `mu * pi_j`, transitions at `mu * kappa * pi_j`, all trained, with
  unobserved self-substitutions (as in [hky85.eg](../grammars/hky85.eg)) so
  that EM estimates the base frequencies without bias. Its trained `piA`
  ... `piT`, `kappa` and `mu` fill the `&define`s of the next two grammars.
  `xrate -g neutral-hky85.eg -t neutral.eg -noa ALIGNMENT.stk`.
- **conservation-acceleration.eg** — a PhastCons-like phylo-HMM whose
  classes multiply the (fixed) neutral model by ρ = 0.1, 0.3, 1, 3 and 10;
  class 3 (`NEUTRAL`) is the neutral rate, the classes below it are
  conserved and those above accelerated. Training (`-t`) estimates the class
  frequencies `q1`…`q5`, the probability `stay` of keeping a class from one
  column to the next, and `pEnd`; the ρs are fixed (the header says how to
  train them). `Conserved` and `Accelerated` are the posterior probabilities
  of the classes below and above the neutral one, `MeanRate` the posterior
  mean of ρ. `xrate -g conservation-acceleration.eg -t trained.eg -wig
  tracks.wig ALIGNMENT.stk`.
- **lineage-acceleration.eg** — a DLESS-like phylo-HMM with a `CONSERVED`
  state (every branch at `rho_conserved`), a `NEUTRAL` state
  (`rho_neutral`), and for each named branch a state in which that branch
  is at `rho_accelerated` and the others at `rho_conserved` (with `SELECT`
  set to `:`, the whole clade below the node instead of one branch). The
  rates, starting at 0.3, 1 and 3 times the neutral model, are trained
  together with the state frequencies and `stay`: the neutral model trained
  on a whole alignment is biased by its conserved columns, and fixed rates
  then misclassify them (on the small validation alignment, the state was
  right for 46% of columns with fixed rates and 93% with trained rates). Needs a
  tree with named nodes; it does not load without one. `xrate -g
  lineage-acceleration.eg -t trained.eg -wig tracks.wig ALIGNMENT.stk`.
- **dnds-m0.eg** — the Nielsen–Yang codon model M0 with the conventional
  ω (on nonsynonymous changes), written with a synonymous rate `Rs` and a
  nonsynonymous rate `Rn` (so ω = `Rn`/`Rs`) and `kappa`; the codon
  frequencies are F3x4 frequencies counted in the alignment (F61, or
  training them, are options). With `NULL_MODEL` 1, nonsynonymous changes
  use `Rs` (ω = 1). For the likelihood-ratio test, train the null model
  first, then the full model starting from the null model's `Rs` and
  `kappa` with `OMEGA` 1, so that its likelihood cannot be lower; twice the
  difference of the log-likelihoods (`-s`, in bits, times ln 2) is
  compared with χ² on one degree of freedom. Use `-mi 1e-5`: EM converges
  slowly, and the default stopping rule can stop it several bits short.
  `xrate -g dnds-m0.eg -t trained.eg -mi 1e-5 -s CODING.stk`.
- **dnds-classes.eg** — a codon phylo-HMM whose six classes have ω = 0.05,
  0.2, 0.5, 1, 2 and 5, with `Rs` and `kappa` fixed at the values trained by
  dnds-m0.eg and the same codon frequencies. `MeanOmega` is the posterior
  mean of ω at each codon, `Positive` the posterior probability that ω > 1.
  Training is optional and costly (a round of EM costs about 4 times an
  annotation); on the validation alignment it did not change the accuracy
  of the annotation. `xrate -g dnds-classes.eg -wig tracks.wig CODING.stk`.

Three choices in these grammars come from what xrate's EM can do:

- **dN/dS as `Rn`/`Rs`.** xrate updates all the rate parameters of a
  grammar at once, each from its own expected counts. When a rate is the
  product of three trained rate parameters (as `mu * kappa * omega` would
  be), the updates overshoot: on a simulated alignment of 300 codons of 12
  sequences, that form took 77 rounds, alternately losing and gaining
  likelihood, and stopped 0.7 bits below the maximum that `Rs`, `Rn` and
  `kappa` (at most two trained parameters in any rate) reached in 16.
- **Fixed empirical codon frequencies.** Probability parameters that appear
  in rates (such as codon frequencies) are estimated from their expected
  counts alone, without the waiting times, which biases them; the
  unobserved-substitution device that corrects this for nucleotides
  (neutral-hky85.eg) would make EM extremely slow for 61 codons. With
  trained F61 frequencies, and both models trained from the default
  starting values, an alignment of 500 codons simulated with ω = 1 gave a
  likelihood-ratio statistic of −39 (the full model's EM had stopped below
  the null model's likelihood); with fixed F3x4 frequencies, and the full
  model started from the null model's estimates, it gave 0.14, and the
  estimate of ω for ω = 0.2 went from 0.223 to 0.203.
- **Two stages.** The neutral model (or M0) is fitted first and then
  fixed, so that each phylo-HMM trains only its transition probabilities
  (and, for lineage-acceleration.eg, its three rates). The neutral model may
  also come from a fit made elsewhere: it reaches the phylo-HMM through the
  `&define` lines either way, and the `const-pgroup` and `const-rate` blocks
  hold it there. Fitting it to the same sequence the analysis then scores
  pulls the baseline towards that sequence's own conserved columns, which is
  measurable: in the validation below the fitted neutral &mu; came out at
  1.44 rather than 1, and the true neutral model raises the
  conserved/neutral/accelerated call from 95.8% to 97.1% of columns. A fit
  over a whole genome, or over fourfold-degenerate sites, is the way to get
  that back.

### Validation by simulation

[../tests/tools/validate-analysis.pl](../tests/tools/validate-analysis.pl)
simulates alignments from each grammar with known parameters and annotation
(`xrate --simulate`), runs the analysis as above, and compares. The results
below are from `tests/tools/validate-analysis.pl --size large all` (seed 1),
on the 12-species tree [../tests/data/tree12.nh](../tests/data/tree12.nh)
(total branch length 1.75), with HKY85 (κ = 4, base frequencies 0.3, 0.2,
0.2, 0.3) as the neutral model and, for codons, `Rs` = 15, κ = 2.5 and
position-specific base frequencies; the true transition probabilities differ
from the grammars' starting values. Times are for one core of a 2.3 GHz
Intel Xeon, native build. The `analyses` test suite runs the same
validation on smaller alignments (`--size small`).

| Analysis | Alignment | Run time | Recovery |
|---|---|---|---|
| conservation-acceleration | 5,000 columns | neutral model 1.1 s; training and annotation 3.7 s (annotation alone 1.4 s) | class of the column right for 94.9% of columns, and conserved/neutral/accelerated for 95.8% (97.1% with the true neutral model; the trained neutral `mu` was 1.44, not 1, because of the non-neutral columns); AUC of `Conserved` for the conserved columns 0.997, of `Accelerated` for the accelerated ones 0.999; mean `MeanRate` in the five classes 0.11, 0.32, 0.95, 2.8, 9.7 |
| lineage-acceleration | 5,000 columns, 22 branches | neutral model 1.5 s; training and annotation 20 s | state right for 88.3% of columns; of the 993 columns accelerated on one of 15 branches, 79% called accelerated (precision 74%), 78% on the right branch; AUC of `Accelerated` 0.953; trained rates 0.33, 1.1 and 2.9 times the true neutral rate (true 0.3, 1, 3). Acceleration on the shortest branches (0.02–0.03) was not found |
| dnds-m0 | 500 codons, ω = 0.2, 1, 2 | null model 32–37 s, full model 11–31 s | ω estimated as 0.203, 1.006, 2.163; κ 2.50, 2.51, 2.43; likelihood-ratio statistic 649, 0.14 (p = 0.71), 273 |
| dnds-classes | 1,000 codons | M0 62 s; annotation alone 6.8 s (training and annotation 102 s) | class right for 96.8% of codons, purifying/neutral/positive for 100%; AUC of `Positive` for the codons with ω > 1 1.000; correlation of log `MeanOmega` with log ω 0.988; mean `MeanOmega` in the classes 0.052, 0.197, 0.47, 1.00, 1.95 (the simulation had no codons in class 6) |

The posterior probabilities in the wiggle tracks are computed in xrate's
integer log-probability units and are accurate to about 0.1%: a probability
near 1 can be written as 1.004.

## Grammars that use Scheme

These grammars compute part of the model with `&scheme` and
`&scheme-discard`; see [Scheme in grammars](XrateScheme.md). The Scheme
library `xrate-stdlib.scm` that they load is compiled into `xrate`, so they
work from any directory.

- [autodiscgamma.eg](../grammars/autodiscgamma.eg) — autocorrelated
  discretized gamma model of rate variation: a phylo-HMM with `CLASSES` (4)
  states, whose rates are the medians of a discretized gamma distribution with
  shape `SHAPE` (0.5), computed by the Scheme function
  `discrete-gamma-medians`; trainable base frequencies and probability of
  staying in a class. Annotates `#=GC CONSERVATION` with `a` (slowest) to `d`.
  Change `CLASSES` and `SHAPE` with the `&define`s at the top. Used by the
  `autodiscgamma` regression test. Reference: Yang Z (1995), Genetics
  139:993–1005, PMID 7713447.
- [nielsen-yang.eg](../grammars/nielsen-yang.eg) — the Nielsen–Yang codon
  model, generated entirely by the Scheme function `xrate-NY-grammar`: 61
  sense codons over the DNA alphabet, single-nucleotide changes, trainable
  codon frequencies `pi_<codon>`, transition/transversion ratio `kappa` and
  nonsynonymous/synonymous ratio `omega`. The genetic code can be changed in
  Scheme before calling the function. Used by the `nielsen-yang-score` and
  `nielsen-yang-train` regression tests. Reference: Nielsen R, Yang Z (1998),
  Genetics 148:929–936, PMID 9539414.
- [ny_phylohmm.eg](../grammars/ny_phylohmm.eg) — a phylo-HMM over ten
  Nielsen–Yang codon models whose `omega` multipliers are discretized-gamma
  medians, for locating regions of different selective pressure. Codon
  frequencies and a global rate `R_global` are trainable; `kappa`,
  `omega_global` and the class transition probabilities are constants.
  Annotates `#=GC OMEGA_BIN` with `0`–`9` and `#=GC FRAME` with `123`. Used by
  the `ny-phylohmm-score` regression test.

[analyses/dnds-m0.eg and analyses/dnds-classes.eg](#analysis-grammars) also
build their codon models in Scheme, and count their codon frequencies in the
alignment with `xrate-codon-frequencies`.

## Grammars from published papers

These subdirectories hold grammars used in papers about `xrate` models.

### kosiol-holmes-goldman-2007/

The empirical codon model (ECM), estimated from alignments of vertebrate
genes: 61×61 reversible codon matrices over the DNA alphabet (terminals
`X1 X2 X3`), with the codon and amino acid of each rate in comments.
Reference: Kosiol C, Holmes I, Goldman N (2007), "An empirical codon model for
protein sequence evolution", Mol Biol Evol 24:1464–1479.

- [ecm-rest.eg](../grammars/kosiol-holmes-goldman-2007/ecm-rest.eg) — ECMrest,
  which allows only single-nucleotide changes (526 rates).
- [ecm-unrest.eg](../grammars/kosiol-holmes-goldman-2007/ecm-unrest.eg) —
  ECMunrest, which allows multiple-nucleotide changes (3532 rates). The file
  contains only the alphabet and the chain, with no `grammar` block, so
  `xrate` ignores the chain (it loads, but does nothing); wrap the chain in a
  grammar like that of ecm-rest.eg to use it (see
  [below](#grammars-that-fail-to-load)).

### heger-ponting-holmes-2009/

Codon models for estimating evolutionary rates of genes. Reference: Heger A,
Ponting CP, Holmes I (2009), "Accurate estimation of gene evolutionary rates
using XRATE, with an application to transmembrane proteins", Mol Biol Evol.

- [codonML.eg](../grammars/heger-ponting-holmes-2009/codonML.eg) — a
  Goldman–Yang-like codon model: rates for synonymous and nonsynonymous
  changes (`Rs`, `Rn`) and transitions and transversions (`Ri`, `Rv`), with
  nucleotide frequencies for each codon position fixed at 0.25
  (`const-pgroup`). It is written
  as a two-state HMM (labels `N` and `C` in `#=GC STATE`) whose states share
  all parameters.
- [codonML-transmembrane.eg](../grammars/heger-ponting-holmes-2009/codonML-transmembrane.eg)
  — the same HMM with a separate nonsynonymous rate in each state (`B0_Rn`,
  `B1_Rn`): an N-terminal region followed by a C-terminal region with a
  different dN/dS, for transmembrane proteins.

### demaio-et-al-2013/

Empirical codon models and empirical codon hidden Markov models (ecHMMs),
over the RNA alphabet (terminals `POS1 POS2 POS3`, annotating `#=GC Codon`).
The files are the supplementary grammars S1–S3 of De Maio N, Holmes I,
Schlötterer C, Kosiol C (2013), "Estimating empirical codon hidden Markov
models", Mol Biol Evol. **All three fail to load** with the current `xrate`:
they use `(/ 1.0 61)` and `(. Fwd CLASS)` where `xrate` expects the macros
`(&/ 1.0 61)` and `(&. Fwd CLASS)` (see
[below](#grammars-that-fail-to-load)). With that change they load and score
alignments.

- [S1.eg](../grammars/demaio-et-al-2013/S1.eg) — the classical ECM: 61 codon
  frequencies and 1830 free exchangeabilities, one for every pair of codons.
- [S2.eg](../grammars/demaio-et-al-2013/S2.eg) — the simplified ECM: free
  exchangeabilities for single-nucleotide changes (263), and four shared rates
  for double and triple changes, synonymous or not (`rsyndouble`,
  `rsyntriple`, `rnonsyndouble`, `rnonsyntriple`).
- [S3.eg](../grammars/demaio-et-al-2013/S3.eg) — the ecHMM
  `2omega-2cu-ecHMM`: four HMM states combining two codon-usage classes (codon
  frequencies) with two omega classes (multipliers of nonsynonymous rates),
  using the simplified-ECM exchangeabilities.

## Templates and generators

[grammars/generators/](../grammars/generators/) holds Perl scripts that write
grammars, the templates they fill in, and a Makefile for generating, training,
simulating from and re-estimating grammars. The scripts need the Perl modules
in `perl/` (`PERL5LIB=perl`; see [scripts](scripts.md)).

| File | What it is | Works with the current `xrate`? |
|---|---|---|
| [sn.pl](../grammars/generators/sn.pl), [sn.tmpl.eg](../grammars/generators/sn.tmpl.eg) | Template for a lineage-specific version of sn.eg (one set of parameters per node, plus a `DEFAULT` set); the script replaces the `==MUTATE(...)==` comment with the codon rate matrix. `-noself` omits the mutations to self. [sn.stk](../grammars/generators/sn.stk) is a codon alignment (Pfam PF00490) to train it on. | No: the template and the script use the old macro syntax (below). |
| [akaksgc.pl](../grammars/generators/akaksgc.pl), [akaksgc.tmpl.eg](../grammars/generators/akaksgc.tmpl.eg) | Template and script for the lineage-specific version of akaksgc.eg. | No: old macro syntax. |
| [codeml.pl](../grammars/generators/codeml.pl), [codeml.tmpl.eg](../grammars/generators/codeml.tmpl.eg) | Template and script for a lineage-specific CodeML f4x3 model: per-node nucleotide frequencies, rate `S`, and acceptance probabilities `k` (transversions) and `w` (nonsynonymous changes). It has no `DEFAULT` set, so it cannot be reduced to a single-model grammar like sn.eg. | No: old macro syntax. |
| [hky85.tmpl.eg](../grammars/generators/hky85.tmpl.eg) | HKY85 with the transition rate fixed at 1 and a length distribution (`extend`), for simulation. The Makefile makes `hky85.pl` a link to [cat.pl](../grammars/generators/cat.pl), so the "generated" grammar is a copy. | Yes. |
| [ka_ks.pl](../grammars/generators/ka_ks.pl) | Writes a codon phylo-HMM with one state for each combination of Ks and Ka/Ks (options `-ks`, `-ratio`, default `.1,5,2` and `.5,1,2`; `-params FILE` reuses trained rates), annotating `#=GC Ks` and `#=GC Ka/Ks`. | The script runs, but `xrate` rejects its output (below). |
| [phylohmmgenerator.pl](../grammars/generators/phylohmmgenerator.pl) | Writes a protein model with ten rate classes: the nullprot matrix scaled by `s1`...`s10`, with mixture weights `w1`...`w10`, annotating `#=GC ANNOT` with `A`–`J`. Reads `../nullprot.eg`, so run it in `grammars/generators/`; it runs `xrate` (from `PATH`) to format the result. | Yes (one harmless warning about `(parametric 1)`). |
| [noself.pl](../grammars/generators/noself.pl) | Run as a link `noself-NAME.pl`: runs `NAME.pl -noself NAME.tmpl.eg`. Only sn.pl accepts `-noself`. | Yes (with sn.pl's problem). |
| [cat.pl](../grammars/generators/cat.pl) | Copies its input to its output. | Yes. |
| [dummy.stock](../grammars/generators/dummy.stock) | A two-sequence alignment with tree `(x:1,y:1)root`, used to expand the templates' tree macros. | — |

To generate a grammar from a template by hand (here with the scripts fixed as
described below):

```sh
cd grammars/generators
perl sn.pl sn.tmpl.eg > sn.eg                       # lineage-specific grammar
xrate -g sn.eg -s ../../tests/data/codon.stk        # use it with an alignment that has a tree
```

The [Makefile](../grammars/generators/Makefile) has pattern rules for these
steps:

- `make X.eg` runs `perl X.pl X.tmpl.eg > X.eg`.
- `make ../X.eg` (e.g. `make ../sn.eg`) expands `X.eg` on `dummy.stock` with
  `xrate -x`, keeps the `DEFAULT` chain and drops the per-node chains,
  renaming `HYBRID` to `COD`: this is how [sn.eg](../grammars/sn.eg) and
  [akaksgc.eg](../grammars/akaksgc.eg) were made.
- `X.trained.eg`, `X.sim1.stk`, `X.sim10.stk`, `X.imp10.eg`, `X.cmp.sxpr`,
  `X.digest`, `X.100reps` train a grammar on `X.stk`, simulate alignments from
  the trained grammar, re-estimate the parameters from the simulations, and
  compare them (with `perl/compareParams.pl`). The default target is
  `sn.sim10.stk`.

`make -C grammars/generators -n` lists the commands. None of the default
pipeline runs with the current repository:

1. The templates use the macro syntax of older versions of `xrate`:
   `(. A B)` for `(&. A B)`, `(/ 1 #TOKENS)` for `(&/ 1 &TOKENS)`; and sn.pl,
   akaksgc.pl and codeml.pl write `(. NAME_ NODE)` (in `sub branch_var`), and
   sn.pl writes `(# x)` for `(const x)` (in `sub inert`). `xrate` rejects the
   result ("An atom was encountered where I expected to find the tag of a
   two-element (tag value) list"). With these replaced, all three generated
   grammars load and score `tests/data/codon.stk`, and `make ../sn.eg`
   reproduces sn.eg.
2. The training and simulation rules run commands through `tcsh` and
   `dartlog.pl` (in `perl/`), which must be on `PATH`, and the simulation rules
   call a simulator, `simgram`, that is not part of this repository.
   `compareParams.pl` is in `perl/`; the plotting rules need `fields` and
   `xgraph`.
3. ka_ks.pl builds its grammar with `perl/PhyloGram.pm`, which writes obsolete
   syntax: rate parameters as bare `(NAME VALUE)` pairs inside `params`, and
   nonterminals whose names end in `'` (the old post-emission suffix), which
   `xrate` rejects ("Symbol (ka.05_ks.1') unknown").

Generated files should not be written into `grammars/` without updating
`tests/grammars/expected.txt` (`tests/run-tests.pl --update grammars`).

## Grammars that fail to load

These grammars fail with the current `xrate`, with or without an alignment;
`tests/grammars/expected.txt` records them with `exit=1`. Each fix has been
checked on a copy of the grammar: with it, the grammar loads and scores a
suitable alignment.

| Grammar | Error | Cause | Fix |
|---|---|---|---|
| [irrev.eg](../grammars/irrev.eg) | `Alphabet 'DNA' does not contain token 'u'` | Copied from an RNA grammar: lines 32, 37, 40 and 43–46 use the state `u`, but the alphabet's tokens are `a c g t` (`u` is only an `extend` alias, which cannot be a chain state). | Replace `(u)` with `(t)` on those lines; rename the grammar (line 22, `(name rev)`) to `irrev`. |
| [dna_symmetric_gapsub.eg](../grammars/dna_symmetric_gapsub.eg) | `Alphabet 'GappedDNA' does not contain token 'u'` | The alphabet's tokens are `a c g t _` (line 6), but its `extend` rules (lines 12, 13, 16, 18, 20–22, 24) and the chain (lines 82–107) use `u`. | Make the alphabet RNA-based: `(token (a c g u _))`, `(complement (u g c a _))` (lines 6–7) and `(extend (to t) (from u))` instead of `(extend (to u) (from t))` (line 14). Also drop `(gaps-ok)` from the `nonterminal` declaration at line 35 (not allowed there; ignored with a warning). Run with `-gc -.` so that `_` is a character. |
| [exon.eg](../grammars/exon.eg) | `Undefined parameter or malformed expression: XMN` | Lines 131–132 and 213–214 use `XMN` and `XME`; the parameters declared at line 15 are `xMN` and `xME`. | Change `XMN` to `xMN` and `XME` to `xME`. Also change `min-len` and `max-len` (lines 86, 101, 115, 128, 168, 183, 197, 210) to `minlen` and `maxlen`; as written they are ignored with a warning. |
| [rgene.eg](../grammars/rgene.eg) | `Not a non-negative numeric constant: pNull` | The rule probabilities are parameter names (`pNull`, ...), declared at line 4679, but the grammar lacks the `(parametric)` flag, without which `prob` must be a number. | Add `(parametric)` after `(name rgene)` (line 22). Also remove the duplicate rule `Inter* -> end` with `(prob 0.25)` at line 4704; the rule at line 4709 (`pEnd`) replaces it. |
| [template.eg](../grammars/template.eg) | `Undefined parameter or malformed expression: lambda` | Written before the macros were implemented: `foreach-branch` (lines 33 and 56) lacks the `&` prefix, so it is not expanded; the rate `lambda` used by chain `Y` (lines 104–115) is never declared. The `T-` nonterminals are unreachable. | Use `&foreach-branch`; add `(parametric)` and `(rate (lambda 1))` after `(name nullrna)` (line 30). Needs an alignment with a tree. |
| [demaio-et-al-2013/S1.eg](../grammars/demaio-et-al-2013/S1.eg), [S2.eg](../grammars/demaio-et-al-2013/S2.eg) | `In SExpr (/ 1.0 61): I was expecting this to be an atomic expression` | Parameter values are written `(/ 1.0 61)` (S1, S2 from line 3822) and `(/ 1.0 60)`, and names `(. Fwd CLASS)` (13 places, from line 28): plain lists, not macros. | Replace every `(/ ` with `(&/ ` and every `(. ` with `(&. ` (or write the numbers, 0.0163934 and 0.0166667). |
| [demaio-et-al-2013/S3.eg](../grammars/demaio-et-al-2013/S3.eg) | `In saaaaac (/ 1.0 60): This does not look like a rate parameter declaration` | As S1: `(/ 1.0 60)` from line 7890, and 7473 uses of `(. ...)` from line 34. | As S1. |
| [generators/sn.tmpl.eg](../grammars/generators/sn.tmpl.eg), [akaksgc.tmpl.eg](../grammars/generators/akaksgc.tmpl.eg), [codeml.tmpl.eg](../grammars/generators/codeml.tmpl.eg) | `An atom was encountered where I expected to find the tag of a two-element (tag value) list` | Templates, not meant to be loaded directly (the rate matrix is missing), and written in the old macro syntax: `(. ...)`, `(/ 1 #TOKENS)`. | See [Templates and generators](#templates-and-generators). |

These grammars load, but not as intended:

| Grammar | Problem | Fix |
|---|---|---|
| [kosiol-holmes-goldman-2007/ecm-unrest.eg](../grammars/kosiol-holmes-goldman-2007/ecm-unrest.eg) | No `grammar` block: the chain (lines 10–3606) is at top level, and `xrate` silently ignores it. | Wrap the chain in `(grammar (name EmpiricalCodonModelUnrestricted) ...)` with the four `transform` rules of ecm-rest.eg (lines 17–24 there). |
| [prot4.eg](../grammars/prot4.eg) | The second grammar, `nullprot` (from line 1568), scores −1.4e100 bits after `prot4` has annotated `State`. | Delete the second grammar, or remove its `annotate` clause. |

These grammars need an alignment, and fail without one: ancestral_gc.eg,
ancestral_gc3.eg, ancestral_codon_bias.eg and analyses/lineage-acceleration.eg
(tree macros), site_specific.eg and site_specific_protein.eg (`&COLUMNS`).

`grammars/library.json` records which grammars load: it is written by
`tests/tools/grammar-library.py`, which expands each grammar against an
alignment and keeps those that succeed and declare a grammar block, with the
error that stopped each of the rest. The JBrowse plugin offers that list for
training. Regenerate it with `make grammar-library` after adding or changing
a grammar.

## Presets and tests

The built-in presets (`-p`, see the [command-line reference](xrate.md)) are
compiled into `xrate`; these files hold the same or similar models.

| Preset | Grammar file |
|---|---|
| `rev` | [rev.eg](../grammars/rev.eg) (same model, different initial rates) |
| `irrev` | [irrev.eg](../grammars/irrev.eg) (intended; fails to load) |
| `dinuc` | [dinuc.eg](../grammars/dinuc.eg) (preset chain is `irrev`, file's is `rev`) |
| `codon` | [codon.eg](../grammars/codon.eg) (rule probabilities differ slightly; the preset also has `Start -> end`) |
| `aa` | [nullprot.eg](../grammars/nullprot.eg) |
| `aa2`, `aa3`, `aa4` | none ([prot3.eg](../grammars/prot3.eg) and [prot4.eg](../grammars/prot4.eg) are phylo-HMMs, not hidden-class models) |
| `pfold` | [pfold.eg](../grammars/pfold.eg) (rule probabilities differ slightly; the preset labels unpaired columns `_`) |

The `grammars` test suite ([../tests/README.md](../tests/README.md)) loads
and expands every grammar in `grammars/`, including the subdirectories, with
and without `tests/data/tree.stk`. These grammars are also used by
regression tests (`tests/regression/cases`):

| Grammar | Regression tests |
|---|---|
| [hky85.eg](../grammars/hky85.eg) | `hky85-train` |
| [jukescantor.eg](../grammars/jukescantor.eg) | `nj-branch-lengths`, `nj-no-tree` |
| [pfold.eg](../grammars/pfold.eg) | `pfold` |
| [conservation_phylohmm.eg](../grammars/conservation_phylohmm.eg) | `conservation-phylohmm` |
| [ncRnaDualStrand.eg](../grammars/ncRnaDualStrand.eg) | `dualstrand`, `dualstrand-basepair` |
| [autodiscgamma.eg](../grammars/autodiscgamma.eg) | `autodiscgamma` |
| [nielsen-yang.eg](../grammars/nielsen-yang.eg) | `nielsen-yang-score`, `nielsen-yang-train` |
| [ny_phylohmm.eg](../grammars/ny_phylohmm.eg) | `ny-phylohmm-score` |
| [analyses/](../grammars/analyses/) | `analysis-neutral-train`, `analysis-conservation`, `analysis-lineage`, `analysis-dnds-m0`, `analysis-dnds-classes`, and the `analyses` suite (validation by simulation) |

## Checking the grammars

To check one grammar, expand it with and without an alignment and score an
alignment of the right kind:

```sh
xrate -g grammars/hky85.eg -x expanded.eg -noa              # load and expand, no alignment
xrate -g grammars/hky85.eg -x expanded.eg -noa tests/data/tree.stk
xrate -g grammars/hky85.eg -s tests/data/tree.stk           # DNA
xrate -g grammars/codon.eg -s tests/data/codon.stk          # codons
xrate -g grammars/pfold.eg -s data/xrate/Purine.stock       # RNA
tests/run-tests.pl grammars                                 # every grammar
```

`tests/data/tree.stk` has four DNA sequences and a tree,
`tests/data/codon.stk` 15 codons, and `data/xrate/Purine.stock` and
`data/xrate/Lysine.stock` are RNA (riboswitch) alignments with a structure.
There is no protein alignment in `data/` or `tests/data/`; the protein
grammars above were checked with
`python/XGram/data/pf00017_withtree.stk` (a Pfam SH2-domain alignment with a
tree). Every grammar not listed in
[Grammars that fail to load](#grammars-that-fail-to-load) scores such an
alignment; the slowest, site_specific_protein.eg and ancestral_gc3.eg, take
about 10 seconds.

Some grammars print messages while loading. These are harmless:

- `Macro shorthand (&. ARGS) can be confusing; consider (&cat ARGS) instead`
  (and likewise for `&+`, `&/`, `&?`, ...): advice to use the long names of
  the macros.
- `the following does not look like a TerminalList: ()`: an empty list left by
  a conditional macro such as `(&? (&= SRC DEST) () ...)`; ignored.
- `the following does not look like a ChainProperty: (hidden-class ...)`:
  printed for every hidden-class chain, including those `xrate` writes itself;
  the hidden class is read correctly.
- `does not look like a GrammarProperty: (observed-counts)` (pfold-mix80*):
  count blocks from an older `xrate`, ignored.
- `(update-policy parametric)` as a GrammarProperty (cpg-*.eg, line 29 or 31):
  misplaced, ignored; the chain declares its own policy.
- `(gaps_ok)` as a RuleProperty (cpg-gapped-dinuc-r8p25.eg, line 69): a typo
  for `gaps-ok`, ignored.
- `alphabet character '_' is also a gap character` (or `'-'`): the alphabet
  uses a default gap character as a residue; set the gap characters with
  `-gc`, as noted in the entries above.
- `Consider adding the following line to your grammar ... (fold-string-tag
  SS_cons)`: a `#=GC SS_cons` line in the input constrains the parse; the tag
  makes that faster.
- `Initializing: codon ...`, `Generating column ...`: `&warn` progress
  messages written by the grammar.
