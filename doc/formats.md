# File formats

`xrate` reads alignments in Stockholm format, with phylogenetic trees in
Newick format embedded in them, and writes annotated Stockholm alignments.
Annotation can also be written as GFF and wiggle tracks. This page
describes these formats as `xrate` reads and writes them. Grammar files
(`.eg`) are described in [grammar format](grammar-format.md).

## Contents

- [Stockholm](#stockholm)
  - [Layout](#layout)
  - [Markup lines](#markup-lines)
  - [How `xrate` reads Stockholm](#how-xrate-reads-stockholm)
  - [Markup that `xrate` uses](#markup-that-xrate-uses)
  - [Markup that `xrate` writes](#markup-that-xrate-writes)
- [Newick](#newick)
- [FASTA](#fasta)
- [GFF](#gff)
- [Wiggle](#wiggle)

## Stockholm

Stockholm is the multiple alignment format of Pfam and Rfam. It carries
per-file, per-column, per-sequence and per-residue annotation alongside the
alignment, which is how `xrate` gets trees from its input and how it reports
its predictions.

### Layout

```text
# STOCKHOLM 1.0
#=GF NH ((human:0.1,chimp:0.12)hc:0.05,(mouse:0.3,rat:0.28)mr:0.07)root;
#=GF DE A small example
human  acgtacgtaatgcgtacgatgcagctagcatgcatcgatcgaatgc
chimp  acgtacgtaatgcgtacgatgcagctagcatgcatcgatcgaatgc
mouse  acgtatgtaatgcgcacgatgcagttagcatgcatcgattgaatgc
rat    acgtatgtaatgcgcacgatgaagttagcatgcgtcgattgaatgc
//
```

- The header line `# STOCKHOLM 1.0` begins an alignment.
- Each alignment row is a sequence name, whitespace, and the gapped
  sequence. Names may not contain whitespace or start with `#`; the
  sequence may not contain whitespace.
- A long alignment may be split into blocks: rows with the same name are
  joined in the order they appear, and `#=GC` and `#=GR` lines are joined
  in the same way.
- A line containing only `//` ends the alignment. A file may contain any
  number of alignments, one after another.

### Markup lines

| Line | Scope | Example |
|---|---|---|
| `#=GF TAG TEXT` | the whole alignment | `#=GF NH (a:0.1,b:0.2);` |
| `#=GC TAG DATA` | each column | `#=GC SS_cons ..<<<..>>>..` |
| `#=GS SEQ TAG TEXT` | one sequence | `#=GS human DE Homo sapiens` |
| `#=GR SEQ TAG DATA` | each residue of one sequence | `#=GR human SS ..<<<..>>>..` |

`TEXT` is the rest of the line and may contain spaces; `DATA` is a single
word with one character per column. Tags are case-sensitive.

### How `xrate` reads Stockholm

The parser (`src/seq/stockholm.cc`) is lenient:

- The `# STOCKHOLM 1.0` header is optional.
- `#=GF` lines are kept in order, and a tag may be repeated.
- A repeated `#=GS` line for the same sequence and tag replaces the earlier
  one.
- Any other line that is not blank and cannot be parsed, including a plain
  `# comment`, a `#=GF` line with no text, or a `#=GC` line whose data
  contains spaces, is skipped with a warning:

  ```text
  Warning: couldn't parse the following alignment input line: "# a comment"
  ```

- Rows shorter than the longest row are padded with gaps.
- `-`, `.` and `_` are gaps (change this with `-gc`). In the output, all gaps
  are written as `-`.
- Residues are matched to the grammar's alphabet case-insensitively, and
  written back in their original case. Characters that are not in the
  alphabet are replaced with a warning; see
  [grammar format](grammar-format.md#degenerate-characters-wildcards-and-unknown-characters).
- An alignment with no rows (such as a header followed directly by `//`)
  stops the reading of the file, and any later alignments are ignored.

Each alignment's name, used in log messages and in GFF and wiggle output,
is its `#=GF ID` if present, otherwise its `#=GF AC`, otherwise
`AlignmentN` for the *N*th alignment of the input.

### Markup that `xrate` uses

**`#=GF NH`: the tree.** The phylogeny relating the sequences, in
[Newick](#newick) format. If there are several `#=GF NH` lines, their text
is joined to form one tree, so a long tree can be split over several lines:

```text
#=GF NH ((a:0.1,b:0.1)
#=GF NH :0.2,c:0.3);
```

Tree nodes are matched to alignment rows by name:

- A row whose name is a leaf of the tree is an observed sequence.
- A row whose name is an internal node of the tree is an observed ancestral
  sequence, and contributes to the likelihood.
- A tree node with no matching row (leaf or internal) is unobserved.
- A row whose name is not in the tree is ignored, with a warning, unless
  `-at` is given, which adds it to the tree.

A row and the node it belongs to need not spell the name the same way. Stockholm
rows conventionally carry the subsequence coordinates, as in `human/1-46`, where
the tree names the sequence alone; either name may carry a trailing
`/START-END`, and the two still match. Two rows whose names differ only in those
coordinates name no node between them, and `xrate` stops rather than choose one.

If an alignment has no `#=GF NH` line, `xrate` estimates a tree by BIONJ (or
by neighbour-joining, with `-njv`) and optimizes its branch lengths, with a
warning (see the [tree estimation options](xrate.md#tree-estimation)). `xrate` replaces the
`#=GF NH` line in its output when it estimates or changes a tree.

**`#=GC` rows named in the grammar: constraints.** If the grammar annotates
a row (for example `(annotate (row PFOLD) ...)` in
[grammars/pfold.eg](../grammars/pfold.eg)) and the input alignment already
has a `#=GC` line with that tag, only parses consistent with it are
allowed, in annotation (CYK and Inside–Outside) and in training. The
character `.` in such a line is a wildcard that matches any label. This is
how a grammar can be trained on alignments whose structure is known. For
example, when the consensus structure of `data/xrate/Purine.stock` is
supplied as a `#=GC PFOLD` line, its `pfold` log-likelihood changes from
−4744.17 to −4822.89 bits. When `xrate` annotates such an alignment, it fills in only
the wildcard positions of the existing line.

**`#=GS SEQ TAG LABEL`: branch-specific models.** A
[hybrid chain](grammar-format.md#hybrid-chains) whose row is `TAG` uses, on
the branch leading to node `SEQ`, the component chain labelled `LABEL`.
`SEQ` may be an internal node of the tree. For example,
`tests/data/hybrid.stock` contains

```text
# STOCKHOLM 1.0
#=GF NH               (A:1,(B:1,C:1)D:1)root;
#=GS A HLABEL Y
A   AGGG
...
```

and `tests/data/hybrid.eg` defines a hybrid chain with
`(row HLABEL)` and components labelled `X` and `Y`.

All other markup is passed through unchanged. The `#=GF` lines that
`xrate` writes (below) are added to the existing lines, so running `xrate`
on its own output produces duplicate `SC_`, `GFF` and `WIG` lines.

### Markup that `xrate` writes

| Line | Written with | Content |
|---|---|---|
| `#=GF NH TREE` | always | The tree, reformatted; estimated or changed by `-nj` (alignments without a tree), `-obl`, `-e` and `-at` |
| `#=GF SC_max_GRAMMAR SCORE bits` | any annotation | Log2-likelihood of the CYK parse |
| `#=GF SC_sum_GRAMMAR SCORE bits` | `-s` | Log2-likelihood summed over all parses (Inside) |
| `#=GC ROW LABELS` | a grammar with `annotate` clauses | Labels of the CYK parse |
| `#=GC PC_GRAMMAR DIGITS` | `-c` | Posterior probability of the CYK parse at each column: digit *d* means at least *d*/10 |
| `#=GF GFF FIELDS` | `-c`, `-pp`, or a grammar with `gff` declarations | [GFF](#gff) lines, unless `-gff FILE` is given |
| `#=GF WIG LINE` | a grammar with `wiggle` blocks | [Wiggle](#wiggle) lines, unless `-wig FILE` is given |
| `#=GR NODE ancrec_CYK_MAP SEQ` | `-ar` | Maximum a posteriori ancestral sequence of each internal node (and leaf), given the CYK parse |
| `#=GR NODE ancrec_CYK_MAP_PP DIGITS` | `-ar` | Its posterior probability: digit *d* means about *d*/10, `+` at least 0.95 |
| `#=GS NODE ancrec_CYK_MAP_PP TEXT` | `-arpp` | Posterior probabilities of the alternative residues of each node, one line per node and parse node, such as `Nonterm S columns (6) P(c)=0.630252 P(t)=0.353197` |
| `#=GR SEQ ROW CLASSES` | `-hc` | Most probable hidden class of each residue, for chains with hidden classes; `ROW` is the chain's class row |

Internal nodes without names are written as `A::B`, the common ancestor of
the leaves `A` and `B`; trees estimated by neighbour-joining name them
`node_N`. Trees are written on one line, with branch lengths to 10 decimal
places. See the [command-line reference](xrate.md#examples) for examples of
each kind of output.

## Newick

Trees use the Newick ("New Hampshire") format: nested, comma-separated
lists of nodes in parentheses, each node optionally followed by a name and
by `:` and a branch length, the whole tree ending with `;`.

```text
((human:0.1,chimp:0.12)hc:0.05,(mouse:0.3,rat:0.28)mr:0.07)root;
```

The parser (`src/tree/phylogeny.cc`) accepts:

- whitespace (including line breaks) anywhere between tokens;
- names made of any characters except whitespace, `:`, `,`, `(`, `)` and
  `;`, on leaves (required) and internal nodes (optional);
- branch lengths in decimal or exponent notation (`1e-2`);
- missing branch lengths, which become the minimum branch length (`-bmin`,
  default 0.0001);
- nodes with any number of children.

It does not accept, or does not interpret:

- a branch length on the root: `(a:0.1,b:0.2):0.0;` gives
  `ERROR: Expected a semicolon`;
- a missing final `;` (the same error);
- leaves without names (`ERROR: Leaf nodes must have a name`);
- quoted names: quotes are kept as part of the name, so `'human'` does not
  match the row `human`;
- underscores, which are not converted to spaces;
- comments in square brackets. A comment directly after a branch length is
  ignored; elsewhere it becomes part of a node name.

Alignment rows are matched to tree nodes by exact name. The `A::B` form
that `xrate` uses in its output for unnamed internal nodes is not
recognized in input.

## FASTA

`xrate` does not read FASTA. Given a FASTA file, it warns that it cannot
parse each line, then exits with status 0 without output. Convert aligned
FASTA to Stockholm with `perl/fasta2stockholm.pl`, and back with
`perl/stockholm2fasta.pl` (see [scripts](scripts.md)):

```sh
perl/fasta2stockholm.pl alignment.fa > alignment.stk
```

`fasta2stockholm.pl` requires all sequences to have the same length.

## GFF

GFF (General Feature Format, version 2) lists features as nine
tab-separated fields. `xrate` writes one line for each annotated
subsequence: each node of the CYK parse (`-c`, or a grammar with `gff`
declarations) or each nonterminal and subsequence whose posterior
probability exceeds `-mpp`, default 0.001 (`-pp`). Without `-gff FILE`
they are written into the alignment as `#=GF GFF` lines; with it they go
to `FILE`, for all alignments.

| Field | Content |
|---|---|
| 1 seqname | the alignment's name (see [above](#how-xrate-reads-stockholm)) |
| 2 source | the `source` from the `gff` declaration, otherwise the grammar's name |
| 3 feature | the nonterminal's name, or the `type` from its `gff` declaration |
| 4 start | first column, counting from 1 |
| 5 end | last column (inclusive) |
| 6 score | log2 posterior probability if it was computed, otherwise the CYK log2-likelihood |
| 7 strand | from the `gff` declaration, otherwise `.` |
| 8 frame | from the `gff` declaration, otherwise `.` |
| 9 group | `ID=N` and, where computed, `lgPost`, `lgInside` and `lgCYK` (log2 values); `inCYKParse=1` marks `-pp` lines that are nodes of the CYK parse |

Coordinates are alignment columns, not positions in any one sequence.
Example (from a grammar with `(gff (strand +) (type ncRNA))` in a
nonterminal declaration, run with `-c`):

```text
Alignment1	ncRnaDualStrand	ncRNA	1	25	0	+	.	ID=72;lgCYK=-91.2276;lgInside=-88.412;lgPost=0
```

`-gff FILE` is accepted only if the grammar declares `gff` output; see
[gff](grammar-format.md#gff).

## Wiggle

A grammar's `wiggle` blocks define numeric tracks: the value at a column
is a weighted sum of the posterior probabilities that it was emitted by
given nonterminals or pseudoterminals (see
[wiggle tracks](grammar-format.md#wiggle-tracks)). Each
track is written in the UCSC wiggle `fixedStep` format, with the alignment
name as the chromosome and one value per alignment column:

```text
track type=wiggle_0 name=Conservation
fixedStep chrom=Alignment1 start=1 step=1
7.57177
7.70891
...
```

Without `-wig FILE` these lines are written into the alignment as
`#=GF WIG` lines. With it they go to `FILE`, which holds the tracks of
every alignment and grammar, in turn.

The first value is for column 1 (`start=1`), as in the UCSC specification.
Versions of `xrate` before December 2026 wrote `start=0` for the same
values, and wrote only the last alignment's tracks to a `-wig` file.
