# Reference annotations

The CDS features of each reference genome, as GFF3, written from the GenBank
flatfiles in `..` by `tests/tools/gbk-to-gff3.py`. The aligner reads these to
make its gap penalties frame-aware: a gap inside a coding sequence costs less
at a codon boundary than out of frame.

The ranges and the strand are all that reaches the aligner, so that is all
these carry. Each CDS has its own `ID`, and the spans of a `join()` share it,
which is how GFF3 writes a feature with several locations. `Name` is the gene,
which several CDSes may share: ebolavirus writes GP, sGP and ssGP under one
gene name and one locus tag, and SARS-CoV-2 writes ORF1a inside ORF1ab. They
are separate CDSes with separate reading frames, and grouping them by name
would run one frame on into the next.

| reference | CDSes | spans |
| --- | --- | --- |
| `aav2` | 9 | 11 |
| `ebolavirus-zaire-mayinga` | 9 | 11 |
| `hiv-1-hxb2` | 8 | 10 |
| `hiv-1-refseq` | 10 | 14 |
| `poliovirus-1-mahoney` | 1 | 1 |
| `sars-cov-2-wuhan-hu-1` | 12 | 13 |

More spans than CDSes is the programmed frameshift: HIV-1 *gag-pol*,
SARS-CoV-2 ORF1ab, and the spliced transcripts of AAV2.
