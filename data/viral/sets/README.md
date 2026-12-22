# Comparative sets

One multi-FASTA per set, built by `tests/tools/fetch-viral-sets.sh` from the
accessions pinned in `accessions.tsv`. The accessions are pinned rather than
searched so that the corpus is the same every time it is built: a live NCBI
query returns a different answer as RefSeq grows, which is no basis for a
figure in a paper.

| set | n | length | the feature it is for |
| --- | --- | --- | --- |
| `enterovirus` | 10 | 7,099–7,440 | the poliovirus 2C *cis*-acting replication element |
| `betacoronavirus` | 10 | 29,276–31,357 | the SARS-CoV-2 3' UTR pseudoknot, Rfam RF00507 |
| `filovirus` | 10 | 18,300–19,114 | the ebolavirus GP editing site |
| `lentivirus` | 4 | 9,181–10,359 | the HIV-1 Rev response element and the *gag-pol* frameshift |
| `dependoparvovirus` | 8 | 4,286–4,857 | the AAV2 inverted terminal repeats; the negative control |

## Reading frames

`gbk/` holds the GenBank flatfile of every accession, fetched by
`tests/tools/fetch-viral-cds.sh`, one file per accession. These carry each
member's own curated CDS features, and so its reading frames.

They are what an inferred reading frame is scored against. The alignments in
`../alignments/` cannot serve: an aligner produced them, so agreement with one
measures agreement with that aligner rather than accuracy. The CDS features are
independent of every aligner.

Two kinds of annotated frameshift are in these records, both as a `join()`.
Seven records join spans that skip exactly one base, which is how a deposited
base outside the reading frame is recorded, among them every filovirus GP
editing site. Nineteen join spans that overlap by one base, repeating it: the
programmed ribosomal frameshift of every coronavirus ORF1ab and every
lentivirus *gag-pol*. Anything reading these features needs to expect both.

Each set spans a genus or a species group rather than strains of one virus.
Strains are nearly identical and so carry almost no substitutions to learn
from; these ranges are the ones over which the features above are reported to
be conserved.

## How divergent they are, and what follows

Measured as the Jaccard overlap of 11-mers between every pair in a set:

| set | median | min | max |
| --- | --- | --- | --- |
| `betacoronavirus` | 0.013 | 0.009 | 0.539 |
| `dependoparvovirus` | 0.020 | 0.012 | 0.416 |
| `enterovirus` | 0.008 | 0.003 | 0.078 |
| `filovirus` | 0.007 | 0.006 | 0.073 |
| `lentivirus` | 0.012 | 0.009 | 0.015 |

A median near 0.01 is about what 65–70% nucleotide identity gives, since an
11-mer survives at identity *p* with probability *p*¹¹. Two consequences for
the alignment work.

**Coding regions have to be aligned as protein and the codons threaded back.**
At this divergence a nucleotide aligner has little signal to work with, while
the encoded proteins are still comfortably alignable. This is the order the
design document already sets out, and these numbers are why.

**The structural features are not all in coding regions**, and for those —
the coronavirus 3' UTR pseudoknot above all — protein alignment does not
help. Those need either a closer set or a structure-aware aligner. The
widest pairs in each set are the ones to watch: `bovine-enterovirus` against
`rhinovirus-C` shares 0.003, which is noise.

The maxima show each set also contains close pairs, such as the two SARS
coronaviruses at 0.539, so a set can be subsetted to a closer group rather
than refetched.
