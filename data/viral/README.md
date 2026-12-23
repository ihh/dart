# Viral reference genomes

The test corpus for the JBrowse analyses. Each genome is here as a GenBank
flatfile, for the CDS features and the reading frames, and as FASTA.

| file | accession | length | what it is for |
| --- | --- | --- | --- |
| `poliovirus-1-mahoney` | NC_002058.3 | 7,440 | the 2C *cis*-acting replication element |
| `sars-cov-2-wuhan-hu-1` | NC_045512.2 | 29,903 | the 3' UTR pseudoknot, Rfam RF00507 |
| `hiv-1-refseq` | NC_001802.1 | 9,181 | the Rev response element, and the *gag-pol* frameshift |
| `hiv-1-hxb2` | K03455.1 | 9,719 | HXB2, the coordinate reference the HIV literature uses |
| `ebolavirus-zaire-mayinga` | NC_002549.1 | 18,959 | the GP editing site |
| `aav2` | NC_001401.2 | 4,679 | the inverted terminal repeats; the negative control |

AAV2 is the control: it is a DNA virus with no RNA structure to find in the
coding regions, so an analysis that reports structure there is reporting
noise.

Fetched from NCBI with `eutils`, by `tests/tools/fetch-viral.sh`.

These are the references only. The related genomes the analyses are run
against are in `sets/`, the alignments of each set to its reference in
`alignments/`, and the CDS features of each reference, as GFF3 for the
aligner, in `annotations/`.

The aligner that this corpus was assembled for now lives in `ihh/frameup`,
which carries its own copy of the corpus and of the staging scripts in
`tests/tools/`. The copies here remain the ones xrate's own tests use.
