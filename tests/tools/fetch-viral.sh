#!/bin/bash
# Fetch the reference genomes of the test corpus from NCBI, with their
# annotations. No contact details are sent: NCBI asks automated clients for a
# tool name, which is given, and an email, which is deliberately omitted.
set -u
E=https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi
TOOL=xrate-jbrowse-corpus
cd /home/user/dart/data/viral
fetch () {  # $1 accession  $2 local basename
  for fmt in gb fasta; do
    ext=gbk; [ $fmt = fasta ] && ext=fa
    curl -sS --fail --max-time 120 \
      "$E?db=nuccore&id=$1&rettype=$fmt&retmode=text&tool=$TOOL" -o "$2.$ext" \
      || { echo "FAILED $1 $fmt"; return 1; }
    sleep 1                      # NCBI allows 3 requests a second; stay well under
  done
  printf '%-26s %-14s %8s bytes gbk  %8s bytes fa\n' "$2" "$1" \
    "$(stat -c%s "$2.gbk")" "$(stat -c%s "$2.fa")"
}
fetch NC_002058.3 poliovirus-1-mahoney
fetch NC_045512.2 sars-cov-2-wuhan-hu-1
fetch NC_001802.1 hiv-1-refseq
fetch K03455.1    hiv-1-hxb2
fetch NC_002549.1 ebolavirus-zaire-mayinga
fetch NC_001401.2 aav2
