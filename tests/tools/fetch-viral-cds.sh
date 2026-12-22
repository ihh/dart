#!/bin/bash
# Fetch the CDS annotation of every accession in data/viral/sets/accessions.tsv
# as a GenBank flatfile, into data/viral/sets/gbk/. These carry each set
# member's own curated reading frames, which is what an aligner's inferred
# frames are scored against: the alignments in data/viral/alignments/ were
# produced by an aligner, so they measure agreement with it rather than
# accuracy. NCBI asks automated clients for a tool name, which is given; no
# contact details are sent. Re-running overwrites the files and gives the same
# bytes, because the accessions are pinned and versionless RefSeq records are
# stable.
set -u
E=https://eutils.ncbi.nlm.nih.gov/entrez/eutils
TOOL=xrate-jbrowse-corpus
cd "$(dirname "$0")/../.."
TSV=data/viral/sets/accessions.tsv
OUT=data/viral/sets/gbk
mkdir -p "$OUT"

# NCBI allows three requests a second without an API key, and answers 429 when
# it decides otherwise; back off and try again rather than lose the record.
fetch_gbk () {
  local acc=$1 delay=3 try
  for try in 1 2 3 4 5; do
    if curl -sS --fail --max-time 180 --get "$E/efetch.fcgi" \
         --data-urlencode "db=nuccore" --data-urlencode "id=$acc" \
         --data-urlencode "rettype=gbwithparts" --data-urlencode "retmode=text" \
         --data-urlencode "tool=$TOOL" </dev/null 2>/dev/null
    then return 0; fi
    sleep $delay; delay=$((delay * 2))
  done
  return 1
}

status=0
while read -r set acc label; do
  [ -z "${acc:-}" ] && continue
  out=$OUT/$acc.gbk
  if [ -s "$out" ]; then
    echo "have   $acc ($set/$label)"
    continue
  fi
  if fetch_gbk "$acc" > "$out.part"; then
    mv "$out.part" "$out"
    printf 'fetched %s (%s/%s): %s CDS\n' "$acc" "$set" "$label" \
      "$(grep -c '^     CDS  ' "$out")"
  else
    rm -f "$out.part"
    echo "FAILED $acc ($set/$label)" >&2
    status=1
  fi
  sleep 0.4
done < <(grep -v '^#' "$TSV")

exit $status
