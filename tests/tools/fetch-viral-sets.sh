#!/bin/bash
# Build the comparative sets named in data/viral/sets/accessions.tsv, one
# multi-FASTA per set, with each sequence renamed to its label. NCBI asks
# automated clients for a tool name, which is given; no contact details are
# sent. Re-running overwrites the sets and gives the same bytes, because the
# accessions are pinned and versionless RefSeq records are stable.
set -u
E=https://eutils.ncbi.nlm.nih.gov/entrez/eutils
TOOL=xrate-jbrowse-corpus
cd "$(dirname "$0")/../.."
TSV=data/viral/sets/accessions.tsv

# NCBI allows three requests a second without an API key, and answers 429 when
# it decides otherwise; back off and try again rather than lose the record.
fetch_fasta () {
  local acc=$1 delay=3 try
  for try in 1 2 3 4 5; do
    if curl -sS --fail --max-time 120 --get "$E/efetch.fcgi" \
         --data-urlencode "db=nuccore" --data-urlencode "id=$acc" \
         --data-urlencode "rettype=fasta" --data-urlencode "retmode=text" \
         --data-urlencode "tool=$TOOL" </dev/null 2>/dev/null
    then return 0; fi
    sleep $delay; delay=$((delay * 2))
  done
  return 1
}

status=0
for set in $(grep -v '^#' $TSV | cut -f1 | sort -u); do
  out=data/viral/sets/$set.fa
  : > "$out"
  while IFS=$'\t' read -r s acc label; do
    [ "$s" = "$set" ] || continue
    if seq=$(fetch_fasta "$acc"); then
      printf '>%s %s\n' "$label" "$acc" >> "$out"
      # fold does not end its last line, so add the newline the next header needs
      printf '%s' "$seq" | tail -n +2 | tr -d '\n' | fold -w 60 >> "$out"
      printf '\n' >> "$out"
    else
      echo "FAILED $acc ($label)" >&2; status=1
    fi
    sleep 2
  done < <(grep -v '^#' $TSV)
  printf '%-18s %2s sequences  %8s bytes\n' "$set" \
    "$(grep -c '^>' "$out")" "$(stat -c%s "$out")"
done
exit $status
