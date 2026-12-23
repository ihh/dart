#!/bin/bash
# Align the comparative sets in data/viral/sets/ to their references and write
# the alignments to data/viral/alignments/, one Stockholm file per set.
#
# Each set's reference is its first member, which is also the genome committed
# in data/viral/ and the one the analyses report coordinates against. The
# reference's CDS annotation, from data/viral/annotations/, makes the gap
# penalties frame-aware, so indels in coding sequence prefer codon boundaries.
#
# Re-running overwrites the alignments and gives the same bytes: the aligner is
# deterministic and the sets are pinned.
set -u
cd "$(dirname "$0")/../.."
ALIGN=third_party/nextclade-align/target/release/align
SETS=data/viral/sets
OUT=data/viral/alignments

# Nextclade's own default, 0.33, is set for variation within a lineage. These
# sets each span a genus, where seed matches cover 0.5-3% of a query, so that
# default rejects nearly all of them. Identity does not fall as the threshold
# does: a sequence admitted at 0.001 aligns at the same identity it would have
# had at 0.33.
MIN_SEED_COVER=${MIN_SEED_COVER:-0.001}

if [ ! -x "$ALIGN" ]; then
  echo "$ALIGN not found: run 'make aligner' first" >&2
  exit 1
fi

mkdir -p "$OUT"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

status=0
for fa in "$SETS"/*.fa; do
  set_name=$(basename "$fa" .fa)

  # Split the set: its first record is the reference, the rest are queries.
  awk -v out="$tmp" 'BEGIN { n = 0 }
    /^>/ { n++ }
    { print > (n == 1 ? out "/ref.fa" : out "/queries.fa") }' "$fa"
  if [ ! -s "$tmp/queries.fa" ]; then
    echo "$set_name: only one sequence, nothing to align" >&2
    status=1
    continue
  fi

  # The annotation whose sequence is this reference, matched by accession.
  accession=$(awk -F'\t' -v s="$set_name" '$1 == s { print $2; exit }' "$SETS/accessions.tsv")
  gff=$(grep -l "^$accession" data/viral/annotations/*.gff3 2>/dev/null | head -1)
  if [ -z "$gff" ]; then
    echo "$set_name: no annotation for $accession in data/viral/annotations/" >&2
    status=1
    continue
  fi

  echo "== $set_name (reference $accession, annotation $(basename "$gff"))"
  if ! "$ALIGN" "$tmp/ref.fa" "$tmp/queries.fa" \
         --gff "$gff" --min-seed-cover "$MIN_SEED_COVER" \
         --format stockholm --out "$OUT/$set_name.stock"
  then
    echo "$set_name: alignment failed" >&2
    status=1
  fi
  rm -f "$tmp/ref.fa" "$tmp/queries.fa"
done

exit $status
