#!/bin/sh
# Writes an emission job and xrate's reference emission log-likelihoods for
# each test case in cases.txt:
#
#   webgpu/test/make-jobs.sh OUTDIR [NAME...]
#
# Run from the top of the repository, after building xrate and
# xrate-emitjob ('make' and 'make -C webgpu/harness'). For each case NAME it
# writes OUTDIR/NAME.job.json and OUTDIR/NAME.ref.json.
set -e
OUT=${1:?usage: webgpu/test/make-jobs.sh OUTDIR [NAME...]}
shift
EMITJOB=${EMITJOB:-build/release/xrate-emitjob}
mkdir -p "$OUT"
sed 's/(gaps-ok)/(strict-gaps)/g' grammars/pfold.eg > "$OUT/pfold-strict.eg"
sed 's/(gaps-ok)/(no-gaps)/g' grammars/pfold.eg > "$OUT/pfold-nogaps.eg"
grep -v '^#' webgpu/test/cases.txt | grep '|' | while IFS='|' read -r name args known; do
  name=$(echo $name)
  if [ $# -gt 0 ]; then
    case " $* " in *" $name "*) ;; *) continue ;; esac
  fi
  args=$(echo "$args" | sed "s|\$OUT|$OUT|g")
  echo "== $name: $args"
  # shellcheck disable=SC2086
  if ! $EMITJOB $args -timefp -job "$OUT/$name.job.json" -ref "$OUT/$name.ref.json" \
       2> "$OUT/$name.log"; then
    echo "xrate-emitjob failed; see $OUT/$name.log"
    exit 1
  fi
  grep -E '^(Alignment|Grammar|Envelope|xrate fill_up|Max)' "$OUT/$name.log" | sed 's/^/   /'
done
