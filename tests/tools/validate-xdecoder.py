#!/usr/bin/env python3
"""Validates XDecoder against structures that the reference records annotate.

For each case below, cuts a window of the committed alignment around an
annotated feature of its reference, runs XDecoder on it exactly as the browser
analysis does, and reports where the predicted helices lie in the reference's
coordinates, together with how the pairing probability inside the feature
compares with the rest of the window.

The comparison with the rest of the window is the point: a method that paired
everything would match any annotation. These runs are minutes each, so they are
not part of `make test`; doc/../jbrowse/DESIGN.md records what they returned.

Usage: tests/tools/validate-xdecoder.py [--xrate CMD] [--out DIR] [CASE...]
"""

import argparse
import os
import re
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
ROOT = os.path.dirname(ROOT)

# Each case names an alignment, the row the coordinates belong to, the feature
# as the GenBank record annotates it, and how many columns of flanking context
# to run alongside it. The flanks are what the inside is compared against, so
# they are several times the feature's own length.
CASES = [
    {
        'name': 'sars-cov-2-frameshift',
        'alignment': 'data/viral/alignments/betacoronavirus.stock',
        'row': 'sars-cov-2',
        'feature': (13476, 13503),
        'annotation': 'stem_loop 13476..13503 of NC_045512.2, the attenuator hairpin of the '
                      'programmed -1 ribosomal frameshift element, inside ORF1ab',
        'flank': 370,
        'expect': 'a helix spanning the annotated stem-loop, and little else in the window',
    },
    {
        'name': 'aav2-itr',
        'alignment': 'data/viral/alignments/dependoparvovirus.stock',
        'row': 'aav-2',
        'feature': (1, 145),
        'annotation': 'repeat_region 1..145 of NC_001401.2, the inverted terminal repeat, '
                      'which lies outside the ORFs',
        'flank': 400,
        'expect': 'no helix: a structure outside any coding region is not one of these',
    },
]


def read_alignment(path):
    names, rows = [], {}
    with open(path, encoding='utf-8') as f:
        for line in f:
            line = line.rstrip('\n')
            if not line or line.startswith('#') or line.startswith('//'):
                continue
            parts = line.split(None, 1)
            if len(parts) != 2:
                continue
            name, seq = parts
            if name not in rows:
                names.append(name)
                rows[name] = []
            rows[name].append(seq)
    return names, dict((n, ''.join(v)) for n, v in rows.items())


def column_of_position(reference):
    """Alignment column of each 1-based position of an ungapped reference."""
    column, position = {}, 0
    for c, ch in enumerate(reference):
        if ch not in '-.':
            position += 1
            column[position] = c
    return column


def gc_row(stockholm, tag):
    text = ''
    with open(stockholm, encoding='utf-8') as f:
        for line in f:
            m = re.match(r'#=GC\s+(\S+)\s+(\S+)', line)
            if m and m.group(1) == tag:
                text += m.group(2)
    return text


def wiggle(path):
    values = []
    if not os.path.exists(path):
        return values
    with open(path, encoding='utf-8') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#') or line[0].isalpha():
                continue
            try:
                values.append(float(line.split()[-1]))
            except ValueError:
                pass
    return values


def helices(structure, position_of_column, window_start):
    """The runs of consecutive paired columns, in reference coordinates."""
    runs = []
    for c, ch in enumerate(structure):
        if ch not in '<>()[]{}':
            continue
        p = position_of_column[window_start + c]
        side = "5'" if ch in '<([{' else "3'"
        if runs and runs[-1][2] == side and runs[-1][1] == p - 1:
            runs[-1][1] = p
        else:
            runs.append([p, p, side])
    return runs


def mean(values):
    values = [v for v in values if v == v]
    return sum(values) / len(values) if values else float('nan')


def run_case(case, xrate, outdir, span):
    path = os.path.join(ROOT, case['alignment'])
    names, rows = read_alignment(path)
    if case['row'] not in rows:
        raise SystemExit('%s has no row %s' % (case['alignment'], case['row']))
    reference = rows[case['row']]
    column = column_of_position(reference)
    position_of_column = {}
    position = 0
    for c, ch in enumerate(reference):
        if ch not in '-.':
            position += 1
        position_of_column[c] = position

    lo, hi = case['feature']
    start = column[max(1, lo - case['flank'])]
    end = column[min(max(column), hi + case['flank'])]

    stem = os.path.join(outdir, case['name'])
    with open(stem + '.stk', 'w', encoding='utf-8') as f:
        f.write('# STOCKHOLM 1.0\n')
        width = max(len(n) for n in names) + 1
        for n in names:
            f.write('%s%s\n' % (n.ljust(width), rows[n][start:end + 1]))
        f.write('//\n')

    args = [xrate, '-g', os.path.join(ROOT, 'grammars/XDecoder.eg'),
            '-l', str(span), '-pp', '-mpp', '0.05',
            '-wig', stem + '.wig', stem + '.stk']
    with open(stem + '.out', 'w', encoding='utf-8') as out, \
            open(stem + '.err', 'w', encoding='utf-8') as err:
        code = subprocess.call(args, stdout=out, stderr=err)
    if code != 0:
        with open(stem + '.err', encoding='utf-8') as err:
            raise SystemExit('%s: xrate failed (%d)\n%s' % (case['name'], code, err.read()[-600:]))

    structure = gc_row(stem + '.out', 'SS_cons')
    values = wiggle(stem + '.wig')
    inside = range(column[lo] - start, column[hi] - start + 1)
    outside = [c for c in range(len(structure)) if c not in inside]
    paired = lambda c: c < len(structure) and structure[c] in '<>()[]{}'

    print('%s' % case['name'])
    print('  %s' % case['annotation'])
    print('  expected: %s' % case['expect'])
    print('  window: %d columns of %s, feature at window columns %d-%d'
          % (len(structure), case['row'], column[lo] - start + 1, column[hi] - start + 1))
    print('  paired columns: %.1f%% inside, %.1f%% outside'
          % (100.0 * sum(1 for c in inside if paired(c)) / max(1, len(inside)),
             100.0 * sum(1 for c in outside if paired(c)) / max(1, len(outside))))
    if values:
        print('  pairing probability: mean %.3f inside, %.3f outside; max %.3f inside, %.3f outside'
              % (mean([values[c] for c in inside if c < len(values)]),
                 mean([values[c] for c in outside if c < len(values)]),
                 max([values[c] for c in inside if c < len(values)] or [float('nan')]),
                 max([values[c] for c in outside if c < len(values)] or [float('nan')])))
    found = helices(structure, position_of_column, start)
    if found:
        for a, b, side in found:
            print('  predicted %s arm %d-%d (%d nt)' % (side, a, b, b - a + 1))
    else:
        print('  no predicted helix in the window')
    print()


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--xrate', default=os.path.join(ROOT, 'bin/xrate'))
    parser.add_argument('--out', default=None, help='where to keep each run\'s files')
    parser.add_argument('--span', type=int, default=150, help="xrate's -l (default 150)")
    parser.add_argument('cases', nargs='*', metavar='CASE')
    args = parser.parse_args()

    chosen = [c for c in CASES if not args.cases or c['name'] in args.cases]
    unknown = set(args.cases) - set(c['name'] for c in CASES)
    if unknown:
        raise SystemExit('unknown case(s): %s\nknown: %s'
                         % (', '.join(sorted(unknown)), ', '.join(c['name'] for c in CASES)))

    outdir = args.out or tempfile.mkdtemp(prefix='validate-xdecoder-')
    if not os.path.isdir(outdir):
        os.makedirs(outdir)
    print('files in %s\n' % outdir)
    for case in chosen:
        run_case(case, args.xrate, outdir, args.span)


if __name__ == '__main__':
    sys.exit(main())
