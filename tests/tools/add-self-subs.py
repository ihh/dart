#!/usr/bin/env python3
"""Derive the self-substitution block of a parametric chain.

Reads a grammar whose chain rates all factorize as S_sd * pi_d, where pi_d is
the destination's `initial` probability function, and writes the entries

    (mutate (from (s)) (to (s)) (rate f_ss))

with f_ss = sum_d pi_d (h_s - S_sd), S_ss taken to be zero and h_s the sum of
the distinct exchangeabilities the chain uses, which is free of pi and no
smaller than any S_sd.  Destinations sharing an exchangeability are collected,
so the result is a sum over the distinct values of S and not over the states.
Every rate parameter is wrapped in (const ...), so that these fictitious
events contribute to no rate parameter's counts.

The entries are printed, not inserted: paste them into the chain and check the
result with check-self-subs.py.  See doc/EM-audit.md section 6 for why they
are needed, and doc/grammar-format.md for what xrate does with them.

Usage: add-self-subs.py GRAMMAR.eg [CHAIN-TERMINAL]
"""

import re
import sys
from itertools import product

NUMBER = re.compile(r'[-+]?([0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?|[0-9]+/[0-9]+)\Z')


def parse(text):
    toks = re.findall(r'\(|\)|[^\s()]+', re.sub(r';;[^\n]*', '', text))
    stack = [[]]
    for t in toks:
        if t == '(':
            stack.append([])
        elif t == ')':
            top = stack.pop()
            stack[-1].append(top)
        else:
            stack[-1].append(t)
    return stack[0]


def find(node, *heads):
    if isinstance(node, list):
        if node and node[0] in heads:
            yield node
        for child in node:
            yield from find(child, *heads)


def factors(e):
    """Flatten an expression that is a pure product into its factors."""
    if isinstance(e, str):
        return [] if e == '*' else [e]
    out = []
    for x in e:
        if x == '*':
            continue
        if isinstance(x, str) or all(y == '*' or isinstance(y, str) for y in x):
            out += factors(x)
        else:
            return None            # not a pure product
    return out


def render(e):
    return e if isinstance(e, str) else '(' + ' '.join(render(x) for x in e) + ')'


def main():
    tree = parse(open(sys.argv[1]).read())
    want = sys.argv[2] if len(sys.argv) > 2 else None

    groups = []
    for block in find(tree, 'pgroup', 'params'):
        for entry in block[1:]:
            if isinstance(entry, list) and len(entry) > 1 and all(
                    isinstance(m, list) and len(m) == 2 for m in entry):
                groups.append([m[0] for m in entry])

    chains = list(find(tree, 'chain'))
    if want:
        chains = [c for c in chains if any(want in t[1:] for t in find(c, 'terminal', 'term'))]

    for chain in chains:
        eqm = {tuple(i[1][1]): factors(list(i[2][1:])) for i in find(chain, 'initial')}
        states = list(eqm)
        ex = {}
        for m in find(chain, 'mutate'):
            src, dest = tuple(m[1][1]), tuple(m[2][1])
            if src == dest:
                continue
            fs = factors(list(m[3][1:]))
            if fs is None or eqm[dest] is None:
                sys.exit('the rate from %s to %s is not a product'
                         % (' '.join(src), ' '.join(dest)))
            rest = list(fs)
            for p in eqm[dest]:
                if p not in rest:
                    sys.exit('the rate from %s to %s does not contain %s'
                             % (' '.join(src), ' '.join(dest), p))
                rest.remove(p)
            ex[(src, dest)] = tuple(sorted(rest))

        # The fictitious attempts propose a state drawn from the equilibrium
        # distribution, so their destinations are every combination of one
        # member from each group the distribution is built from -- which for a
        # codon chain with positional base frequencies means all 64 codons, the
        # stop codons included, even though only the 61 sense codons are states
        # of the chain. Leaving the absent combinations out is what would break
        # the condition: the derivative by a member of one group has to come to
        # the same thing whichever member it is, and the sum over a destination
        # set that is not the whole product space does not.
        used = [g for g in groups if any(p in g for f in eqm.values() for p in f)]
        space = {}
        for d in states:
            space[tuple(eqm[d])] = d
        if len(used) > 1 or sum(len(f) for f in eqm.values()) != len(states):
            for combination in product(*used):
                space.setdefault(combination, None)

        # S_sd is a tuple of factors, so the empty tuple is an exchangeability of
        # 1; a destination with no rate at all, the source state and any
        # non-state combination included, is None, and takes the whole of h.
        distinct = sorted(set(ex.values()))
        print(';; h = %s;  %d fictitious destinations'
              % (' + '.join(' * '.join(s) or '1' for s in distinct), len(space)))
        for src in states:
            byval = {}
            for factors_of_dest, dest in space.items():
                byval.setdefault(ex.get((src, dest)) if dest else None,
                                 []).append(factors_of_dest)
            terms = []
            for val in sorted(byval, key=lambda v: (-len(byval[v]), v or ())):
                others = [s for s in distinct if s != val]
                if not others:
                    continue
                products = [' * '.join('(const %s)' % p if not NUMBER.match(p) else p
                                       for p in s) or '1' for s in others]
                coeff = '(%s)' % ' + '.join(products) if len(products) > 1 else products[0]
                pis = ' + '.join('(' + ' * '.join(f) + ')' if len(f) > 1 else f[0]
                                 for f in byval[val])
                if len(byval[val]) > 1:
                    pis = '(%s)' % pis
                terms.append(pis if coeff == '1' else '%s * %s' % (coeff, pis))
            print('  (mutate (from (%s)) (to (%s)) (rate %s))'
                  % (' '.join(src), ' '.join(src), ' + '.join(terms)))


if __name__ == '__main__':
    main()
