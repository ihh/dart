#!/usr/bin/env python3
"""Check the self-substitution entries of a parametric chain.

A parametric chain can carry entries

    (mutate (from (s)) (to (s)) (rate f_ss))

which xrate ignores when it builds the rate matrix -- it sets the diagonal to
minus the sum of the off-diagonal entries -- but counts as W_s f_ss, so that
the M-step for a parametric equilibrium distribution sees the substitution
attempts that were rejected for proposing the state already there.

xrate updates a probability group by setting each member proportional to its
counts, so for the update to maximize the expected complete-data
log-likelihood the fictitious counts have to supply the opportunity term
-sum_s W_s sum_{d != s} Q_sd, up to a multiple of the parameter itself, which
the normalization absorbs.  Writing G for a mutable probability group, the
condition is that

    d f_ss / d theta  +  d (sum_{d != s} Q_sd) / d theta                 (*)

takes the same value for every theta in G: that common value is the h_s of
the derivation, and it may depend on s, on the rates and on the other groups,
but not on which member of G it was differentiated by.  Where the rate from s
to d factorizes as S_sd * pi_d, this is the familiar

    d f_ss / d pi_a  =  h_s - S_sa            (S_ss taken to be zero)

with f_ss = sum_a pi_a (h_s - S_sa).  The general form (*) is what this
script tests, so that it also covers chains whose equilibrium distribution is
a product of several groups, and reports a parameterization for which no
f_ss can satisfy it.

Also checked: every state has a self entry; f_ss is not negative, since it
stands for a rate; and no rate parameter picks up a derivative from f_ss,
i.e. every rate parameter inside it is wrapped in (const ...), without which
these fictitious events would be counted as real ones.

Usage: check-self-subs.py EXPANDED.eg [CHAIN-TERMINAL]

where EXPANDED.eg is a grammar already macro-expanded by xrate -x.  Exits
non-zero if any chain fails.
"""

import re
import sys
import random

OPS = ('+', '*', '/', '^')
NUMBER = re.compile(r'[-+]?([0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?|[0-9]+/[0-9]+)\Z')


def parse(text):
    toks = re.findall(r'\(|\)|[^\s()]+', re.sub(r';;[^\n]*', '', text))
    stack = [[]]
    for t in toks:
        if t == '(':
            stack.append([])
        elif t == ')':
            top = stack.pop()
            if not stack:
                sys.exit('unbalanced parentheses')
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


def number(tok):
    if '/' in tok:
        num, den = tok.split('/')
        return float(num) / float(den)
    return float(tok)


def evaluate(e, values):
    """Sums of products; juxtaposition is multiplication."""
    if isinstance(e, str):
        return number(e) if NUMBER.match(e) else values[e]
    if not e:
        return 1.0
    if e[0] == 'const':
        return evaluate(list(e[1:]), values)
    total, term, op = 0.0, 1.0, None
    for x in e:
        if x == '+':
            total, term, op = total + term, 1.0, None
        elif x in ('*', '/', '^'):
            op = x
        else:
            v = evaluate(x, values)
            term = term / v if op == '/' else term ** v if op == '^' else term * v
            op = None
    return total + term


def parameters(e, out, inert=False):
    """Map each parameter name to whether it only ever appears under const."""
    if isinstance(e, str):
        if e not in OPS and not NUMBER.match(e):
            out[e] = out.get(e, True) and inert
        return
    if e and e[0] == 'const':
        for x in e[1:]:
            parameters(x, out, True)
        return
    for x in e:
        parameters(x, out, inert)


def main():
    tree = parse(open(sys.argv[1]).read())
    want = sys.argv[2] if len(sys.argv) > 2 else None

    # mutable probability groups, in declaration order
    groups = []
    for block in find(tree, 'pgroup', 'params'):
        for entry in block[1:]:
            if isinstance(entry, list) and len(entry) > 1 and all(
                    isinstance(m, list) and len(m) == 2 for m in entry):
                groups.append([m[0] for m in entry])
    declared = {}
    for block in find(tree, 'pgroup', 'params', 'const-pgroup', 'rate', 'const-rate'):
        for entry in block[1:]:
            if isinstance(entry, list):
                for m in entry if isinstance(entry[0], list) else [entry]:
                    if isinstance(m, list) and len(m) == 2 and isinstance(m[0], str):
                        declared[m[0]] = number(m[1]) if NUMBER.match(str(m[1])) else 1.0

    chains = list(find(tree, 'chain'))
    if want:
        chains = [c for c in chains if any(want in t[1:] for t in find(c, 'terminal', 'term'))]
    if not chains:
        sys.exit('no chain found')

    status = 0
    for chain in chains:
        terminal = ([t[1] for t in find(chain, 'terminal', 'term')] + [['?']])[0]
        policy = ([p[1] for p in find(chain, 'update-policy')] + ['rev'])[0]
        states = [tuple(i[1][1]) for i in find(chain, 'initial')]
        print('chain (%s), %s, %d states' % (' '.join(terminal), policy, len(states)))
        if policy != 'parametric':
            print('  not a parametric chain: self-substitutions do not apply')
            continue

        rates, selfs, names = {}, {}, {}
        for m in find(chain, 'mutate'):
            src, dest, expr = tuple(m[1][1]), tuple(m[2][1]), list(m[3][1:])
            (selfs if src == dest else rates)[(src, dest)] = expr
            parameters(expr, names)
        for i in find(chain, 'initial'):
            parameters(list(i[2][1:]), names)

        # Only a group that appears in the rates needs the augmentation: one
        # that appears in the initial distribution alone contributes no
        # opportunity term, so proportional-to-counts is already its exact
        # M-step.
        in_rates = {}
        for e in rates.values():
            parameters(e, in_rates)
        mine = [g for g in groups if any(p in in_rates for p in g)]
        if not mine:
            print('  no mutable probability group appears in this chain\'s rates')
            continue
        print('  mutable probability groups in this chain: %s'
              % '; '.join(' '.join(g) for g in mine))

        missing = [s for s in states if (s, s) not in selfs]
        if missing:
            print('  MISSING self entries for %d of %d states (e.g. %s)'
                  % (len(missing), len(states), ' '.join(missing[0])))
            status = 1
            continue

        live = {}
        for e in selfs.values():
            parameters(e, live)
        in_groups = {p for g in mine for p in g}
        leaking = sorted(p for p, inert in live.items() if not inert and p not in in_groups)
        if leaking:
            print('  self entries vary with non-equilibrium parameters: %s'
                  % ' '.join(leaking))
            status = 1

        random.seed(1)
        values = {p: declared.get(p) or random.uniform(0.4, 1.8) for p in names}
        for g in mine:                                  # start on the simplex
            total = sum(values[p] for p in g if p in values)
            for p in g:
                if p in values:
                    values[p] /= total

        eps, worst, least = 1e-7, 0.0, None
        for src in states:
            fss = selfs[(src, src)]
            out = [e for (s, d), e in rates.items() if s == src]
            f0 = evaluate(fss, values)
            q0 = sum(evaluate(e, values) for e in out)
            least = f0 if least is None else min(least, f0)
            for g in mine:
                common = None
                for p in g:
                    if p not in values:
                        continue
                    keep = values[p]
                    values[p] = keep + eps
                    d = ((evaluate(fss, values) - f0)
                         + (sum(evaluate(e, values) for e in out) - q0)) / eps
                    values[p] = keep
                    if common is None:
                        common = d
                    worst = max(worst, abs(d - common) / max(1.0, abs(common)))
        print('  departure of (*) from a parameter-independent h_s: %.3g' % worst)
        print('  smallest self rate:                                 %.3g' % least)
        if worst > 1e-4:
            print('  CONDITION FAILS: the probability-group update is not the exact M-step')
            status = 1
        if least < -1e-9:
            print('  WARNING: a self rate is negative, so h_s is too small')
            status = 1
        if worst <= 1e-4 and least >= -1e-9 and not leaking:
            print('  ok')
    sys.exit(status)


if __name__ == '__main__':
    main()
