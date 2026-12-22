#!/usr/bin/env python3
"""Regenerate the measurements in doc/EM-audit.md.

Everything here drives an unmodified `xrate` from outside.  The trick that
makes the audit possible is that

    xrate -g GRAMMAR -t OUT.eg -mr 1

runs exactly one EM iteration and writes, into OUT.eg, both the expected
sufficient statistics that the E-step produced at the *starting* parameters
(the `expected-chain-counts` block: V, W and U) and the parameters that
xrate's M-step chose from them.  So the expected complete-data
log-likelihood

    l2(pi, Q) = sum_i V_i log pi_i + sum_{i != j} U_ij log Q_ij
                + sum_i W_i Q_ii

can be evaluated here, outside xrate, at the parameters before the M-step,
at the parameters after it, and at the exact maximiser -- and the three
compared.  A real M-step attains the maximum; it certainly cannot lower the
objective.

Usage:
    tests/tools/em-audit.py [--xrate BIN] [--dir WORKDIR] [EXPERIMENT ...]

with EXPERIMENT one or more of: irrev rev rind pi groups updaterates ell
(default: all).  Needs only Python 3 and an xrate binary; no third-party
modules.  Takes a couple of minutes.
"""

import argparse
import math
import os
import re
import subprocess
import sys

B = ['a', 'c', 'g', 't']
PI = {'a': 'piA', 'c': 'piC', 'g': 'piG', 't': 'piT'}
TS = {('a', 'g'), ('g', 'a'), ('c', 't'), ('t', 'c')}       # transitions

ALPHABET = """(alphabet
 (name DNA)
 (token (a c g t))
 (complement (t g c a))
 (extend (to n) (from a) (from c) (from g) (from t))
 (extend (to u) (from t))
 (wildcard *)
 )
"""

# ---------------------------------------------------------------------------
# s-expression reading


def _sexprs(text):
    text = re.sub(r';;[^\n]*', '', text)
    depth, start = 0, None
    for i, c in enumerate(text):
        if c == '(':
            if depth == 0:
                start = i
            depth += 1
        elif c == ')':
            depth -= 1
            if depth == 0:
                yield text[start:i + 1]


def _parse(s):
    t = s.replace('(', ' ( ').replace(')', ' ) ').split()
    pos = [0]

    def rd():
        tok = t[pos[0]]
        pos[0] += 1
        if tok != '(':
            return tok
        out = []
        while t[pos[0]] != ')':
            out.append(rd())
        pos[0] += 1
        return out
    return rd()


def _find(node, key):
    return [c for c in node if isinstance(c, list) and c and c[0] == key]


def _find1(node, key):
    f = _find(node, key)
    return f[0] if f else None


def _state(node):
    return ''.join(node[1]) if isinstance(node[1], list) else node[1]


def records(path):
    """Per-iteration records from a grammar written by -t or -tlog."""
    out = []
    for s in _sexprs(open(path).read()):
        g = _parse(s)
        if not (isinstance(g, list) and g and g[0] == 'grammar'):
            continue
        rec = {'params': {}, 'expected_counts': {}, 'chain_counts': [], 'chains': []}
        it = _find1(g, 'em-update-iteration')
        rec['iter'] = int(it[1]) if it else None
        for block in (_find(g, 'pgroup') + _find(g, 'rate')
                      + _find(g, 'const-pgroup') + _find(g, 'const-rate')):
            for item in block[1:]:
                if item and isinstance(item[0], list):
                    for kv in item:
                        rec['params'][kv[0]] = float(kv[1])
                else:
                    rec['params'][item[0]] = float(item[1])
        ec = _find1(g, 'expected-counts')
        if ec:
            rec['expected_counts'] = {c[0]: [float(x) for x in c[1:]] for c in ec[1:]}
        cc = _find1(g, 'expected-chain-counts')
        if cc:
            for c in cc[1:]:
                d = {'initial': {}, 'wait': {}, 'mutate': {}}
                for e in _find(c, 'initial'):
                    d['initial'][_state(e[1])] = float(_find1(e, 'count')[1])
                for e in _find(c, 'wait'):
                    d['wait'][_state(e[1])] = float(_find1(e, 'time')[1])
                for e in _find(c, 'mutate'):
                    d['mutate'][(_state(e[1]), _state(e[2]))] = float(_find1(e, 'count')[1])
                rec['chain_counts'].append(d)
        for c in _find(g, 'chain'):
            d = {'initial': {}, 'mutate': {}, 'policy': None}
            p = _find1(c, 'update-policy')
            d['policy'] = p[1] if p else None
            try:
                for e in _find(c, 'initial'):
                    d['initial'][_state(e[1])] = float(_find1(e, 'prob')[1])
                for e in _find(c, 'mutate'):
                    d['mutate'][(_state(e[1]), _state(e[2]))] = float(_find1(e, 'rate')[1])
            except (TypeError, ValueError):
                d = None                       # parametric: expressions, not numbers
            rec['chains'].append(d)
        out.append(rec)
    return out


# ---------------------------------------------------------------------------
# the objective, and the exact M-steps


def ell2(pi, Q, V, W, U):
    e = 0.0
    for i in B:
        if V.get(i, 0.0) > 0:
            e += V[i] * math.log(max(pi[i], 1e-300))
        e -= W.get(i, 0.0) * sum(Q.get((i, j), 0.0) for j in B if j != i)
        for j in B:
            if i != j and U.get((i, j), 0.0) > 0:
                e += U[(i, j)] * math.log(max(Q[(i, j)], 1e-300))
    return e


def _vprime(V, U):
    return {b: V.get(b, 0.0) + sum(U.get((a, b), 0.0) for a in B if a != b) for b in B}


def _simplex_lagrange(num, c):
    """Solve sum_b num_b / (lambda + c_b) = 1 for lambda > -min c."""
    lo, hi = -min(c.values()) + 1e-12, 1e14
    for _ in range(300):
        mid = (lo + hi) / 2
        if sum(num[b] / (mid + c[b]) for b in B) > 1:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def exact_gtr_mstep(V, W, U, pi0, rounds=300):
    """Coordinate ascent on the reversible (S, pi) parameterization."""
    pi = dict(pi0)
    Vp = _vprime(V, U)
    S = {}
    for _ in range(rounds):
        for a, i in enumerate(B):
            for j in B[a + 1:]:
                S[(i, j)] = S[(j, i)] = ((U.get((i, j), 0.) + U.get((j, i), 0.))
                                         / (W[i] * pi[j] + W[j] * pi[i]))
        c = {b: sum(S[(a, b)] * W[a] for a in B if a != b) for b in B}
        pi = {b: Vp[b] / (_simplex_lagrange(Vp, c) + c[b]) for b in B}
    return pi, {(i, j): S[(i, j)] * pi[j] for i in B for j in B if i != j}


def exact_gtr_mstep_lambda_is_Vtotal(V, W, U, pi0, rounds=300):
    """The same, using lambda = sum_x V_x in closed form instead of bisection."""
    pi, Vp, Vt = dict(pi0), _vprime(V, U), sum(V.values())
    S = {}
    for _ in range(rounds):
        for a, i in enumerate(B):
            for j in B[a + 1:]:
                S[(i, j)] = S[(j, i)] = ((U.get((i, j), 0.) + U.get((j, i), 0.))
                                         / (W[i] * pi[j] + W[j] * pi[i]))
        c = {b: sum(S[(a, b)] * W[a] for a in B if a != b) for b in B}
        pi = {b: Vp[b] / (Vt + c[b]) for b in B}
        s = sum(pi.values())
        pi = {b: pi[b] / s for b in B}
    return pi, {(i, j): S[(i, j)] * pi[j] for i in B for j in B if i != j}


def exact_gtr_mstep_no_root(V, W, U, pi0, rounds=300):
    """Maximise l2 with the root term deleted -- what xrate's rev policy does."""
    return exact_gtr_mstep({b: 0.0 for b in B}, W, U, pi0, rounds)


def exact_irrev_mstep(V, W, U):
    tot = sum(V.values())
    return ({b: V[b] / tot for b in B},
            {(i, j): U[(i, j)] / W[i] for i in B for j in B if i != j})


def exact_f81_mstep(V, W, U, pi0, rounds=300):
    """Exact maximiser for the RIND shape Q_ij = rho pi_j."""
    Vp, Utot = _vprime(V, U), sum(U.values())
    pi, rho = dict(pi0), 1.0
    for _ in range(rounds):
        r = {b: sum(W[a] for a in B if a != b) for b in B}      # S_ab == 1
        rho = Utot / sum(pi[b] * r[b] for b in B)
        c = {b: rho * r[b] for b in B}
        pi = {b: Vp[b] / (_simplex_lagrange(Vp, c) + c[b]) for b in B}
    return rho, pi, {(i, j): rho * pi[j] for i in B for j in B if i != j}


def xrate_rev_mstep(V, W, U):
    """The pre-fix EM_matrix::quick_M in closed form: pi = W/W_total,
    Q = (U+U^T)/2W.  Kept as the characterisation of what the rev policy used
    to do; the fixed quick_M alternates exact_gtr_mstep's two updates instead,
    so the experiments compare xrate's own output against both."""
    Wt = sum(W.values())
    return ({b: W[b] / Wt for b in B},
            {(i, j): (U[(i, j)] + U[(j, i)]) / (2 * W[i]) for i in B for j in B if i != j})


def mean_rate(pi, Q):
    return sum(pi[i] * Q[(i, j)] for i in B for j in B if i != j)


# ---------------------------------------------------------------------------
# grammar writing


def _write(path, lines):
    with open(path, 'w') as f:
        f.write('\n'.join(lines) + '\n' + ALPHABET)


def _frame(name, pi, rates, pend=0.001, parametric=True, update_rates=True):
    s = [";; written by tests/tools/em-audit.py", "(grammar", " (name %s)" % name]
    if parametric:
        s.append(" (parametric)")
    if not update_rates:
        s.append(" (update-rules 0)")
    s.append("")
    if parametric:
        s += [" (pgroup",
              "  ((piA %g) (piC %g) (piG %g) (piT %g))" % tuple(pi[b] for b in B),
              "  ((pEnd %g) (pCont %g)))" % (pend, 1 - pend)]
        if rates:
            s.append(" (rate %s)" % ' '.join("(%s %g)" % kv for kv in rates))
    s += ["",
          " (transform (from (START)) (to (S)) (prob %g))" % (1 - pend),
          " (transform (from (START)) (to ()) (prob %g))" % pend,
          " (transform (from (S)) (to (X S*)))",
          " (transform (from (S*)) (to (S)) (prob %g))" % (1 - pend),
          " (transform (from (S*)) (to ()) (prob %g))" % pend,
          ""]
    return s


def _chain(rate_fn, self_fn, policy='parametric'):
    s = [" (chain", "  (terminal (X))", "  (update-policy %s)" % policy]
    for b in B:
        s.append("  (initial (state (%s)) (prob %s))" % (b, PI[b]))
    for i in B:
        for j in B:
            if i != j:
                s.append("  (mutate (from (%s)) (to (%s)) (rate %s))" % (i, j, rate_fn(i, j)))
    if self_fn:
        for i in B:
            s.append("  (mutate (from (%s)) (to (%s)) (rate %s))" % (i, i, self_fn(i)))
    return s + ["  )", ")", ""]


def g_f81(path, pi, R, with_self, name="F81", pend=0.001):
    """Q_ij = R pi_j, with the minimal secret-destination self-rate h_i = R."""
    _write(path, _frame(name, pi, [('R', R)], pend)
           + _chain(lambda i, j: "R * %s" % PI[j],
                    (lambda i: "%s * (const R)" % PI[i]) if with_self else None))


def g_f81_k(path, pi, vals, name="F81k"):
    """Q_ij = (r_1 ... r_k) pi_j: k rate parameters with identical support."""
    names = ['R%d' % (k + 1) for k in range(len(vals))]
    prod = ' * '.join(names)
    cprod = ' * '.join("(const %s)" % n for n in names)
    _write(path, _frame(name, pi, list(zip(names, vals)))
           + _chain(lambda i, j: "%s * %s" % (prod, PI[j]),
                    lambda i: "%s * %s" % (PI[i], cprod)))


def g_numeric(path, pi, Q, policy, name="NP"):
    """A non-parametric chain with explicit numeric rates."""
    s = _frame(name, pi, None, parametric=False, update_rates=False)
    s += [" (chain", "  (terminal (X))", "  (update-policy %s)" % policy]
    for b in B:
        s.append("  (initial (state (%s)) (prob %.10g))" % (b, pi[b]))
    for i in B:
        for j in B:
            if i != j:
                s.append("  (mutate (from (%s)) (to (%s)) (rate %.10g))" % (i, j, Q[(i, j)]))
    _write(path, s + ["  )", ")", ""])


# ---------------------------------------------------------------------------
# running xrate


class Runner:
    def __init__(self, xrate, workdir, repo):
        self.xrate, self.dir, self.repo = xrate, workdir, repo

    def path(self, name):
        return os.path.join(self.dir, name)

    def run(self, args, stdout=None):
        with open(stdout, 'w') if stdout else open(os.devnull, 'w') as out:
            return subprocess.run([self.xrate] + args, stdout=out,
                                  stderr=subprocess.PIPE, cwd=self.repo,
                                  check=True, text=True).stderr

    def simulate(self, grammar, tree, out, cols, seed):
        self.run(['-g', grammar, '-sim', os.path.join(self.repo, tree), '-simn', '1',
                  '-simmin', str(cols), '-simmax', str(cols), '-rndseed', str(seed), '-q'],
                 stdout=out)
        return out

    def train(self, grammar, data, out, rounds=1, extra=()):
        self.run(['-g', grammar, '-t', out, '-mr', str(rounds), '-mi', '1e-11',
                  '-f', '400', '-noa', '-q', data] + list(extra))
        return records(out)[0]

    def trace(self, grammar, data, rounds):
        err = self.run(['-g', grammar, '-t', os.devnull, '-mr', str(rounds),
                        '-mi', '1e-12', '-f', '100', '-noa',
                        '-log', 'ECFG_EM_PROGRESS', data])
        return [float(x) for x in re.findall(r'log-likelihood = (\S+) bits', err)]


# ---------------------------------------------------------------------------
# the generating models


def gtr_truth():
    pi = dict(zip(B, (0.1, 0.2, 0.3, 0.4)))
    S = {('a', 'c'): 0.2, ('a', 'g'): 3.0, ('a', 't'): 0.3,
         ('c', 'g'): 0.4, ('c', 't'): 4.0, ('g', 't'): 0.5}
    S.update({(j, i): v for (i, j), v in list(S.items())})
    return pi, {(i, j): S[(i, j)] * pi[j] for i in B for j in B if i != j}


def f81_truth(rho=1.0):
    pi = dict(zip(B, (0.1, 0.2, 0.3, 0.4)))
    return pi, {(i, j): rho * pi[j] for i in B for j in B if i != j}


def columns(stk):
    for line in open(stk):
        f = line.split()
        if len(f) == 2 and not line.startswith('#'):
            return len(f[1])
    return 0


# ---------------------------------------------------------------------------
# experiments


def head(title):
    print("\n" + "=" * 74 + "\n%s\n" % title + "=" * 74)


def one_step_table(r, rec, start_pi, start_Q, kind):
    """Compare xrate's M-step with the exact one on the counts xrate reported."""
    cc = rec['chain_counts'][0]
    V, W, U = cc['initial'], cc['wait'], cc['mutate']
    ch = rec['chains'][0]
    base = ell2(start_pi, start_Q, V, W, U)
    xpi, xQ = ch['initial'], ch['mutate']
    print("  W/W_total  ", ' '.join('%9.6f' % (W[b] / sum(W.values())) for b in B))
    print("  V/V_total  ", ' '.join('%9.6f' % (V[b] / sum(V.values())) for b in B))
    print("  %-36s l2 = %14.4f" % ("before the M-step", base))
    print("  %-36s l2 = %14.4f  (%+.4f)"
          % ("after xrate's M-step", ell2(xpi, xQ, V, W, U), ell2(xpi, xQ, V, W, U) - base))
    if kind == 'irrev':
        epi, eQ = exact_irrev_mstep(V, W, U)
        print("  %-36s l2 = %14.4f  (%+.4f)"
              % ("after the exact M-step", ell2(epi, eQ, V, W, U), ell2(epi, eQ, V, W, U) - base))
        print("  max |xrate - exact|:  rates %.3g   pi %.3g"
              % (max(abs(xQ[k] - eQ[k]) for k in eQ), max(abs(xpi[b] - epi[b]) for b in B)))
    elif kind == 'rev':
        epi, eQ = exact_gtr_mstep(V, W, U, start_pi)
        npi, nQ = exact_gtr_mstep_no_root(V, W, U, start_pi)
        lpi, lQ = exact_gtr_mstep_lambda_is_Vtotal(V, W, U, start_pi)
        print("  %-36s l2 = %14.4f  (%+.4f)"
              % ("after the exact M-step", ell2(epi, eQ, V, W, U), ell2(epi, eQ, V, W, U) - base))
        print("  %-36s l2 = %14.4f  (%+.4f)"
              % ("  the same, with lambda = V_total", ell2(lpi, lQ, V, W, U),
                 ell2(lpi, lQ, V, W, U) - base))
        print("  shortfall of xrate's M-step: %.4f nats" % (ell2(epi, eQ, V, W, U)
                                                            - ell2(xpi, xQ, V, W, U)))
        print("  closed form pi = W/W_total agrees with xrate to %.3g"
              % max(abs(xpi[b] - W[b] / sum(W.values())) for b in B))
        print("  symmetrised counts: max |U_ij - U_ji| = %.3g  (largest U_ij = %.2f)"
              % (max(abs(U[(i, j)] - U[(j, i)]) for i in B for j in B if i != j),
                 max(U.values())))
        print("  l2 WITHOUT the root term:  xrate %.6f   exact-no-root %.6f"
              % (ell2(xpi, xQ, {b: 0. for b in B}, W, U),
                 ell2(npi, nQ, {b: 0. for b in B}, W, U)))
        print("  exact      pi", ' '.join('%9.6f' % epi[b] for b in B))
        print("  xrate      pi", ' '.join('%9.6f' % xpi[b] for b in B))
        print("  max |xrate - exact|:  rates %.3g   pi %.3g"
              % (max(abs(xQ[k] - eQ[k]) for k in eQ), max(abs(xpi[b] - epi[b]) for b in B)))
    elif kind == 'rind':
        rho, epi, eQ = exact_f81_mstep(V, W, U, start_pi)
        print("  %-36s l2 = %14.4f  (%+.4f)"
              % ("after the exact M-step", ell2(epi, eQ, V, W, U), ell2(epi, eQ, V, W, U) - base))
        xrho = sum(xQ[('a', j)] for j in B if j != 'a') / (1 - xpi['a'])
        print("  exact  rho = %.6f  pi = %s" % (rho, ' '.join('%.5f' % epi[b] for b in B)))
        print("  xrate  rho = %.6f  pi = %s" % (xrho, ' '.join('%.5f' % xpi[b] for b in B)))
        print("  xrate's rho against (U_total + V_total) / W_total = %.6f"
              % ((sum(U.values()) + sum(V.values())) / sum(W.values())))
        print("  xrate's pi  against V'/V'_total: max difference %.3g"
              % max(abs(xpi[b] - _vprime(V, U)[b] / sum(_vprime(V, U).values())) for b in B))
    return V, W, U


def exp_policy(r, policy, kind):
    """One M-step of a non-parametric chain, against the exact maximiser."""
    truth = f81_truth() if kind == 'rind' else gtr_truth()
    gen, data = r.path('%s-gen.eg' % kind), r.path('%s-data.stk' % kind)
    g_numeric(gen, truth[0], truth[1], 'irrev', 'Gen')
    r.simulate(gen, 'tests/data/tree12.nh', data, 4000, 11)
    head("%s policy: one M-step on %d columns, starting at the generating values"
         % (policy, columns(data)))
    gin = r.path('%s-in.eg' % kind)
    g_numeric(gin, truth[0], truth[1], policy, 'Probe')
    rec = r.train(gin, data, r.path('%s-out.eg' % kind), 1)
    one_step_table(r, rec, truth[0], truth[1], kind)

    # ... and from a deliberately bad start
    jc_pi = {b: 0.25 for b in B}
    jc_Q = {(i, j): 0.25 for i in B for j in B if i != j}
    g_numeric(gin, jc_pi, jc_Q, policy, 'Probe')
    rec = r.train(gin, data, r.path('%s-bad.eg' % kind), 1)
    print("\n  the same from a Jukes-Cantor start:")
    one_step_table(r, rec, jc_pi, jc_Q, kind)
    return data, truth


def exp_rind_convergence(r, data, truth):
    head("rind and rev trained to convergence on the same F81 data")
    out = {}
    for policy in ('rev', 'rind'):
        gin = r.path('conv-%s-in.eg' % policy)
        g_numeric(gin, {b: 0.25 for b in B},
                  {(i, j): 0.25 for i in B for j in B if i != j}, policy, 'Conv')
        rec = r.train(gin, data, r.path('conv-%s.eg' % policy), 80)
        ch = rec['chains'][0]
        out[policy] = ch
        print("  %-5s pi = %s   mean substitution rate = %.5f"
              % (policy, ' '.join('%.5f' % ch['initial'][b] for b in B),
                 mean_rate(ch['initial'], ch['mutate'])))
    rho = sum(out['rind']['mutate'][('a', j)] for j in B if j != 'a') / (1 - out['rind']['initial']['a'])
    print("  truth pi = %s   mean substitution rate = %.5f"
          % (' '.join('%.5f' % truth[0][b] for b in B), mean_rate(*truth)))
    print("  rind's rho = %.5f (true 1.0): %+.1f%%" % (rho, 100 * (rho - 1)))


def exp_nonstationary(r):
    """A root distribution far from stationarity breaks pi ~ W."""
    head("rev policy on non-stationary data (root far from the equilibrium)")
    pi, Q = gtr_truth()
    root = dict(zip(B, (0.97, 0.01, 0.01, 0.01)))
    gen, data = r.path('ns-gen.eg'), r.path('ns-data.stk')
    g_numeric(gen, root, Q, 'irrev', 'NsGen')
    r.simulate(gen, 'tests/data/tree4.nh', data, 4000, 9)
    print("  %d columns on tests/data/tree4.nh, root (0.97, 0.01, 0.01, 0.01),"
          % columns(data))
    print("  generator's stationary distribution (0.1, 0.2, 0.3, 0.4)")
    # the probe starts at the *stationary* pair, which is reversible, so that
    # diagonalize()'s symmetrisation leaves the matrix alone and the only
    # thing under test is the root/dwell-time mismatch
    gin = r.path('ns-in.eg')
    g_numeric(gin, pi, Q, 'rev', 'Ns')
    rec = r.train(gin, data, r.path('ns-out.eg'), 1)
    one_step_table(r, rec, pi, Q, 'rev')
    return data


def exp_asymmetric(r, data):
    """A rev chain given a matrix that is not reversible w.r.t. its own pi."""
    head("a rev chain silently alters a matrix that is not reversible")
    pi, Q = gtr_truth()
    root = dict(zip(B, (0.97, 0.01, 0.01, 0.01)))
    print("  the same rate matrix, with a root distribution it is not reversible")
    print("  with respect to; diagonalize() replaces Q_ij by (Q_ij + (pi_j/pi_i) Q_ji)/2")
    for policy in ('irrev', 'rev'):
        g = r.path('asym-%s.eg' % policy)
        g_numeric(g, root, Q, policy, 'Asym')
        err = r.run(['-g', g, '-t', os.devnull, '-mr', '1', '-noa',
                     '-log', 'ECFG_EM_PROGRESS', data])
        bits = re.findall(r'log-likelihood = (\S+) bits', err)
        print("    %-6s log-likelihood = %s bits" % (policy, bits[0] if bits else '?'))
    print("  the two differ: the rev chain is not scoring the matrix it was given.")
    print("  Q'_ca / Q_ca = %.1f" % (0.5 * (Q[('c', 'a')] + root['a'] / root['c'] * Q[('a', 'c')])
                                     / Q[('c', 'a')]))


def exp_exact_em_fixed_point(r, data, rounds=40):
    """Iterate exact EM from outside, then take one xrate M-step from there."""
    head("one xrate M-step at an exact-EM fixed point")
    print("  (xrate runs the E-step; the exact M-step is applied here, outside it)")
    pi = {b: 0.25 for b in B}
    Q = {(i, j): 0.25 for i in B for j in B if i != j}
    gin, gout = r.path('fp-in.eg'), r.path('fp-out.eg')
    for it in range(rounds):
        g_numeric(gin, pi, Q, 'rev', 'FixedPoint')
        cc = r.train(gin, data, gout, 1)['chain_counts'][0]
        V, W, U = cc['initial'], cc['wait'], cc['mutate']
        new_pi, new_Q = exact_gtr_mstep(V, W, U, pi)
        d = max(abs(new_pi[b] - pi[b]) for b in B)
        pi, Q = new_pi, new_Q
        if d < 1e-9:
            break
    print("  exact EM converged after %d iterations (max |dpi| = %.3g)" % (it + 1, d))
    g_numeric(gin, pi, Q, 'rev', 'FixedPoint')
    rec = r.train(gin, data, gout, 1)
    cc = rec['chain_counts'][0]
    V, W, U = cc['initial'], cc['wait'], cc['mutate']
    base = ell2(pi, Q, V, W, U)
    epi, eQ = exact_gtr_mstep(V, W, U, pi)
    xpi, xQ = xrate_rev_mstep(V, W, U)
    print("  l2(current parameters)   = %14.4f" % base)
    print("  l2(after exact   M-step) = %14.4f   (%+.4f)"
          % (ell2(epi, eQ, V, W, U), ell2(epi, eQ, V, W, U) - base))
    print("  l2(after the old closed form) = %9.4f   (%+.4f)   <-- a proper M-step cannot do this"
          % (ell2(xpi, xQ, V, W, U), ell2(xpi, xQ, V, W, U) - base))
    opi, oQ = rec['chains'][0]['initial'], rec['chains'][0]['mutate']
    print("  l2(after xrate's M-step) = %14.4f   (%+.4f)"
          % (ell2(opi, oQ, V, W, U), ell2(opi, oQ, V, W, U) - base))
    print()
    print("  pi at the exact-EM fixed point:", ' '.join('%.6f' % pi[b] for b in B))
    print("  pi after the old closed form :", ' '.join('%.6f' % xpi[b] for b in B))
    print("  V/V_total                    :",
          ' '.join('%.6f' % (V[b] / sum(V.values())) for b in B))
    print("  W/W_total                    :",
          ' '.join('%.6f' % (W[b] / sum(W.values())) for b in B))
    print("  xrate's own output           :",
          ' '.join('%.6f' % rec['chains'][0]['initial'][b] for b in B))


def exp_pi(r):
    """Probability groups with and without the self-substitution device."""
    head("parametric equilibrium: with and without self-substitutions")
    pi, Q = f81_truth()
    gen, data = r.path('pi-gen.eg'), r.path('pi-data.stk')
    g_numeric(gen, pi, Q, 'irrev', 'PiGen')
    r.simulate(gen, 'tests/data/tree12.nh', data, 5000, 7)
    print("  %d columns on tests/data/tree12.nh from F81 with rho = 1," % columns(data))
    print("  pi = (0.1, 0.2, 0.3, 0.4); both grammars start at the true values.")
    for label, with_self in (("with self-mutations", True), ("without", False)):
        g = r.path('pi-%s.eg' % ('self' if with_self else 'noself'))
        g_f81(g, pi, 1.0, with_self)
        rec = r.train(g, data, r.path('pi-%s-20.eg' % with_self), 20)
        p = rec['params']
        print("  %-20s pi = %s   R = %.6f"
              % (label, ' '.join('%.5f' % p[PI[b]] for b in B), p['R']))
    # and the single update, against the two candidate formulas
    print()
    for label, with_self in (("self", True), ("noself", False)):
        g = r.path('pi-%s.eg' % ('self' if with_self else 'noself'))
        g_f81(g, pi, 1.0, with_self)
        rec = r.train(g, data, r.path('pi-%s-1.eg' % with_self), 1)
        cc = rec['chain_counts'][0]
        V, W, U = cc['initial'], cc['wait'], cc['mutate']
        Vp = _vprime(V, U)
        naive = {b: Vp[b] / sum(Vp.values()) for b in B}
        epi, _ = exact_gtr_mstep(V, W, U, pi)
        print("  == %s ==" % label)
        print("     V'     ", ' '.join('%9.2f' % Vp[b] for b in B),
              "  W:", ' '.join('%8.1f' % W[b] for b in B))
        print("     naive  ", ' '.join('%9.6f' % naive[b] for b in B))
        print("     exact  ", ' '.join('%9.6f' % epi[b] for b in B))
        print("     xrate  ", ' '.join('%9.6f' % rec['params'][PI[b]] for b in B))
        if with_self:
            # The rate parameter: count / wait against the exact conditional
            # maximiser U_total / sum_i W_i (1 - pi_i) at the starting pi.
            #
            # xrate's R will NOT be the reported count / wait here, and that is
            # the sequential group update working as intended: the counts in
            # the expected-counts block are filled once, before any group has
            # moved, while R's own update is made from counts refilled after
            # the frequency group moved. The two agree to six digits if the
            # frequency group is made a const-pgroup, leaving one mutable
            # group, which is the check that the rate update is exact.
            count, wait = rec['expected_counts']['R']
            cond = sum(U.values()) / sum(W[i] * (1 - pi[i]) for i in B)
            print("     rate R: reported count %.4f / wait %.4f = %.6f;"
                  " exact conditional maximiser at the starting pi %.6f;"
                  % (count, wait, count / wait, cond))
            print("             xrate %.6f, from counts refilled after the"
                  " frequency group moved" % rec['params']['R'])
            g_const = r.path('pi-self-constpi.eg')
            open(g_const, 'w').write(open(g).read()
                                     .replace('\n (pgroup', '\n (const-pgroup'))
            one = r.train(g_const, data, r.path('pi-self-constpi-out.eg'), 1)
            c2, w2 = one['expected_counts']['R']
            print("             with the frequencies held fixed, so that R is the"
                  " only mutable group:")
            print("             reported count %.4f / wait %.4f = %.6f;  xrate %.6f"
                  % (c2, w2, c2 / w2, one['params']['R']))
    return data


def exp_groups(r, data):
    """k rate parameters with identical support: the Jacobi overshoot."""
    head("several parameter groups updated at once")
    pi = {b: 0.25 for b in B}
    print("  %d columns; k rate parameters all multiplying the same rates," % columns(data))
    print("  each starting at 0.5, so the product starts at 0.5^k.")
    print("  %3s %12s %12s %12s %12s %14s"
          % ('k', 'P_old', 'U/D', 'P_exact', 'P_xrate', 'P_old*(U/D)^k'))
    for k in (1, 2, 3, 4):
        g = r.path('grp%d.eg' % k)
        g_f81_k(g, pi, [0.5] * k)
        rec = r.train(g, data, r.path('grp%d-1.eg' % k), 1)
        count, wait = rec['expected_counts']['R1']
        old = 0.5 ** k
        ratio = count / (wait * 0.5)                   # wait_i = D / r_i
        new = 1.0
        for i in range(1, k + 1):
            new *= rec['params']['R%d' % i]
        print("  %3d %12.6g %12.6g %12.6g %12.6g %14.6g"
              % (k, old, ratio, old * ratio, new, old * ratio ** k))
    print("\n  log-likelihood (bits) per EM iteration:")
    for k in (1, 2, 3):
        g = r.path('grp%d.eg' % k)
        g_f81_k(g, pi, [0.5] * k)
        print("  k=%d: %s" % (k, ' '.join('%g' % x for x in r.trace(g, data, 15))))


def exp_update_rates(r, data):
    """(update-rates 0) on a parametric grammar: it used to collect no counts."""
    head("(update-rates 0) with a parametric grammar")
    pi, _ = f81_truth()
    g = r.path('nur.eg')
    g_f81(g, pi, 1.0, True, "NoUpdateRates")
    txt = open(g).read().replace(" (parametric)", " (parametric)\n (update-rates 0)")
    open(g, 'w').write(txt)
    rec = r.train(g, data, r.path('nur-out.eg'), 6)
    print("  parameter counts after training:")
    for name, cw in sorted(rec['expected_counts'].items()):
        print("    %-8s count %12.6g%s"
              % (name, cw[0], "   wait %12.6g" % cw[1] if len(cw) > 1 else ""))
    print("  trained:", ' '.join("%s=%.6g" % (k, v) for k, v in sorted(rec['params'].items())))
    print("  log-likelihood (bits): %s"
          % ' '.join('%g' % x for x in r.trace(g, data, 4)))
    g2 = r.path('ur.eg')
    g_f81(g2, pi, 1.0, True, "UpdateRates")
    rec2 = r.train(g2, data, r.path('ur-out.eg'), 6)
    print("  the same grammar with update-rates left on, for comparison:")
    print("  trained:", ' '.join("%s=%.6g" % (k, v) for k, v in sorted(rec2['params'].items())))
    print("  log-likelihood (bits): %s"
          % ' '.join('%g' % x for x in r.trace(g2, data, 4)))


def exp_ell(r, data):
    """xrate's own expected-log-likelihood diagnostic."""
    head("xrate's expected_log_likelihood() diagnostic")
    pi, Q = gtr_truth()
    gin = r.path('ell-in.eg')
    g_numeric(gin, pi, Q, 'rev', 'Ell')
    err = r.run(['-g', gin, '-t', os.devnull, '-mr', '2', '-noa',
                 '-log', 'RATE_EM_MSTEP', data])
    for line in err.splitlines():
        if 'Expected log-likelihood' in line:
            print("  " + line.strip())
    rec = r.train(gin, data, r.path('ell-out.eg'), 1)
    cc = rec['chain_counts'][0]
    V, W, U = cc['initial'], cc['wait'], cc['mutate']
    ch = rec['chains'][0]
    print("  the true values, computed here: before %.4f, after %.4f"
          % (ell2(pi, Q, V, W, U), ell2(ch['initial'], ch['mutate'], V, W, U)))


# ---------------------------------------------------------------------------


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    repo = os.path.dirname(os.path.dirname(here))
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--xrate', default=os.path.join(repo, 'bin', 'xrate'))
    ap.add_argument('--dir', default=None, help="working directory for the generated files")
    ap.add_argument('experiments', nargs='*',
                    default=['irrev', 'rev', 'rind', 'pi', 'groups', 'updaterates', 'ell'])
    a = ap.parse_args()
    workdir = a.dir or os.path.join(os.environ.get('TMPDIR', '/tmp'), 'em-audit')
    os.makedirs(workdir, exist_ok=True)
    if not os.access(a.xrate, os.X_OK):
        sys.exit("no xrate binary at %s (build it with make, or pass --xrate)" % a.xrate)
    r = Runner(a.xrate, workdir, repo)
    print("xrate:      %s\nworking in: %s" % (a.xrate, workdir))

    want = set(a.experiments)
    f81data = None
    if 'irrev' in want:
        exp_policy(r, 'irrev', 'irrev')
    if 'rev' in want:
        exp_policy(r, 'rev', 'rev')
        nsdata = exp_nonstationary(r)
        exp_asymmetric(r, nsdata)
        exp_exact_em_fixed_point(r, nsdata)
    if 'rind' in want:
        f81data, truth = exp_policy(r, 'rind', 'rind')
        exp_rind_convergence(r, f81data, truth)
    if 'pi' in want or 'groups' in want or 'updaterates' in want:
        pidata = exp_pi(r) if 'pi' in want else None
        if pidata is None:
            pi, Q = f81_truth()
            gen, pidata = r.path('pi-gen.eg'), r.path('pi-data.stk')
            g_numeric(gen, pi, Q, 'irrev', 'PiGen')
            r.simulate(gen, 'tests/data/tree12.nh', pidata, 5000, 7)
        if 'groups' in want:
            exp_groups(r, pidata)
        if 'updaterates' in want:
            exp_update_rates(r, pidata)
    if 'ell' in want:
        gtrdata = r.path('rev-data.stk')
        if not os.path.exists(gtrdata):
            pi, Q = gtr_truth()
            g_numeric(r.path('rev-gen.eg'), pi, Q, 'irrev', 'Gen')
            r.simulate(r.path('rev-gen.eg'), 'tests/data/tree12.nh', gtrdata, 4000, 11)
        exp_ell(r, gtrdata)


if __name__ == '__main__':
    main()
