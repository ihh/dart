#!/usr/bin/env python3
r"""Check a LaTeX source for the errors a compiler would catch.

There is no LaTeX toolchain in some build environments, so this checks what
can be checked without one:

  * every \begin{X} is matched by an \end{X}, correctly nested
  * braces balance, inside and outside maths
  * $ ... $, $$ ... $$, \[ ... \], \( ... \) pair up
  * every \ref / \eqref / \pageref names a \label that exists, and no
    \label is defined twice or left unused
  * every \cite names a \bibitem that exists, and no \bibitem is unused
  * every control sequence used is either a LaTeX/AMS primitive, defined in
    the file itself, or an environment name

Unused \label and uncited \bibitem entries are warnings, not errors: LaTeX
accepts both. Pass --pedantic to list them.

Usage: check-latex.py [--pedantic] FILE...
Exit status is 0 if every file passes.
"""

import re
import sys

# Control sequences provided by LaTeX itself and by the packages this
# documentation uses (amsmath, amssymb, amsthm, geometry, hyperref).
KNOWN = set("""
AA aa AE ae AtBeginDocument DeclareMathOperator DeclareRobustCommand
Delta Downarrow Gamma Im Lambda Leftarrow Leftrightarrow Longleftarrow
Longleftrightarrow Longrightarrow O o OE oe Omega Phi Pi Psi Re Rightarrow
Sigma Theta Uparrow Updownarrow Upsilon Vert Xi aleph alpha amalg and angle
appendix approx approxeq arccos arcsin arctan arg arrowvert ast asymp
author backslash bar because beta bibitem bibliography bibliographystyle
big bigcap bigcirc bigcup bigg biggl biggm biggr bigl bigm bigodot
bigoplus bigotimes bigr bigsqcup bigtriangledown bigtriangleup biguplus
bigvee bigwedge binom bmod boldsymbol bot bowtie boxed brace bracevert
break bullet cap cdot cdotp cdots centering chapter check chi circ circeq
cite cleardoublepage clearpage colon color colorbox cong coprod cos cosh
cot coth csc cup curlyeqprec curlyeqsucc curlyvee curlywedge dag dagger
dashv date ddag ddagger ddot ddots deg definecolor delta det diamond
diamondsuit digamma dim displaystyle div documentclass dot doteq dotfill
dots downarrow ell emph emptyset end enspace ensuremath epsilon eqcirc
eqref eqsim eqslantgtr eqslantless equiv eta exists exp fbox flat footnote
footnotesize forall frac frown gamma gcd ge geq geqq geqslant gets gg ggg
gimel gnapprox gneq gneqq gnsim grave gtrapprox gtrdot gtreqless
gtreqqless gtrless gtrsim hat hbar hbox hfil hfill hline hom hookleftarrow
hookrightarrow hphantom href hrulefill hspace huge hskip hslash hyperref
idotsint iff iiiint iiint iint im imath in include includegraphics indent
inf infty injlim int intercal intertext iota it item itemsep jmath
join kappa ker kill label lambda land langle large lceil ldots le leadsto
left leftarrow leftarrowtail leftharpoondown leftharpoonup leftleftarrows
leftrightarrow leftrightarrows leftrightharpoons leftrightsquigarrow
leftthreetimes leq leqq leqslant lessapprox lessdot lesseqgtr lesseqqgtr
lessgtr lesssim lfloor lg lgroup lhd lim liminf limits limsup linebreak
linewidth listoffigures listoftables ll llbracket llcorner lll ln lnapprox
lneq lneqq lnot lnsim log longleftarrow longleftrightarrow longmapsto
longrightarrow looparrowleft looparrowright lor lozenge lrcorner ltimes
lvert lVert mainmatter makeatletter makeatother makebox maketitle mapsto
marginpar mathbb mathbf mathbin mathcal mathclose mathfrak mathit mathmode
mathnormal mathop mathopen mathord mathpunct mathrel mathring mathrm
mathscr mathsf mathstrut mathtt max mbox mdseries measuredangle medskip
mho mid middle min models mp mskip mu multicolumn multimap nabla natural
ncong ne nearrow neg negthinspace neq newcommand newenvironment newlength
newline newpage newtheorem nexists ngeq ngtr ni nleftarrow nleq nless
nmid noindent nolimits nonumber normalsize not notag notin nparallel
nprec npreceq nrightarrow nshortmid nshortparallel nsim nsubseteq nsucc
nsucceq nsupseteq ntriangleleft ntrianglelefteq ntriangleright
ntrianglerighteq nu nvdash nvDash nVdash nwarrow odot oiiint oiint oint
omega ominus operatorname oplus oslash otimes overbrace overleftarrow
overline overrightarrow overset pagebreak pageref par paragraph parallel
part partial perp phantom phi pi pitchfork pm pmb pmod prec precapprox
preccurlyeq preceq precnapprox precneqq precnsim precsim prime prod
projlim propto protect providecommand psi qed qquad quad raggedright
rangle rceil ref renewcommand rfloor rgroup rhd rho right rightarrow
rightarrowtail rightharpoondown rightharpoonup rightleftarrows
rightleftharpoons rightrightarrows rightsquigarrow rightthreetimes
risingdotseq rm rmfamily rtimes rule rvert rVert scriptscriptstyle
scriptsize scriptstyle searrow sec section setlength setminus sf sffamily
sharp shortmid shortparallel sigma sim simeq sin sinh sl small smallfrown
smallint smallsetminus smallsmile smile space spadesuit sphericalangle
sqcap sqcup sqrt sqsubset sqsubseteq sqsupset sqsupseteq square ss stackrel
star subparagraph subsection subset subseteq subseteqq subsetneq
subsetneqq subsubsection succ succapprox succcurlyeq succeq succnapprox
succneqq succnsim succsim sum sup supset supseteq supseteqq supsetneq
supsetneqq surd swarrow tableofcontents tan tanh tau tbinom text textbf
textbullet textcolor textit textnormal textrm textsc textsf textsl
textstyle textsuperscript texttt textup textwidth tfrac therefore theta
thickapprox thicksim thinspace thispagestyle tilde times tiny title to top
triangle triangledown triangleleft trianglelefteq triangleq triangleright
trianglerighteq tt ttfamily twoheadleftarrow twoheadrightarrow underbrace
underline underset unlhd unrhd uparrow updownarrow uplus upsilon upshape
url usepackage varDelta varepsilon varGamma varkappa varLambda varnothing
varOmega varphi varPhi varpi varPi varprojlim varpropto varPsi varrho
varsigma varSigma varsubsetneq varsubsetneqq varsupsetneq varsupsetneqq
vartheta varTheta vartriangle vartriangleleft vartriangleright varUpsilon
varXi vbox vdash vDash Vdash vdots vec vee veebar verb Vert vert vfill
vline vphantom vspace wedge widehat widetilde wp wr xi xleftarrow
xrightarrow zeta
begin S P newblock LaTeX TeX LaTeXe textbackslash textbar
textasciitilde textasciicircum textunderscore textquotedblleft
textquotedblright textendash textemdash copyright pounds
Big Bigg Bigl Biggl Bigm Biggm Bigr Biggr dfrac
texorpdfstring frontmatter backmatter nobreakspace ldots relax
thebibliography newtheoremstyle theoremstyle qedhere hspace hfil
substack smash overbracket underbracket lefteqn mathinner leftroot
uproot allowdisplaybreaks displaybreak numberwithin shoveleft shoveright
hdotsfor xcancel cancel boxtimes boxplus boxminus boxdot circledast
circledcirc circleddash leqslant geqslant eqcolon coloneq mathchoice
raisebox makeatletter hbadness tolerance emergencystretch sloppy
relpenalty binoppenalty
mathsurround arraystretch tabcolsep arraycolsep abovedisplayskip
belowdisplayskip baselineskip parskip parindent footnotemark footnotetext
label ref pageref caption figure table centerline
""".split())

# Environments LaTeX / the packages define (the file may define more).
KNOWN_ENVS = set("""
abstract align align* aligned alignat alignat* alignedat array Bmatrix
bmatrix cases center description displaymath document enumerate eqnarray
eqnarray* equation equation* figure figure* flalign flalign* flushleft
flushright gather gather* gathered itemize list matrix minipage multline
multline* picture pmatrix proof quotation quote smallmatrix split subarray
subequations tabbing table table* tabular tabular* thebibliography
theorem titlepage trivlist verbatim verse Vmatrix vmatrix
""".split())

CS = re.compile(r'\\([A-Za-z@]+|.)', re.S)


def strip_comments(text):
    """Remove % comments, honouring \\% and keeping line structure."""
    out = []
    for line in text.split('\n'):
        i, n, kept = 0, len(line), []
        while i < n:
            ch = line[i]
            if ch == '\\' and i + 1 < n:
                kept.append(line[i:i + 2])
                i += 2
                continue
            if ch == '%':
                break
            kept.append(ch)
            i += 1
        out.append(''.join(kept))
    return '\n'.join(out)


def verb_spans(text):
    """Character spans occupied by \\verb|...| and verbatim environments."""
    spans = []
    for m in re.finditer(r'\\verb(\*?)(.)', text):
        delim = m.group(2)
        end = text.find(delim, m.end())
        spans.append((m.start(), (end + 1) if end >= 0 else len(text)))
    for m in re.finditer(r'\\begin\{(verbatim\*?|lstlisting)\}(.*?)\\end\{\1\}',
                         text, re.S):
        spans.append((m.start(), m.end()))
    return spans


def blank(text, spans):
    """Replace each span with spaces, preserving offsets and newlines."""
    chars = list(text)
    for a, b in spans:
        for i in range(a, min(b, len(chars))):
            if chars[i] != '\n':
                chars[i] = ' '
    return ''.join(chars)


def lineno(text, pos):
    return text.count('\n', 0, pos) + 1


def check(path):
    raw = open(path, encoding='utf-8').read()
    text = strip_comments(raw)
    text = blank(text, verb_spans(text))
    errs = []
    warns = []

    def err(pos, msg):
        errs.append('%s:%d: %s' % (path, lineno(text, pos), msg))

    def warn(pos, msg):
        warns.append('%s:%d: warning: %s' % (path, lineno(text, pos), msg))

    # --- environments ----------------------------------------------------
    stack = []
    for m in re.finditer(r'\\(begin|end)\s*\{([^}]*)\}', text):
        kind, name = m.group(1), m.group(2)
        if kind == 'begin':
            stack.append((name, m.start()))
        else:
            if not stack:
                err(m.start(), r'\end{%s} with no matching \begin' % name)
            elif stack[-1][0] != name:
                err(m.start(), r'\end{%s} closes \begin{%s} (line %d)'
                    % (name, stack[-1][0], lineno(text, stack[-1][1])))
                stack.pop()
            else:
                stack.pop()
    for name, pos in stack:
        err(pos, r'\begin{%s} is never closed' % name)

    # --- braces ----------------------------------------------------------
    depth, opens = 0, []
    i, n = 0, len(text)
    while i < n:
        c = text[i]
        if c == '\\' and i + 1 < n:
            i += 2
            continue
        if c == '{':
            opens.append(i)
            depth += 1
        elif c == '}':
            if depth == 0:
                err(i, 'unmatched }')
            else:
                depth -= 1
                opens.pop()
        i += 1
    for pos in opens:
        err(pos, 'unmatched {')

    # --- maths delimiters -------------------------------------------------
    i, n, mstack = 0, len(text), []
    while i < n:
        c = text[i]
        if c == '\\' and i + 1 < n:
            nxt = text[i + 1]
            if nxt == '[':
                mstack.append((r'\[', i))
            elif nxt == ']':
                if mstack and mstack[-1][0] == r'\[':
                    mstack.pop()
                else:
                    err(i, r'\] with no matching \[')
            elif nxt == '(':
                mstack.append((r'\(', i))
            elif nxt == ')':
                if mstack and mstack[-1][0] == r'\(':
                    mstack.pop()
                else:
                    err(i, r'\) with no matching \(')
            i += 2
            continue
        if c == '$':
            tok = '$$' if text[i:i + 2] == '$$' else '$'
            if mstack and mstack[-1][0] == tok:
                mstack.pop()
            elif mstack and mstack[-1][0] in ('$', '$$'):
                err(i, 'mixed %s and %s' % (mstack[-1][0], tok))
                mstack.pop()
            else:
                mstack.append((tok, i))
            i += len(tok)
            continue
        i += 1
    for tok, pos in mstack:
        err(pos, 'unclosed %s' % tok)

    # --- labels and references -------------------------------------------
    labels = {}
    for m in re.finditer(r'\\label\s*\{([^}]*)\}', text):
        if m.group(1) in labels:
            err(m.start(), r'\label{%s} defined twice (first at line %d)'
                % (m.group(1), lineno(text, labels[m.group(1)])))
        labels[m.group(1)] = m.start()
    refs = {}
    for m in re.finditer(r'\\(?:eq|page|auto|name|c)?ref\s*\{([^}]*)\}', text):
        for key in m.group(1).split(','):
            refs.setdefault(key.strip(), m.start())
    for key, pos in sorted(refs.items(), key=lambda kv: kv[1]):
        if key not in labels:
            err(pos, 'reference to undefined label {%s}' % key)
    for key, pos in sorted(labels.items(), key=lambda kv: kv[1]):
        if key not in refs:
            warn(pos, 'label {%s} is never referenced' % key)

    # --- citations --------------------------------------------------------
    items = {}
    for m in re.finditer(r'\\bibitem\s*(?:\[[^\]]*\])?\s*\{([^}]*)\}', text):
        if m.group(1) in items:
            err(m.start(), r'\bibitem{%s} defined twice' % m.group(1))
        items[m.group(1)] = m.start()
    cites = {}
    for m in re.finditer(r'\\(?:no)?cite[a-zA-Z]*\s*(?:\[[^\]]*\])*\s*\{([^}]*)\}',
                         text):
        for key in m.group(1).split(','):
            cites.setdefault(key.strip(), m.start())
    if items:
        for key, pos in sorted(cites.items(), key=lambda kv: kv[1]):
            if key not in items:
                err(pos, 'citation of undefined bibitem {%s}' % key)
        for key, pos in sorted(items.items(), key=lambda kv: kv[1]):
            if key not in cites:
                warn(pos, r'\bibitem{%s} is never cited' % key)

    # --- control sequences -------------------------------------------------
    defined = set()
    for m in re.finditer(
            r'\\(?:re|provide)?newcommand\*?\s*\{?\\([A-Za-z@]+)\}?', text):
        defined.add(m.group(1))
    for m in re.finditer(r'\\DeclareMathOperator\*?\s*\{\\([A-Za-z@]+)\}', text):
        defined.add(m.group(1))
    for m in re.finditer(r'\\newtheorem\*?\s*\{([^}]*)\}', text):
        KNOWN_ENVS.add(m.group(1))
    for m in re.finditer(r'\\newenvironment\*?\s*\{([^}]*)\}', text):
        KNOWN_ENVS.add(m.group(1))
    # Names that appear only as environment or package arguments.
    argonly = set()
    for m in re.finditer(r'\\(?:begin|end)\s*\{([^}]*)\}', text):
        argonly.add(m.group(1))
    unknown = {}
    for m in CS.finditer(text):
        name = m.group(1)
        if not name.isalpha():
            continue
        if (name in KNOWN or name in defined or name in KNOWN_ENVS
                or name in argonly):
            continue
        unknown.setdefault(name, m.start())
    for name, pos in sorted(unknown.items(), key=lambda kv: kv[1]):
        err(pos, r'\%s is not defined in this file and is not a known '
                 'LaTeX/AMS command' % name)

    # Environments used but neither built in nor declared here.
    for m in re.finditer(r'\\begin\s*\{([^}*]*)\*?\}', text):
        if m.group(1) not in KNOWN_ENVS:
            err(m.start(), 'environment {%s} is not declared in this file '
                           'and is not a known LaTeX/AMS environment'
                % m.group(1))

    errs.sort(key=lambda s: int(s.split(':')[1]))
    warns.sort(key=lambda s: int(s.split(':')[1]))
    return errs, warns


def main(argv):
    if len(argv) < 2:
        sys.stderr.write(__doc__)
        return 2
    pedantic = '--pedantic' in argv[1:]
    paths = [a for a in argv[1:] if not a.startswith('-')]
    status = 0
    for path in paths:
        errs, warns = check(path)
        for e in errs:
            print(e)
        if pedantic:
            for w in warns:
                print(w)
        if errs:
            print('%s: %d problem%s' % (path, len(errs),
                                        '' if len(errs) == 1 else 's'))
            status = 1
        else:
            print('%s: ok (%d warning%s; --pedantic to list them)'
                  % (path, len(warns), '' if len(warns) == 1 else 's')
                  if warns else '%s: ok' % path)
    return status


if __name__ == '__main__':
    sys.exit(main(sys.argv))
