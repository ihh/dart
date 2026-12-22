# Conventions for this repository

## Documentation states what is true now

Write every document, comment and commit message as a description of the
code and the mathematics as they stand. Do not narrate past errors.

This means no sentences of the form "an earlier version did X, which was
wrong", "this used to be computed as Y", "the bug here was Z", or "source S
states this three different ways, and here is the reconciliation". A reader
needs to know what is true, not the route by which it was arrived at. The
history is in `git log`; that is what it is for, and a document that
duplicates it ages badly and doubles the surface that can go stale.

Two things this rule does **not** forbid.

- **Present-tense compatibility facts.** "`-lp` prunes in log space, as
  earlier versions did by default; use it to reproduce earlier results" is
  about an option that exists today and what it is for. Keep it.
- **Reporting a defect that is still live.** An audit or a bug report
  exists to say what is currently wrong so that it can be fixed; see
  `doc/EM-audit.md`. Once such a finding is fixed, the fix is described in
  the documentation as the way the code works, and the finding is not
  carried forward as a story.

When a correction is made to something derived from an outside source,
state the correct result and attribute the source. Do not set the source's
version against the corrected one in the text.

## Attribution in derived documents

`doc/EM-theory.tex` is derived from four source manuscripts, labelled [P],
[M], [I] and [T] in its Section 1.2. Results carry the label of the source
they come from, and steps that are not in any source are marked with an
`Interpolation` environment and collected in its final appendix. Keep that
up: it is provenance, not history, and it is what makes the derivation
auditable.
