#ifndef ECFG_SCHEME_INCLUDED
#define ECFG_SCHEME_INCLUDED

// xrate's extensions to the embedded Scheme interpreter: Stockholm alignment
// and Newick tree objects, and procedures that run xrate itself
// (see doc/XrateScheme.md).

#include "util/svisitor.h"
#include "util/scheme.h"
#include "seq/stockholm.h"
#include "ecfg/ecfg.h"

// Defines the Stockholm, Newick and xrate procedures in an interpreter
// (only the first call for a given interpreter has any effect).
void register_xrate_scheme_functions (Scheme_interpreter& scheme);

// Convert a grammar (with optional training counts) and its alphabet to a
// Scheme list of the form ((grammar ...) (alphabet ...)).
sexp ecfg_to_scheme (Scheme_interpreter& scheme, const ECFG_scores& ecfg, const ECFG_counts* counts = nullptr);

// Evaluates the Scheme blocks of a grammar. The variable 'alignment' is bound
// to the alignment the grammar is being expanded for (or #f if there is none)
// for as long as the evaluator exists; its previous value is then restored.
class ECFG_Scheme_evaluator : public SExpr_Scheme_evaluator
{
public:
  explicit ECFG_Scheme_evaluator (const Stockholm* stock = nullptr);
  ~ECFG_Scheme_evaluator() override;
  ECFG_Scheme_evaluator (const ECFG_Scheme_evaluator&) = delete;
  ECFG_Scheme_evaluator& operator= (const ECFG_Scheme_evaluator&) = delete;

protected:
  void register_functions (Scheme_interpreter& scheme) override;

private:
  const Stockholm* stock;
  Scheme_interpreter* bound_in = nullptr;  // interpreter in which 'alignment' was bound
  sexp previous_alignment = SEXP_FALSE;     // protected from garbage collection while bound_in is set
};

#endif /* ECFG_SCHEME_INCLUDED */
