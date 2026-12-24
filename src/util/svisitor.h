#ifndef SEXPR_VISITOR_INCLUDED
#define SEXPR_VISITOR_INCLUDED

#include "util/sexpr.h"
#include <map>
#include <set>

#include "util/sexpr-keywords.h"

class Scheme_interpreter;

// singleton shorthand map
struct SExpr_macro_aliases
{
  map<sstring,sstring> short2long;
  map<sstring,bool> warned;
  SExpr_macro_aliases();
  const sstring& expand(const sstring& op);  // returns op itself if it is not an alias
};
extern SExpr_macro_aliases sexpr_macro_aliases;

// abstract SExpr visitor class
struct SExpr_visitor
{
  // typedefs
  typedef SExpr::SExprIter SExprIter;
  // virtual destructor
  virtual ~SExpr_visitor() { }
  // virtual visitor method
  virtual void visit (SExpr& sexpr) { }
  // preorder & postorder visit wrappers
  void log_visit (SExpr& sexpr);
  void preorder_visit (SExpr& sexpr);
  void postorder_visit (SExpr& sexpr);
};

// SExpr file operations
struct SExpr_file_operations : SExpr_visitor
{
  // methods
  void visit (SExpr& sexpr);
};

// The names that the Scheme blocks in a tree bind, by define, lambda or any of
// the let forms. Collected once before expansion and once after, the two sets
// say whether expansion rewrote a binding: a name bound afterwards that was not
// bound before is one a macro put there, and the Scheme now binds the macro's
// value rather than the name the file wrote. Comparing the sets is what makes
// that exact, since a macro replacing the same name somewhere else in the
// grammar, away from any Scheme, is no collision at all.
struct SExpr_scheme_bindings : SExpr_visitor
{
  // data
  set<sstring> name;
  // methods
  void visit (SExpr& sexpr);
};

// Keeps the contents of (&literal ...) out of macro expansion. stash() lifts
// them out of the tree, leaving a placeholder atom in the form's place, and
// restore() puts them back where the placeholder is; run the two either side of
// the expansion passes. Lifting them out, rather than asking the expansion to
// skip them, is what makes the guarantee independent of how the visitors walk
// the tree. A (&literal ...) nested inside another is redundant, and is
// unwrapped on the way back in rather than left in the grammar.
struct SExpr_literals : SExpr_visitor
{
  // data
  vector<list<SExpr> > stashed;
  // methods
  void visit (SExpr& sexpr);  // the stashing half; call it through preorder_visit
  // Puts the contents back. Inside a Scheme block the (&literal ...) form goes
  // with them, since the interpreter has to see the code itself; elsewhere the
  // form is kept, so that a later expansion pass holds the contents back again.
  // unwrap() drops whatever forms are left once no pass remains.
  void restore (SExpr& sexpr, bool in_scheme = false);
  bool empty() const { return stashed.empty(); }
  static bool is_literal (const SExpr& sexpr);  // a (&literal ...) form
  static void unwrap (SExpr& sexpr);  // drop (&literal ...) wrappers, keeping their contents
private:
  sstring placeholder (size_t n) const;
  bool placeholder_index (const sstring& atom, size_t& n) const;
};

// SExpr substitutions, iterators & replacements
struct SExpr_macros : SExpr_visitor
{
  // data
  map<sstring,sstring,less<> > replace;  // substitutions (less<> lets atoms be looked up without converting them to sstring's)
  map<sstring,vector<sstring> > foreach;  // predefined "foreach" lists
  // Macro names a pass after this one will expand, as for
  // SExpr_list_operations. A loop cannot wait for that pass, since nothing runs
  // a loop twice, so one of these in a loop's range or list is an error rather
  // than a count of zero. Empty unless a pass really is coming. defer_reason is
  // what the error adds by way of explanation: this layer knows that something
  // comes later, and the caller knows what.
  set<sstring> defer;
  sstring defer_reason;
  // methods
  void visit (SExpr& sexpr);
  void visit_child (SExpr& sexpr, SExprIter& child_iter, list<SExprIter>& erase_list);
  void visit_and_reap (SExpr& sexpr);  // cleans up erased children
  void handle_replace (SExpr& sexpr);
  void expand_foreach (SExpr& parent_sexpr, SExprIter& parent_pos, unsigned int element_offset, const vector<sstring>& foreach_list, list<SExprIter>& erase_list);
};

// SExpr list & logic operations
struct SExpr_list_operations : SExpr_visitor
{
  // Macro names that a pass after this one will expand. An operation over one
  // of these is left in the tree for that pass, rather than read now with the
  // macro's name in place of a number, which would make it zero. Empty unless a
  // pass really is coming, so that a macro nothing will expand again -- a tree
  // macro in a run with no tree -- is read as before; see
  // ECFG_builder::expand_macros.
  set<sstring> defer;
  // methods
  void visit (SExpr& sexpr);
};

// Evaluates the Scheme blocks in an SExpr tree:
//  (&scheme EXPR...)          is replaced by the values of the expressions
//  (&scheme-discard EXPR...)  is evaluated for its side effects, then removed
// using the process-wide embedded Scheme interpreter (Scheme_interpreter::shared()).
class SExpr_Scheme_evaluator
{
public:
  virtual ~SExpr_Scheme_evaluator() { }
  // Prepares the interpreter, defining any extra functions this evaluator
  // provides. Must be called before expand_Scheme_expressions.
  void initialize();
  // True if the tree contains any eval/exec blocks.
  static bool contains_Scheme_expressions (const SExpr& sexpr, const char* eval_keyword = SEXPR_EVAL, const char* eval_discard_keyword = SEXPR_EXEC);
  // Expand all eval/exec blocks in an SExpr tree.
  void expand_Scheme_expressions (SExpr& sexpr, const char* eval_keyword = SEXPR_EVAL, const char* eval_discard_keyword = SEXPR_EXEC) const;
  // Evaluate sexpr as a Scheme expression; return the result as an SExpr.
  static SExpr evaluate_sexpr (SExpr& sexpr);
  // Evaluate all children of sexpr except the first; return the list of
  // results, omitting unspecified values (such as the value of a define).
  static SExpr evaluate_values (SExpr& sexpr);
  static bool is_quote_prefix (const SExpr& sexpr);  // a quote, quasiquote, unquote or unquote-splicing atom

protected:
  // Override to define extra Scheme functions and variables. Called by initialize().
  virtual void register_functions (Scheme_interpreter& scheme) { }

private:
  bool initialized = false;
};

#endif /* SEXPR_VISITOR_INCLUDED */
