#ifndef SEXPR_VISITOR_INCLUDED
#define SEXPR_VISITOR_INCLUDED

#include "util/sexpr.h"
#include <map>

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

// SExpr substitutions, iterators & replacements
struct SExpr_macros : SExpr_visitor
{
  // data
  map<sstring,sstring,less<> > replace;  // substitutions (less<> lets atoms be looked up without converting them to sstring's)
  map<sstring,vector<sstring> > foreach;  // predefined "foreach" lists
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
