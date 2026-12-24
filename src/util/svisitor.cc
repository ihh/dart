#include <glob.h>

#include "util/svisitor.h"
#include "util/logfile.h"
#include "util/vector_output.h"
#include "util/scheme.h"

SExpr_macro_aliases::SExpr_macro_aliases()
{

#define SHORT(X) short2long[SEXPR_SHORTHAND_ ## X] = SEXPR_ ## X ;

  SHORT(CONCATENATE);
  SHORT(SUM);
  SHORT(MULTIPLY);
  SHORT(DIVIDE);
  SHORT(SUBTRACT);
  SHORT(MODULUS);
  SHORT(CONDITIONAL);
  SHORT(EQUALS);
  SHORT(NOT_EQUALS);
  SHORT(GREATER);
  SHORT(LESS);
  SHORT(GEQ);
  SHORT(LEQ);

}

const sstring& SExpr_macro_aliases::expand (const sstring& op)
{
  const map<sstring,sstring>::const_iterator alias = short2long.find(op);
  if (alias == short2long.end())
    return op;
  const sstring& expanded = alias->second;
  if (warned.find(op) == warned.end())
    {
      CLOGERR << "Preprocessor warning: Macro shorthand (" << op << " ARGS) can be confusing; consider (" << expanded << " ARGS) instead\n";
      warned[op] = 1;
    }
  return expanded;
}

SExpr_macro_aliases sexpr_macro_aliases;

void SExpr_visitor::preorder_visit (SExpr& sexpr)
{
  log_visit (sexpr);
  for_contents (list<SExpr>, sexpr.child, c)
    preorder_visit (*c);
}

void SExpr_visitor::postorder_visit (SExpr& sexpr)
{
  for_contents (list<SExpr>, sexpr.child, c)
    postorder_visit (*c);
  log_visit (sexpr);
}

void SExpr_visitor::log_visit (SExpr& sexpr)
{
  // log pre-visit
  if (CTAGGING(-1,SEXPR_MACROS))
    CL << "Visiting " << sexpr << '\n';

  // do the visit
  visit (sexpr);

  // log post-visit
  if (CTAGGING(-2,SEXPR_MACROS))
    CL << "Post-visit: " << sexpr << '\n';
}

void SExpr_file_operations::visit (SExpr& parent_sexpr)
{
  // prepare list of include statement nodes to erase
  list<SExpr::SExprIter> erase_pos;

  // follow includes
  for_iterator (SExprIter, child_iter, parent_sexpr.child.begin(), parent_sexpr.child.end())
    {
      SExpr& sexpr = *child_iter;
      if (sexpr.is_list() && !sexpr.child.empty() && sexpr[0].is_atom())
	{
	  sstring op (sexpr[0].atom);  // make a copy, not a reference, since we will be tampering with the expression
	  CTAG(2,SEXPR_MACROS) << "Considering " << op << '\n';
	  op = sexpr_macro_aliases.expand(op);
	  // functions with one atomic argument
	  if (op == SEXPR_INCLUDE)
	    {
	      const vector<sstring> raw_includes = sexpr.atoms_to_strings (1);
	      vector<sstring> globbed_includes;

	      // expand globs
	      for_const_contents (vector<sstring>, raw_includes, raw_include)
		{
		  glob_t glob_str;
		  // GLOB_NOCHECK: a pattern that matches nothing is returned as is,
		  // so that a missing file is reported rather than silently skipped.
		  // GLOB_BRACE and GLOB_TILDE are GNU extensions (absent from musl,
		  // and hence from WebAssembly builds).
		  int glob_flags = GLOB_NOCHECK;
#ifdef GLOB_BRACE
		  glob_flags |= GLOB_BRACE;
#endif
#ifdef GLOB_TILDE
		  glob_flags |= GLOB_TILDE;
#endif
		  if (glob (raw_include->c_str(), glob_flags, nullptr, &glob_str) != 0)
		    THROWEXPR ("Could not expand file name " << *raw_include);
		  for (unsigned int g = 0; g < glob_str.gl_pathc; ++g)
		    {
		      const char* const glob_path = glob_str.gl_pathv[g];
		      CTAG(1,SEXPR_MACROS) << " Path #" << g+1 << " from glob expansion of " << *raw_include << " is " << glob_path << '\n';
		      globbed_includes.push_back (sstring (glob_path));
		    }
		  globfree (&glob_str);
		}

	      // loop over glob expansions
	      for_const_contents (vector<sstring>, globbed_includes, arg)
		{
		  CTAG(2,SEXPR_MACROS SEXPR_INCLUDE) << "Including file " << *arg << '\n';
		  
		  SExpr_file included_file (arg->c_str());
		  parent_sexpr.child.insert (child_iter, included_file.sexpr.child.begin(), included_file.sexpr.child.end());
		}
	      erase_pos.push_back (child_iter);
	    }
	}
    }

  // erase the include statements
  for_contents (list<SExpr::SExprIter>, erase_pos, erase_iter)
    parent_sexpr.child.erase (*erase_iter);
}


// A binding position holds either one name, as in (define x 1) or
// (lambda args ...), or a list of them, as in (define (f a b) ...).
static void add_bound_names (const SExpr& sexpr, set<sstring>& name)
{
  if (sexpr.is_atom())
    name.insert (sstring (sexpr.atom));
  else
    for_const_contents (list<SExpr>, sexpr.child, c)
      if (c->is_atom())
	name.insert (sstring (c->atom));
}

static void collect_scheme_bindings (const SExpr& sexpr, set<sstring>& name)
{
  if (sexpr.is_list() && !sexpr.child.empty() && sexpr.child.front().is_atom())
    {
      const sstring op (sexpr.child.front().atom);
      list<SExpr>::const_iterator arg = sexpr.child.begin();
      ++arg;
      if (arg != sexpr.child.end())
	{
	  if (op == sstring ("define") || op == sstring ("define-values")
	      || op == sstring ("lambda"))
	    add_bound_names (*arg, name);
	  else if (op == sstring ("let") || op == sstring ("let*")
		   || op == sstring ("letrec") || op == sstring ("letrec*"))
	    {
	      if (arg->is_atom())  // a named let: the name, then the bindings
		{
		  name.insert (sstring (arg->atom));
		  ++arg;
		}
	      if (arg != sexpr.child.end())
		for_const_contents (list<SExpr>, arg->child, b)
		  add_bound_names (b->is_list() && !b->child.empty()
				   ? b->child.front() : *b, name);
	    }
	}
    }
  for_const_contents (list<SExpr>, sexpr.child, c)
    collect_scheme_bindings (*c, name);
}

void SExpr_scheme_bindings::visit (SExpr& sexpr)
{
  for_const_contents (list<SExpr>, sexpr.child, c)
    if (c->is_list() && !c->child.empty() && c->child.front().is_atom())
      {
	const sstring op (c->child.front().atom);
	if (op == sstring (SEXPR_EVAL) || op == sstring (SEXPR_EXEC))
	  collect_scheme_bindings (*c, name);
      }
}

bool SExpr_literals::is_literal (const SExpr& sexpr)
{
  return sexpr.is_list() && !sexpr.child.empty() && sexpr.child.front().is_atom()
    && sstring (sexpr.child.front().atom) == SEXPR_LITERAL;
}

sstring SExpr_literals::placeholder (size_t n) const
{
  sstring p;
  p << SEXPR_LITERAL << '-' << n;
  return p;
}

bool SExpr_literals::placeholder_index (const sstring& atom, size_t& n) const
{
  const sstring prefix = sstring (SEXPR_LITERAL) + sstring ("-");
  if (atom.size() <= prefix.size() || atom.substr (0, prefix.size()) != prefix)
    return false;
  const sstring digits = atom.substr (prefix.size(), atom.size() - prefix.size());
  for (sstring::const_iterator c = digits.begin(); c != digits.end(); ++c)
    if (!isdigit ((unsigned char) *c))
      return false;
  n = (size_t) digits.to_int();
  return n < stashed.size();
}

void SExpr_literals::unwrap (SExpr& sexpr)
{
  bool again = true;
  while (again)
    {
      again = false;
      list<SExprIter> erase;
      for_iterator (SExprIter, c, sexpr.child.begin(), sexpr.child.end())
	if (is_literal (*c))
	  {
	    // put the contents where the form was, and drop the form
	    sexpr.child.splice (c, c->child, ++c->child.begin(), c->child.end());
	    erase.push_back (c);
	    again = true;
	  }
      for_contents (list<SExprIter>, erase, e)
	sexpr.child.erase (*e);
    }
  for_contents (list<SExpr>, sexpr.child, c)
    unwrap (*c);
}

void SExpr_literals::visit (SExpr& parent_sexpr)
{
  for_contents (list<SExpr>, parent_sexpr.child, c)
    if (is_literal (*c))
      {
	CTAG(2,SEXPR_MACROS) << "Holding " << *c << " back from expansion\n";
	// Lift the contents out, leaving an atom behind. preorder_visit goes on
	// to descend into that atom, which has nothing in it, so a (&literal
	// ...) nested in these contents is never stashed separately; unwrap()
	// deals with it when they come back.
	stashed.push_back (list<SExpr>());
	stashed.back().splice (stashed.back().end(), c->child,
			       ++c->child.begin(), c->child.end());
	c->child.clear();
	c->atom = placeholder (stashed.size() - 1);
      }
}

static bool is_scheme_block (const SExpr& sexpr)
{
  if (!sexpr.is_list() || sexpr.child.empty() || !sexpr.child.front().is_atom())
    return false;
  const sstring op (sexpr.child.front().atom);
  return op == sstring (SEXPR_EVAL) || op == sstring (SEXPR_EXEC);
}

void SExpr_literals::restore (SExpr& parent_sexpr, bool in_scheme)
{
  list<SExprIter> erase;
  for_iterator (SExprIter, c, parent_sexpr.child.begin(), parent_sexpr.child.end())
    {
      size_t n = 0;
      if (c->is_atom() && placeholder_index (sstring (c->atom), n))
	{
	  SExpr held;
	  held.child.swap (stashed[n]);
	  if (in_scheme)
	    unwrap (held);
	  else
	    {
	      // wrap the contents up again, for the next pass to hold back
	      SExpr form;
	      form.child.push_back (SExpr (SEXPR_LITERAL));
	      form.child.splice (form.child.end(), held.child);
	      held.child.push_back (SExpr());
	      held.child.back().child.swap (form.child);
	    }
	  parent_sexpr.child.splice (c, held.child);
	  erase.push_back (c);
	}
      else
	restore (*c, in_scheme || is_scheme_block (*c));
    }
  for_contents (list<SExprIter>, erase, e)
    parent_sexpr.child.erase (*e);
}

// A loop whose range or list still names a macro that only a later pass expands
// would run the wrong number of times -- zero, where the name is read as a
// number -- and no pass runs it again. Say so instead.
static void check_loop_bounds (const sstring& op, const SExpr& bounds,
			       const set<sstring>& defer, const sstring& reason)
{
  if (defer.empty())
    return;
  for_const_contents (list<SExpr>, bounds.child, c)
    if (c->is_atom() && defer.count (sstring (c->atom)))
      THROWEXPR ("The iteration " << op << " is over " << sstring (c->atom)
		 << ", which a later pass expands, and nothing runs an iteration twice."
		 << (reason.size() ? sstring (" ") + reason : sstring()));
}

void SExpr_macros::visit (SExpr& parent_sexpr)
{
  // process substitutions at top level
  handle_replace (parent_sexpr);

  // look at children
  visit_and_reap (parent_sexpr);
}

void SExpr_macros::visit_and_reap (SExpr& parent_sexpr)
{
  list<SExprIter> erase;  // temporary list of positions to erase
  for_iterator (SExprIter, child_iter, parent_sexpr.child.begin(), parent_sexpr.child.end())
    visit_child (parent_sexpr, child_iter, erase);
  for_contents (list<SExprIter>, erase, erase_iter)
    parent_sexpr.child.erase (*erase_iter);
}

void SExpr_macros::handle_replace (SExpr& sexpr)
{
  if (sexpr.is_atom())
    {
      const map<sstring,sstring,less<> >::const_iterator replace_iter = replace.find (sexpr.atom);
      if (replace_iter != replace.end())
	sexpr.atom = replace_iter->second;
    }
}

void SExpr_macros::visit_child (SExpr& parent_sexpr, SExprIter& child_iter, list<SExprIter>& erase)
{
  SExpr& sexpr = *child_iter;
  // macros
  if (sexpr.is_list() && !sexpr.child.empty() && sexpr[0].is_atom())
    {
      // process substitutions one level down
      for_contents (list<SExpr>, sexpr.child, grandchild)
	handle_replace (*grandchild);
      // parse the operation
      sstring op (sexpr[0].atom);  // make a copy, not a reference, since we will be tampering with the expression
      CTAG(2,SEXPR_MACROS) << "Considering " << op << '\n';
      op = sexpr_macro_aliases.expand(op);
      if (op == SEXPR_WARN)       // warn
	{
	  // expand any macros in the warning text (disgusting hack)
	  SExpr_list_operations list_ops;
	  preorder_visit (sexpr);
	  list_ops.postorder_visit (sexpr);
	  // print the warning
	  CLOGERR << sexpr.atoms_to_strings(1) << '\n';
	  erase.push_back (child_iter);
	}
      else if (op == SEXPR_DEFINE)       // define
	{
	  CTAG(1,SEXPR_MACROS) << "Processing constant definition\n";
	  if (sexpr.child.size() == 3 && sexpr[1].is_atom() && sexpr[2].is_atom())
	    {
	      replace[sexpr[1].atom] = sexpr[2].atom;
	      erase.push_back (child_iter);
	    }
	  else
	    THROWEXPR ("Bad format for constant definition: " << sexpr);
	}
      else if (op == SEXPR_FOREACH)       // foreach
	{
	  CTAG(1,SEXPR_MACROS) << "Processing explicit iteration\n";
	  if (sexpr.child.size() >= 4 && sexpr[2].is_list())
	    {
	      // expand any macros in the arguments (hack hack hack)
	      SExpr_list_operations list_ops;
	      preorder_visit (sexpr[2]);
	      list_ops.postorder_visit (sexpr[2]);
	      check_loop_bounds (op, sexpr[2], defer, defer_reason);
	      // do the iteration
	      const vector<sstring> foreach_list = sexpr[2].atoms_to_strings();
	      expand_foreach (parent_sexpr, child_iter, 3, foreach_list, erase);
	    }
	  else
	    THROWEXPR ("Bad format for explicit iteration: " << sexpr);
	}
      else if (op == SEXPR_FOREACH_INT)       // foreach integer in range
	{
	  CTAG(1,SEXPR_MACROS) << "Processing iteration over integer range\n";
	  if (sexpr.child.size() >= 4 && sexpr[2].is_list() && sexpr[2].child.size() == 2 && sexpr[2][0].is_atom() && sexpr[2][1].is_atom())
	    {
	      // expand macros in the range expression (so hacky)
	      SExpr_list_operations list_ops;
	      for_contents (list<SExpr>, sexpr[2].child, great_grandchild)
		{
		  preorder_visit (*great_grandchild);
		  list_ops.postorder_visit (*great_grandchild);
		}
	      check_loop_bounds (op, sexpr[2], defer, defer_reason);
	      // do the iteration
	      vector<sstring> foreach_list;
	      for (int i = sexpr[2][0].atom.to_int(); i <= sexpr[2][1].atom.to_int(); ++i)
		{
		  sstring s;
		  s << i;
		  foreach_list.push_back (s);
		}
	      expand_foreach (parent_sexpr, child_iter, 3, foreach_list, erase);
	    }
	  else
	    THROWEXPR ("Bad format for integer range iteration: " << sexpr);
	}
      else if (foreach.find (op) != foreach.end())       // other iterations
	{	
	  CTAG(1,SEXPR_MACROS) << "Processing pre-defined iteration\n";
	  if (sexpr.child.size() >= 3)
	    expand_foreach (parent_sexpr, child_iter, 2, foreach[op], erase);
	  else
	    THROWEXPR ("Bad format for preset iteration: " << sexpr);
	}
    }
}

void SExpr_macros::expand_foreach (SExpr& parent_sexpr, SExprIter& parent_pos, unsigned int element_offset, const vector<sstring>& foreach_list, list<SExprIter>& erase)
{
  SExpr& foreach_sexpr = *parent_pos;
  if (CTAGGING(-2,SEXPR_MACROS))
    CL << "About to expand iteration: " << foreach_sexpr << '\n';

  if (!foreach_sexpr[1].is_atom())
    THROWEXPR ("Term following '" << foreach_sexpr[0].atom << "' should be a variable name, but is a list: " << foreach_sexpr);
  const sstring& foreach_var = foreach_sexpr[1].atom;
  if (replace.find (foreach_var) != replace.end())
    THROWEXPR ("Iterator variable '" << foreach_var << "' is already in use: " << foreach_sexpr);

  list<SExpr>::const_iterator
    element_begin = foreach_sexpr.child.begin(),
    element_end = foreach_sexpr.child.end();
  while (element_offset--)
    ++element_begin;
  for_const_contents (vector<sstring>, foreach_list, foreach_val)
    {
      CTAG(0,SEXPR_MACROS SEXPR_EXPAND) << "Expanding " << foreach_var << " to " << *foreach_val << '\n';
      replace[foreach_var] = *foreach_val;
      for_iterator (list<SExpr>::const_iterator, element_iter, element_begin, element_end)
	{
	  SExprIter new_child = parent_sexpr.child.insert (parent_pos, *element_iter);
	  const unsigned int old_erase_sz = erase.size();  // hacky way of finding out if erase has changed
	  visit_child (parent_sexpr, new_child, erase);
	  // if visit_child added new_child to erase(), then we shouldn't try to visit it.
	  // yeah, this is so hacky and brittle it may not even survive you looking at it. write a proper lisp interpreter.
	  if (old_erase_sz == erase.size())
	    preorder_visit (*new_child);
	  else if (erase.back() == new_child)
	    {
	      // new_child (e.g. a nested iteration) has been expanded, and nothing else refers to it,
	      // so erase it now rather than keeping copies of it until the outermost expansion is finished
	      erase.pop_back();
	      parent_sexpr.child.erase (new_child);
	    }
	}
    }
  replace.erase (foreach_var);
  erase.push_back (parent_pos);
}

// True if the subtree holds one of the macros a later pass will expand; see
// SExpr_list_operations::defer.
static bool holds_deferred_macro (const SExpr& sexpr, const set<sstring>& defer)
{
  if (sexpr.is_atom())
    return defer.count (sstring (sexpr.atom)) > 0;
  for_const_contents (list<SExpr>, sexpr.child, c)
    if (holds_deferred_macro (*c, defer))
      return true;
  return false;
}

// The operations this visitor evaluates, so that the test above is applied to
// those forms alone and not to every list in the grammar.
static bool is_list_operation (const sstring& op)
{
  return op == SEXPR_CONCATENATE || op == SEXPR_SUM || op == SEXPR_MULTIPLY
    || op == SEXPR_MODULUS || op == SEXPR_AND || op == SEXPR_OR
    || op == SEXPR_INT || op == SEXPR_CHR || op == SEXPR_ORD || op == SEXPR_NOT
    || op == SEXPR_DIVIDE || op == SEXPR_SUBTRACT || op == SEXPR_GREATER
    || op == SEXPR_LESS || op == SEXPR_GEQ || op == SEXPR_LEQ
    || op == SEXPR_EQUALS || op == SEXPR_NOT_EQUALS || op == SEXPR_CONDITIONAL;
}

// For the conditional only the condition counts: its branches are expanded in
// the ordinary way whichever one is taken, so a macro in there is no reason to
// wait. Every other operation reads all of its arguments.
static bool defer_operation (const sstring& op, const SExpr& sexpr, const set<sstring>& defer)
{
  if (defer.empty())
    return false;

  list<SExpr>::const_iterator arg = sexpr.child.begin();
  if (op == SEXPR_CONDITIONAL)
    {
      if (sexpr.child.size() < 2)
	return false;
      ++arg;
      return holds_deferred_macro (*arg, defer);
    }

  for (++arg; arg != sexpr.child.end(); ++arg)
    if (holds_deferred_macro (*arg, defer))
      return true;
  return false;
}

void SExpr_list_operations::visit (SExpr& parent_sexpr)
{
  for_iterator (list<SExpr>::iterator, child_iter, parent_sexpr.child.begin(), parent_sexpr.child.end())
    {
      SExpr& sexpr = *child_iter;
      if (sexpr.is_list() && !sexpr.child.empty() && sexpr[0].is_atom())
	{
	  sstring op (sexpr[0].atom);  // make a copy, not a reference, since we will be tampering with the expression
	  CTAG(2,SEXPR_MACROS) << "Considering " << op << '\n';
	  op = sexpr_macro_aliases.expand(op);
	  if (is_list_operation (op) && defer_operation (op, sexpr, defer))
	    {
	      CTAG(2,SEXPR_MACROS) << "Leaving " << op << " for a later pass\n";
	      continue;
	    }
	  // list operations
	  if (op == SEXPR_CONCATENATE || op == SEXPR_SUM || op == SEXPR_MULTIPLY || op == SEXPR_MODULUS
	      || op == SEXPR_AND || op == SEXPR_OR)
	    {
	      CTAG(1,SEXPR_MACROS) << "Processing list operation\n";
	      vector<sstring> atoms = sexpr.atoms_to_strings (1);
	      // wipe the list expression
	      sexpr.child.clear();
	      sexpr.atom.clear();
	      // perform the list operation
	      if (op == SEXPR_CONCATENATE)
		sexpr.atom = sstring::join (atoms, "");
	      else if (op == SEXPR_SUM)
		{
		  double tot = 0.;
		  for_const_contents (vector<sstring>, atoms, a)
		    tot += a->to_double();
		  sexpr.atom << tot;
		}
	      else if (op == SEXPR_MULTIPLY)
		{
		  double tot = 1.;
		  for_const_contents (vector<sstring>, atoms, a)
		    tot *= a->to_double();
		  sexpr.atom << tot;
		}
	      else if (op == SEXPR_AND)
		{
		  bool result = true;
		  for_const_contents (vector<sstring>, atoms, a)
		    result = result && a->to_int();
		  sexpr.atom = result ? SEXPR_TRUE : SEXPR_FALSE;
		}
	      else if (op == SEXPR_OR)
		{
		  bool result = false;
		  for_const_contents (vector<sstring>, atoms, a)
		    result = result || a->to_int();
		  sexpr.atom = result ? SEXPR_TRUE : SEXPR_FALSE;
		}
	      else if (op == SEXPR_MODULUS)
		{
		  if (atoms.size() != 2)
		    THROWEXPR ("Modulus needs exactly two arguments");
		  const int divisor = atoms[1].to_int();
		  if (divisor == 0)
		    THROWEXPR ("Modulus by zero: (" << SEXPR_MODULUS << ' ' << atoms[0] << " 0)");
		  sexpr.atom << (atoms[0].to_int() % divisor);
		}
	      else
		THROWEXPR ("Should never get here");
	    }
	  // functions with one atomic argument
	  else if (op == SEXPR_INT || op == SEXPR_CHR || op == SEXPR_ORD || op == SEXPR_NOT)
	    {
	      CTAG(1,SEXPR_MACROS) << "Processing " << op << '\n';
	      if (sexpr.child.size() != 2 || !sexpr[1].is_atom())
		THROWEXPR ("Expected one integer argument for " << op << ": " << sexpr);
	      const sstring arg = sexpr[1].atom;
	      sexpr.child.clear();
	      sexpr.atom.clear();
	      if (op == SEXPR_INT)
		sexpr.atom << arg.to_int();
	      else if (op == SEXPR_CHR)
		sexpr.atom << (char) arg.to_int();
	      else if (op == SEXPR_ORD)
		sexpr.atom << (int) arg[0];
	      else if (op == SEXPR_NOT)
		sexpr.atom << (arg.to_int() ? SEXPR_FALSE : SEXPR_TRUE);
	      else
		THROWEXPR ("Should never get here");
	    }
	  // functions with two atomic arguments
	  else if (op == SEXPR_DIVIDE || op == SEXPR_SUBTRACT || op == SEXPR_GREATER || op == SEXPR_LESS || op == SEXPR_GEQ || op == SEXPR_LEQ)
	    {
	      CTAG(1,SEXPR_MACROS) << "Processing " << op << '\n';
	      if (sexpr.child.size() != 3 || !sexpr[1].is_atom() || !sexpr[2].is_atom())
		THROWEXPR ("Expected two arguments for " << op << " function: " << sexpr);
	      const sstring arg1 = sexpr[1].atom, arg2 = sexpr[2].atom;
	      sexpr.child.clear();
	      sexpr.atom.clear();
	      if (op == SEXPR_DIVIDE)
		sexpr.atom << (double) (arg1.to_double() / arg2.to_double());
	      else if (op == SEXPR_SUBTRACT)
		sexpr.atom << (double) (arg1.to_double() - arg2.to_double());
	      else if (op == SEXPR_GREATER)
		sexpr.atom << (arg1.to_double() > arg2.to_double() ? SEXPR_TRUE : SEXPR_FALSE);
	      else if (op == SEXPR_LESS)
		sexpr.atom << (arg1.to_double() < arg2.to_double() ? SEXPR_TRUE : SEXPR_FALSE);
	      else if (op == SEXPR_GEQ)
		sexpr.atom << (arg1.to_double() >= arg2.to_double() ? SEXPR_TRUE : SEXPR_FALSE);
	      else if (op == SEXPR_LEQ)
		sexpr.atom << (arg1.to_double() <= arg2.to_double() ? SEXPR_TRUE : SEXPR_FALSE);
	      else
		THROWEXPR ("Should never get here");
	    }
	  // functions with two S-expression arguments returning true or false
	  else if (op == SEXPR_EQUALS || op == SEXPR_NOT_EQUALS)
	    {
	      CTAG(1,SEXPR_MACROS) << "Processing " << op << '\n';
	      if (sexpr.child.size() != 3)
		THROWEXPR ("Expected three terms in " << op << " function: " << sexpr);
	      bool result;
	      if (op == SEXPR_EQUALS)
		result = sexpr[1] == sexpr[2];
	      else if (op == SEXPR_NOT_EQUALS)
		result = sexpr[1] != sexpr[2];
	      else
		THROWEXPR ("Should never get here");
	      sexpr.child.clear();
	      sexpr.atom.clear();
	      sexpr.atom << (result ? SEXPR_TRUE : SEXPR_FALSE);
	    }
	  // conditional function: three arguments, incl. two atoms + one S-expression
	  else if (op == SEXPR_CONDITIONAL)
	    {
	      CTAG(1,SEXPR_MACROS) << "Processing conditional\n";
	      if (sexpr.child.size() != 4 || !sexpr[1].is_atom())
		THROWEXPR ("Bad format for conditional: " << sexpr);
	      SExpr result_sexpr;
	      result_sexpr.swap (sexpr[1].get_atom().to_int() ? sexpr[2] : sexpr[3]);
	      sexpr.swap (result_sexpr);
	    }
	}
    }
}

// SExpr_Scheme_evaluator

void SExpr_Scheme_evaluator::initialize()
{
  if (!initialized)
    {
      register_functions (Scheme_interpreter::shared());
      initialized = true;
    }
}

bool SExpr_Scheme_evaluator::contains_Scheme_expressions (const SExpr& sexpr, const char* eval_keyword, const char* eval_discard_keyword)
{
  if (!sexpr.is_list() || sexpr.child.empty())
    return false;
  const SExpr& first = sexpr.child.front();
  if (first.is_atom() && (first.get_atom() == eval_keyword || first.get_atom() == eval_discard_keyword))
    return true;
  for_const_contents (list<SExpr>, sexpr.child, c)
    if (contains_Scheme_expressions (*c, eval_keyword, eval_discard_keyword))
      return true;
  return false;
}

void SExpr_Scheme_evaluator::expand_Scheme_expressions (SExpr& sexpr, const char* eval_keyword, const char* eval_discard_keyword) const
{
  if (!initialized)
    THROWEXPR ("SExpr_Scheme_evaluator::expand_Scheme_expressions: evaluator not initialized");

  list<SExpr::SExprIter> erase_pos;
  for_contents (list<SExpr>, sexpr.child, c)
    {
      bool is_scheme = false;
      if (c->is_list() && !c->child.empty() && (*c)[0].is_atom())
	{
	  const SExpr_atom& op ((*c)[0].get_atom());
	  if (op == eval_keyword)
	    {
	      // evaluate (&scheme ...) arguments as Scheme expressions; splice the results into sexpr before c
	      SExpr result = evaluate_values (*c);
	      if (result.is_atom())
		sexpr.child.insert (c, result);
	      else
		sexpr.child.insert (c, result.child.begin(), result.child.end());
	      is_scheme = true;
	    }
	  else if (op == eval_discard_keyword)
	    {
	      // evaluate (&scheme-discard ...) arguments as Scheme expressions, discard results
	      evaluate_values (*c);
	      is_scheme = true;
	    }
	}
      if (is_scheme)
	erase_pos.push_back (c);  // mark block for deletion
      else
	expand_Scheme_expressions (*c, eval_keyword, eval_discard_keyword);  // recursively descend
    }

  // erase the Scheme blocks
  for_contents (list<SExpr::SExprIter>, erase_pos, erase_iter)
    sexpr.child.erase (*erase_iter);
}

SExpr SExpr_Scheme_evaluator::evaluate_sexpr (SExpr& sexpr)
{
  Scheme_interpreter& scheme = Scheme_interpreter::shared();
  Scheme_root result (scheme.context(), scheme.eval (sexpr));
  return scheme.to_sexpr (result);
}

bool SExpr_Scheme_evaluator::is_quote_prefix (const SExpr& sexpr)
{
  return sexpr.is_atom() && !sexpr.atom.is_quoted
    && (sexpr.atom == "'" || sexpr.atom == "`" || sexpr.atom == "," || sexpr.atom == ",@");
}

SExpr SExpr_Scheme_evaluator::evaluate_values (SExpr& sexpr)
{
  if (sexpr.is_atom())
    THROWEXPR("SExpr_Scheme_evaluator::evaluate_values called on an atom");
  if (sexpr.is_empty_list())
    THROWEXPR("SExpr_Scheme_evaluator::evaluate_values called on an empty list");

  Scheme_interpreter& scheme = Scheme_interpreter::shared();
  sstring result_string;
  // xrate's S-expression parser reads the quote in 'X or `X (where X is a
  // list) as a separate atom, so join any such prefixes to the next expression
  std::string quote_prefix;
  // iterate over all but the first child
  SExpr::SExprIter iter = sexpr.child.begin();
  for (++iter; iter != sexpr.child.end(); ++iter)
    {
      if (is_quote_prefix (*iter))
	{
	  quote_prefix += iter->atom;
	  continue;
	}
      Scheme_root result (scheme.context(),
			  quote_prefix.empty()
			  ? scheme.eval (*iter)
			  : scheme.eval (scheme.read (quote_prefix + iter->to_parenthesized_string())));
      quote_prefix.clear();
      if (result.value == SEXP_VOID || result.value == SEXP_UNDEF)
	CTAG(3,SCHEME) << "Discarding unspecified return value from Scheme evaluation\n";
      else
	{
	  const std::string text = scheme.write_datum (result);
	  CTAG(3,SCHEME) << "Result of Scheme evaluation: " << text << '\n';
	  result_string << text << ' ';
	}
    }
  if (!quote_prefix.empty())
    THROWEXPR ("Scheme block ends with '" << quote_prefix << "', which must be followed by an expression: " << sexpr.to_parenthesized_string());
  // convert to SExpr, and return
  const SExpr result_sexpr (result_string.begin(), result_string.end());
  return result_sexpr;
}
