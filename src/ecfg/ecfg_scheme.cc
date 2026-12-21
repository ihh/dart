#include <fstream>
#include <functional>
#include <sstream>

#include "ecfg/ecfg_scheme.h"
#include "ecfg/ecfgmain.h"
#include "ecfg/ecfgsexpr.h"
#include "tree/tree_alignment.h"
#include "util/scheme-keywords.h"

namespace {

// ---------------------------------------------------------------------------
// Object types

// A Stockholm alignment owned by a Scheme value. The Stockholm object holds
// pointers into the Sequence_database, so both live together; the database is
// declared first so that it is destroyed last.
struct Scheme_stockholm
{
  Sequence_database seqdb;
  std::unique_ptr<Stockholm> stock;

  Scheme_stockholm() : stock (new Stockholm()) { }
  explicit Scheme_stockholm (const Stockholm& s) : stock (Stockholm::deep_copy (s, seqdb)) { }

  void read (istream& in) { stock->read_Stockholm (in, seqdb); }
};

const char* const Stockholm_type = SCHEME_STOCKHOLM_TYPE;
const char* const Newick_type = SCHEME_NEWICK_TYPE;

Scheme_interpreter& interpreter (sexp ctx) { return Scheme_interpreter::from_context (ctx); }

sexp make_stockholm (sexp ctx, std::unique_ptr<Scheme_stockholm> stock)
{
  return interpreter (ctx).make_object (Stockholm_type, std::move (stock));
}

sexp make_stockholm (sexp ctx, const Stockholm& stock)
{
  return make_stockholm (ctx, std::unique_ptr<Scheme_stockholm> (new Scheme_stockholm (stock)));
}

sexp make_newick (sexp ctx, const PHYLIP_tree& tree)
{
  return interpreter (ctx).make_object (Newick_type, std::unique_ptr<PHYLIP_tree> (new PHYLIP_tree (tree)));
}

Stockholm& stockholm_arg (sexp ctx, sexp x)
{
  return *interpreter (ctx).object_arg<Scheme_stockholm> (Stockholm_type, x).stock;
}

Scheme_stockholm& stockholm_object_arg (sexp ctx, sexp x)
{
  return interpreter (ctx).object_arg<Scheme_stockholm> (Stockholm_type, x);
}

PHYLIP_tree& newick_arg (sexp ctx, sexp x)
{
  return interpreter (ctx).object_arg<PHYLIP_tree> (Newick_type, x);
}

std::unique_ptr<ifstream> open_input (sexp filename_arg)
{
  const std::string filename = Scheme_interpreter::string_arg (filename_arg);
  std::unique_ptr<ifstream> in (new ifstream (filename.c_str()));
  if (!*in)
    throw Scheme_error ("could not open file for reading", filename_arg);
  return in;
}

std::unique_ptr<ofstream> open_output (sexp filename_arg)
{
  const std::string filename = Scheme_interpreter::string_arg (filename_arg);
  std::unique_ptr<ofstream> out (new ofstream (filename.c_str()));
  if (!*out)
    throw Scheme_error ("could not open file for writing", filename_arg);
  return out;
}

// Builds a Scheme list by calling make_item(i) for i = 0..n-1.
sexp make_list (sexp ctx, size_t n, const std::function<sexp(size_t)>& make_item)
{
  Scheme_root list (ctx, SEXP_NULL), item (ctx);
  for (size_t i = n; i > 0; --i)
    {
      item = make_item (i - 1);
      list = sexp_cons (ctx, item, list);
    }
  return list;
}

sexp make_string_list (sexp ctx, const std::vector<sstring>& strings)
{
  return interpreter (ctx).make_list (strings);
}

// ((tag value) ...) from #=GF lines (a vector) or #=GC, #=GS, #=GR lines (a map)
template<class Container>
sexp tag_value_list (sexp ctx, const Container& container)
{
  std::vector<std::pair<sstring,sstring> > tag_values (container.begin(), container.end());
  Scheme_interpreter& scheme = interpreter (ctx);
  return make_list (ctx, tag_values.size(), [&] (size_t i) {
      std::vector<sstring> pair;
      pair.push_back (tag_values[i].first);
      pair.push_back (tag_values[i].second);
      return scheme.make_list (pair);
    });
}

// ---------------------------------------------------------------------------
// Stockholm primitives

sexp prim_stockholm_p (sexp ctx, sexp self, sexp_sint_t, sexp x)
{
  return sexp_make_boolean (interpreter (ctx).is_object (Stockholm_type, x));
}

// (stockholm-from-file FILENAME)
sexp prim_stockholm_from_file (sexp ctx, sexp self, sexp_sint_t, sexp filename)
{
  return Scheme_interpreter::guard (ctx, self, [&] {
      std::unique_ptr<ifstream> in = open_input (filename);
      std::unique_ptr<Scheme_stockholm> stock (new Scheme_stockholm());
      stock->read (*in);
      return make_stockholm (ctx, std::move (stock));
    });
}

// (stockholm-from-string TEXT)
sexp prim_stockholm_from_string (sexp ctx, sexp self, sexp_sint_t, sexp text)
{
  return Scheme_interpreter::guard (ctx, self, [&] {
      istringstream in (Scheme_interpreter::string_arg (text));
      std::unique_ptr<Scheme_stockholm> stock (new Scheme_stockholm());
      stock->read (in);
      return make_stockholm (ctx, std::move (stock));
    });
}

// (stockholm-to-file ALIGNMENT FILENAME)
sexp prim_stockholm_to_file (sexp ctx, sexp self, sexp_sint_t, sexp stock_arg, sexp filename)
{
  return Scheme_interpreter::guard (ctx, self, [&] {
      const Stockholm& stock = stockholm_arg (ctx, stock_arg);
      std::unique_ptr<ofstream> out = open_output (filename);
      stock.write_Stockholm (*out);
      return SEXP_VOID;
    });
}

// (stockholm->string ALIGNMENT)
sexp prim_stockholm_to_string (sexp ctx, sexp self, sexp_sint_t, sexp stock_arg)
{
  return Scheme_interpreter::guard (ctx, self, [&] {
      ostringstream out;
      stockholm_arg (ctx, stock_arg).write_Stockholm (out);
      return interpreter (ctx).make_string (out.str());
    });
}

// (stockholm-column-count ALIGNMENT)
sexp prim_stockholm_column_count (sexp ctx, sexp self, sexp_sint_t, sexp stock_arg)
{
  return Scheme_interpreter::guard (ctx, self, [&] {
      return sexp_make_fixnum (stockholm_arg (ctx, stock_arg).columns());
    });
}

// (stockholm-unpack ALIGNMENT) returns a list that mirrors the file format:
//   (GF GC (NAME GS ROW GR) (NAME GS ROW GR) ...)
// where GF, GC, GS and GR are lists of (TAG VALUE) pairs of strings,
// NAME is the sequence name and ROW is the aligned sequence, as strings.
sexp prim_stockholm_unpack (sexp ctx, sexp self, sexp_sint_t, sexp stock_arg)
{
  return Scheme_interpreter::guard (ctx, self, [&] {
      Stockholm& stock = stockholm_arg (ctx, stock_arg);
      Scheme_interpreter& scheme = interpreter (ctx);
      Scheme_root gf (ctx), gc (ctx), rows (ctx), result (ctx);
      gf = tag_value_list (ctx, stock.gf_annot);
      gc = tag_value_list (ctx, stock.gc_annot);
      rows = make_list (ctx, stock.rows(), [&] (size_t r) {
	  const sstring& name = stock.row_name[r];
	  const auto gs = stock.gs_annot.find (name);
	  const auto gr = stock.gr_annot.find (name);
	  Scheme_root name_s (ctx), gs_list (ctx, SEXP_NULL), row_s (ctx), gr_list (ctx, SEXP_NULL), tail (ctx);
	  name_s = scheme.make_string (name);
	  if (gs != stock.gs_annot.end())
	    gs_list = tag_value_list (ctx, gs->second);
	  row_s = scheme.make_string (stock.get_row_as_string ((int) r));
	  if (gr != stock.gr_annot.end())
	    gr_list = tag_value_list (ctx, gr->second);
	  tail = sexp_list3 (ctx, gs_list, row_s, gr_list);
	  return sexp_cons (ctx, name_s, tail);
	});
      result = sexp_cons (ctx, gc, rows);
      return sexp_cons (ctx, gf, result);
    });
}

// ---------------------------------------------------------------------------
// Newick primitives

sexp prim_newick_p (sexp ctx, sexp self, sexp_sint_t, sexp x)
{
  return sexp_make_boolean (interpreter (ctx).is_object (Newick_type, x));
}

sexp read_newick (sexp ctx, istream& in)
{
  PHYLIP_tree tree;
  tree.read (in);
  return make_newick (ctx, tree);
}

// (newick-from-file FILENAME)
sexp prim_newick_from_file (sexp ctx, sexp self, sexp_sint_t, sexp filename)
{
  return Scheme_interpreter::guard (ctx, self, [&] {
      std::unique_ptr<ifstream> in = open_input (filename);
      return read_newick (ctx, *in);
    });
}

// (newick-from-string TEXT)
sexp prim_newick_from_string (sexp ctx, sexp self, sexp_sint_t, sexp text)
{
  return Scheme_interpreter::guard (ctx, self, [&] {
      istringstream in (Scheme_interpreter::string_arg (text));
      return read_newick (ctx, in);
    });
}

// (newick-from-stockholm ALIGNMENT): the tree in the "#=GF NH" lines, or #f if there are none
sexp prim_newick_from_stockholm (sexp ctx, sexp self, sexp_sint_t, sexp stock_arg)
{
  return Scheme_interpreter::guard (ctx, self, [&] {
      const Stockholm& stock = stockholm_arg (ctx, stock_arg);
      if (stock.gf_index.find (sstring (Stockholm_New_Hampshire_tag)) == stock.gf_index.end())
	return SEXP_FALSE;
      const Stockholm_tree tree (stock);
      return make_newick (ctx, tree);
    });
}

// (newick-to-file TREE FILENAME)
sexp prim_newick_to_file (sexp ctx, sexp self, sexp_sint_t, sexp tree_arg, sexp filename)
{
  return Scheme_interpreter::guard (ctx, self, [&] {
      const PHYLIP_tree& tree = newick_arg (ctx, tree_arg);
      std::unique_ptr<ofstream> out = open_output (filename);
      tree.write (*out, 0);
      return SEXP_VOID;
    });
}

// (newick->string TREE)
sexp prim_newick_to_string (sexp ctx, sexp self, sexp_sint_t, sexp tree_arg)
{
  return Scheme_interpreter::guard (ctx, self, [&] {
      ostringstream out;
      newick_arg (ctx, tree_arg).write (out, 0, -1, false);
      return interpreter (ctx).make_string (out.str());
    });
}

sexp node_name_list (sexp ctx, sexp self, sexp tree_arg, std::vector<Phylogeny::Node> (PHYLIP_tree::*get_nodes)())
{
  return Scheme_interpreter::guard (ctx, self, [&] {
      PHYLIP_tree& tree = newick_arg (ctx, tree_arg);
      std::vector<sstring> names;
      for (Phylogeny::Node n : (tree.*get_nodes)())
	names.push_back (tree.node_specifier (n));
      return make_string_list (ctx, names);
    });
}

// (newick-leaf-list TREE): names of the leaf nodes (excluding the root)
sexp prim_newick_leaf_list (sexp ctx, sexp self, sexp_sint_t, sexp tree_arg)
{
  return node_name_list (ctx, self, tree_arg, &PHYLIP_tree::leaf_vector);
}

// (newick-ancestor-list TREE): names of the internal nodes (including the root)
sexp prim_newick_ancestor_list (sexp ctx, sexp self, sexp_sint_t, sexp tree_arg)
{
  return node_name_list (ctx, self, tree_arg, &PHYLIP_tree::ancestor_vector);
}

// (newick-branch-list TREE): a list of (PARENT CHILD LENGTH) for each branch, in preorder.
// LENGTH is #f if the branch has no length.
sexp prim_newick_branch_list (sexp ctx, sexp self, sexp_sint_t, sexp tree_arg)
{
  return Scheme_interpreter::guard (ctx, self, [&] {
      PHYLIP_tree& tree = newick_arg (ctx, tree_arg);
      Scheme_interpreter& scheme = interpreter (ctx);
      struct Branch { sstring parent, child; double length; };
      std::vector<Branch> branches;
      for_rooted_branches_pre (tree, b)
	branches.push_back (Branch { tree.node_specifier ((*b).first), tree.node_specifier ((*b).second), (*b).length });
      return make_list (ctx, branches.size(), [&] (size_t i) {
	  Scheme_root parent (ctx), child (ctx), length (ctx, SEXP_FALSE);
	  parent = scheme.make_string (branches[i].parent);
	  child = scheme.make_string (branches[i].child);
	  if (branches[i].length >= 0)
	    length = sexp_make_flonum (ctx, branches[i].length);
	  return sexp_list3 (ctx, parent, child, length);
	});
    });
}

// The subtree rooted at node: (SUBTREE... NAME LENGTH)
sexp unpack_subtree (sexp ctx, PHYLIP_tree& tree, Phylogeny::Node node, Phylogeny::Node parent)
{
  Scheme_interpreter& scheme = interpreter (ctx);
  Scheme_root result (ctx, SEXP_NULL), item (ctx);
  if (parent >= 0 && tree.branch_length (parent, node) >= 0)
    item = sexp_make_flonum (ctx, tree.branch_length (parent, node));
  else
    item = SEXP_FALSE;
  result = sexp_cons (ctx, item, result);
  item = scheme.make_string (tree.node_specifier (node));
  result = sexp_cons (ctx, item, result);
  std::vector<Phylogeny::Node> children;
  for_children (tree, node, parent, c)
    children.push_back (*c);
  for (auto c = children.rbegin(); c != children.rend(); ++c)
    {
      item = unpack_subtree (ctx, tree, *c, node);
      result = sexp_cons (ctx, item, result);
    }
  return result;
}

// (newick-unpack TREE) returns a nested list that mirrors the Newick format:
//   ((A:1,B:2)C:3,D:4)E;  -->  ((("A" 1.0) ("B" 2.0) "C" 3.0) ("D" 4.0) "E" #f)
sexp prim_newick_unpack (sexp ctx, sexp self, sexp_sint_t, sexp tree_arg)
{
  return Scheme_interpreter::guard (ctx, self, [&] {
      PHYLIP_tree& tree = newick_arg (ctx, tree_arg);
      if (tree.nodes() == 0)
	return SEXP_NULL;
      return unpack_subtree (ctx, tree, tree.root, -1);
    });
}

// ---------------------------------------------------------------------------
// xrate primitives
//
// Each takes the grammar as a Scheme list ((grammar ...) (alphabet ...)),
// as returned by xrate-validate-grammar and xrate-train-grammar.

SExpr grammar_arg (sexp ctx, sexp alphabet_and_grammar)
{
  if (!sexp_pairp (alphabet_and_grammar))
    throw Scheme_error ("expected a list of the form ((grammar ...) (alphabet ...))", alphabet_and_grammar);
  return interpreter (ctx).to_sexpr (alphabet_and_grammar);
}

sexp grammar_result (sexp ctx, const ECFG_scores* ecfg, const ECFG_counts* counts = nullptr)
{
  if (!ecfg)
    throw Scheme_error ("no grammar was found");
  return ecfg_to_scheme (interpreter (ctx), *ecfg, counts);
}

// (xrate-validate-grammar GRAMMAR): the grammar after macro expansion
sexp prim_xrate_validate_grammar (sexp ctx, sexp self, sexp_sint_t, sexp grammar)
{
  return Scheme_interpreter::guard (ctx, self, [&] {
      SExpr alphgram = grammar_arg (ctx, grammar);
      ECFG_main xrate;
      return grammar_result (ctx, xrate.run_macro_expansion (alphgram));
    });
}

// (xrate-validate-grammar-with-alignment ALIGNMENT GRAMMAR): the grammar after macro
// expansion, with alignment-dependent macros expanded for ALIGNMENT
sexp prim_xrate_validate_grammar_with_alignment (sexp ctx, sexp self, sexp_sint_t, sexp stock_arg, sexp grammar)
{
  return Scheme_interpreter::guard (ctx, self, [&] {
      Stockholm& stock = stockholm_arg (ctx, stock_arg);
      SExpr alphgram = grammar_arg (ctx, grammar);
      ECFG_main xrate;
      return grammar_result (ctx, xrate.run_macro_expansion (stock, alphgram));
    });
}

// (xrate-estimate-tree ALIGNMENT GRAMMAR): a copy of ALIGNMENT with a tree estimated using GRAMMAR
sexp prim_xrate_estimate_tree (sexp ctx, sexp self, sexp_sint_t, sexp stock_arg, sexp grammar)
{
  return Scheme_interpreter::guard (ctx, self, [&] {
      Scheme_stockholm& stock = stockholm_object_arg (ctx, stock_arg);
      SExpr alphgram = grammar_arg (ctx, grammar);
      ECFG_main xrate;
      const Stockholm& result = xrate.run_tree_estimation (*stock.stock, stock.seqdb, alphgram);
      return make_stockholm (ctx, result);
    });
}

// (xrate-annotate-alignment ALIGNMENT GRAMMAR): a copy of ALIGNMENT annotated using GRAMMAR
sexp prim_xrate_annotate_alignment (sexp ctx, sexp self, sexp_sint_t, sexp stock_arg, sexp grammar)
{
  return Scheme_interpreter::guard (ctx, self, [&] {
      Stockholm& stock = stockholm_arg (ctx, stock_arg);
      SExpr alphgram = grammar_arg (ctx, grammar);
      ECFG_main xrate;
      const Stockholm& result = xrate.run_alignment_annotation (stock, alphgram);
      return make_stockholm (ctx, result);
    });
}

// (xrate-train-grammar ALIGNMENTS GRAMMAR): GRAMMAR trained on ALIGNMENTS
// (a list of alignments, or a single alignment)
sexp prim_xrate_train_grammar (sexp ctx, sexp self, sexp_sint_t, sexp alignments, sexp grammar)
{
  return Scheme_interpreter::guard (ctx, self, [&] {
      Stockholm_database stock_db;
      if (sexp_pairp (alignments) || sexp_nullp (alignments))
	{
	  for (sexp p = alignments; sexp_pairp (p); p = sexp_cdr (p))
	    stock_db.add (stockholm_arg (ctx, sexp_car (p)));
	}
      else
	stock_db.add (stockholm_arg (ctx, alignments));
      if (stock_db.size() == 0)
	throw Scheme_error ("no alignments to train on", alignments);
      SExpr alphgram = grammar_arg (ctx, grammar);
      ECFG_main xrate;
      ECFG_scores* trained_grammar = nullptr;
      ECFG_counts* trained_counts = nullptr;
      xrate.run_grammar_training (stock_db, alphgram, &trained_grammar, &trained_counts);
      return grammar_result (ctx, trained_grammar, trained_counts);
    });
}

}  // namespace

// ---------------------------------------------------------------------------

sexp ecfg_to_scheme (Scheme_interpreter& scheme, const ECFG_scores& ecfg, const ECFG_counts* counts)
{
  sstring text;
  text << '(';
  ECFG_builder::ecfg2stream (text, ecfg.alphabet, ecfg, counts);
  ECFG_builder::alphabet2stream (text, ecfg.alphabet);
  text << ')';
  return scheme.read (text);
}

void register_xrate_scheme_functions (Scheme_interpreter& scheme)
{
  if (scheme.has_extension ("xrate"))
    return;

  scheme.register_object_type<Scheme_stockholm> (Stockholm_type);
  scheme.register_object_type<PHYLIP_tree> (Newick_type);

  typedef Scheme_interpreter::Primitive P;

  scheme.define_primitive (SCHEME_STOCKHOLM_P, 1, (P) &prim_stockholm_p);
  scheme.define_primitive (SCHEME_STOCKHOLM_FROM_FILE, 1, (P) &prim_stockholm_from_file);
  scheme.define_primitive (SCHEME_STOCKHOLM_FROM_STRING, 1, (P) &prim_stockholm_from_string);
  scheme.define_primitive (SCHEME_STOCKHOLM_TO_FILE, 2, (P) &prim_stockholm_to_file);
  scheme.define_primitive (SCHEME_STOCKHOLM_TO_STRING, 1, (P) &prim_stockholm_to_string);
  scheme.define_primitive (SCHEME_STOCKHOLM_COLUMN_COUNT, 1, (P) &prim_stockholm_column_count);
  scheme.define_primitive (SCHEME_STOCKHOLM_UNPACK, 1, (P) &prim_stockholm_unpack);

  scheme.define_primitive (SCHEME_NEWICK_P, 1, (P) &prim_newick_p);
  scheme.define_primitive (SCHEME_NEWICK_FROM_FILE, 1, (P) &prim_newick_from_file);
  scheme.define_primitive (SCHEME_NEWICK_FROM_STRING, 1, (P) &prim_newick_from_string);
  scheme.define_primitive (SCHEME_NEWICK_FROM_STOCKHOLM, 1, (P) &prim_newick_from_stockholm);
  scheme.define_primitive (SCHEME_NEWICK_TO_FILE, 2, (P) &prim_newick_to_file);
  scheme.define_primitive (SCHEME_NEWICK_TO_STRING, 1, (P) &prim_newick_to_string);
  scheme.define_primitive (SCHEME_NEWICK_LEAF_LIST, 1, (P) &prim_newick_leaf_list);
  scheme.define_primitive (SCHEME_NEWICK_ANCESTOR_LIST, 1, (P) &prim_newick_ancestor_list);
  scheme.define_primitive (SCHEME_NEWICK_BRANCH_LIST, 1, (P) &prim_newick_branch_list);
  scheme.define_primitive (SCHEME_NEWICK_UNPACK, 1, (P) &prim_newick_unpack);

  scheme.define_primitive (SCHEME_XRATE_VALIDATE_GRAMMAR, 1, (P) &prim_xrate_validate_grammar);
  scheme.define_primitive (SCHEME_XRATE_VALIDATE_GRAMMAR_WITH_ALIGNMENT, 2, (P) &prim_xrate_validate_grammar_with_alignment);
  scheme.define_primitive (SCHEME_XRATE_ESTIMATE_TREE, 2, (P) &prim_xrate_estimate_tree);
  scheme.define_primitive (SCHEME_XRATE_ANNOTATE_ALIGNMENT, 2, (P) &prim_xrate_annotate_alignment);
  scheme.define_primitive (SCHEME_XRATE_TRAIN_GRAMMAR, 2, (P) &prim_xrate_train_grammar);

  scheme.define (SCHEME_ALIGNMENT, SEXP_FALSE);

  scheme.add_extension ("xrate");
}

// ---------------------------------------------------------------------------
// ECFG_Scheme_evaluator

ECFG_Scheme_evaluator::ECFG_Scheme_evaluator (const Stockholm* stock)
  : stock (stock)
{ }

void ECFG_Scheme_evaluator::register_functions (Scheme_interpreter& scheme)
{
  register_xrate_scheme_functions (scheme);

  const sexp ctx = scheme.context();
  Scheme_root previous (ctx), current (ctx, SEXP_FALSE);
  previous = scheme.eval_string (SCHEME_ALIGNMENT);
  if (stock)
    current = make_stockholm (ctx, *stock);
  scheme.define (SCHEME_ALIGNMENT, current);

  sexp_preserve_object (ctx, previous);
  previous_alignment = previous;
  bound_in = &scheme;
}

ECFG_Scheme_evaluator::~ECFG_Scheme_evaluator()
{
  if (bound_in)
    {
      const sexp ctx = bound_in->context();
      try
	{
	  bound_in->define (SCHEME_ALIGNMENT, previous_alignment);
	}
      catch (...)
	{
	  // a destructor must not throw; the binding is left as it is
	}
      sexp_release_object (ctx, previous_alignment);
    }
}
