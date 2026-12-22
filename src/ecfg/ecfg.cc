#include <algorithm>

#include "ecfg/ecfg.h"
#include "ecfg/ecfgsexpr.h"
#include "util/vector_output.h"
#include "hmm/singletmpl.h"
#include "hsm/rind_em_matrix.h"

#define ECFG_default_terminal "Terminal_"

Alphabet_dictionary::Alphabet_dictionary (const Alphabet& alph)
{
  add (alph);
}

Alphabet_dictionary::Alphabet_dictionary (const list<Alphabet>& alph_list)
{
  for_const_contents (list<Alphabet>, alph_list, alph)
    add (*alph);
}

void Alphabet_dictionary::add (const Alphabet& alph)
{
  if (find (alph.name) != end())
    THROWEXPR ("Two alphabets in the alphabet dictionary have the same name '" << alph.name << "'");
  insert (pair<sstring,Alphabet> (alph.name, alph));
}

bool ECFG_chain::uses_default_alphabet() const
{
  return alph_name.size() == 0;
}

void ECFG_chain::get_symbol_indices (int state, vector<int>& symbol_idx) const
{
  symbol_idx.clear();
  symbol_idx.reserve (word_len + 1);

  int mul, pos;
  for (mul = 1, pos = 0; pos < word_len; mul *= alph_size[pos], ++pos)
    symbol_idx.push_back ((state / mul) % alph_size[pos]);

  if (class_labels.size())
    symbol_idx.push_back ((state / mul) % class_labels.size());
}

vector<sstring> ECFG_chain::get_symbol_tokens (int state, const Alphabet_dictionary& alph_dict, const Alphabet& default_alph) const
{
  vector<int> tok_idx;
  get_symbol_indices (state, tok_idx);

  vector<sstring> tok;
  tok.reserve (word_len + 1);

  for (int pos = 0; pos < word_len; ++pos)
    {
      const Alphabet* alph = &default_alph;
      if (alph_name.size())
	{
	  const Alphabet_dictionary::const_iterator alph_dict_iter = alph_dict.find (alph_name[pos]);
	  if (alph_dict_iter != alph_dict.end())
	    alph = &alph_dict_iter->second;
	}
      tok.push_back (alph->int2token (tok_idx[pos]));
    }

  if (class_labels.size())
    tok.push_back (class_labels[tok_idx.back()]);

  return tok;
}

void ECFG_chain::inc_var_counts (const Update_statistics& chain_stats, PCounts& var_counts, const PScores& pscores, const Prob weight) const
{
  if (is_parametric && type != Hybrid)
    {
      const int chain_states = matrix->m();
      for (int s = 0; s < chain_states; ++s)
	{
	  const PFunc& pi_pfunc = matrix_funcs->pi[s];
	  if (!pi_pfunc.is_null())
	    pi_pfunc.inc_var_counts (var_counts, pscores, weight * chain_stats.s[s]);

	  for (int d = 0; d < chain_states; ++d)
	    {
	      const PFunc& rate_pfunc = matrix_funcs->X[0] (s, d);
	      if (!rate_pfunc.is_null())
		{
		  const double u = (s == d)
		    ? (chain_stats.w[s] * Score2Prob (rate_pfunc.eval_sc (pscores)))
		    : chain_stats.u(s,d);
		  rate_pfunc.inc_var_counts (var_counts, pscores, weight * u, weight * chain_stats.w[s]);
		}
	    }
	}
    }
}

ECFG_matrix_set::ECFG_matrix_set (const ECFG_matrix_set& ems)
  : alphabet (ems.alphabet)
{
  for_const_contents (vector<ECFG_chain>, ems.chain, ec)
    {
      ECFG_chain& new_chain = chain[add_matrix (ec->word_len, ems.alphabet, ec->type, ec->classes)];
      new_chain.state = ec->state;
      new_chain.class_labels = ec->class_labels;
      new_chain.classes = ec->classes;
      new_chain.gs_tag = ec->gs_tag;
      new_chain.gs_values = ec->gs_values;
      new_chain.gs_tag_value_chain_index = ec->gs_tag_value_chain_index;
      if (ec->matrix)  // avoid null pointer errors for lineage-dependent models
	{
	  (EM_matrix_params&) *new_chain.matrix = *ec->matrix;
	  new_chain.matrix->timepoint_res = ec->matrix->timepoint_res;
	}
    }
}

ECFG_matrix_set::ECFG_matrix_set (const Alphabet& alphabet)
  : alphabet (alphabet)
{ }

ECFG_matrix_set::~ECFG_matrix_set()
{
  for_contents (vector<ECFG_chain>, chain, c)
    if (c->matrix)  // avoid deleting null pointers (as may be found in lineage-dependent models)
      delete c->matrix;
}


int ECFG_matrix_set::add_matrix (const vector<sstring>& alph_name, const Alphabet_dictionary& alph_dict, ECFG_enum::Update_policy type, int n_classes, double tres)
{
  vector<int> alph_size (alph_name.size());
  for (int n = 0; n < (int) alph_name.size(); ++n)
    {
      const Alphabet_dictionary::const_iterator alph_dict_iter = alph_dict.find (alph_name[n]);
      if (alph_dict_iter == alph_dict.end())
	THROWEXPR ("Alphabet not found: " << alph_name[n]);
      alph_size[n] = alph_dict_iter->second.size();
    }
  const int chain_idx = add_matrix (alph_size, type, n_classes, tres);
  chain[chain_idx].alph_name = alph_name;
  return chain_idx;
}

int ECFG_matrix_set::add_matrix (int len, const Alphabet& alph, ECFG_enum::Update_policy type, int n_classes, double tres)
{
  const vector<int> alph_size (len, alph.size());
  return add_matrix (alph_size, type, n_classes, tres);
}

int ECFG_matrix_set::add_matrix (int len, ECFG_enum::Update_policy type, int n_classes, double tres)
{
  return add_matrix (len, alphabet, type, n_classes, tres);
}

int ECFG_matrix_set::add_matrix (const vector<int>& alph_size, ECFG_enum::Update_policy type, int n_classes, double tres)
{
  // get new chain index
  const int new_chain_index = chain.size();

  // figure out number of states
  const int len = alph_size.size();
  if (n_classes < 1)
    n_classes = 1;
  const int A = n_classes * observed_states_by_alph_size (alph_size);

  // create new chain
  ECFG_chain new_chain;
  new_chain.word_len = len;
  new_chain.classes = n_classes;
  if (n_classes > 1)
    new_chain.class_labels = vector<sstring> (n_classes, sstring (len, '?'));
  new_chain.class_row = "?";
  new_chain.type = type;
  new_chain.is_parametric = false;
  new_chain.matrix_funcs = (EM_matrix_funcs*) 0;
  for (int i = 0; i < len; ++i)
    {
      sstring state_label;
      state_label << ECFG_default_terminal << new_chain_index+1 << "_" << i+1;
      new_chain.state.push_back (state_label);
    }
  new_chain.alph_size = alph_size;

  // create appropriate EM_matrix
  switch (type)
    {
    case Rev:
      new_chain.matrix = new EM_matrix (1, A, 1, 0, tres);
      break;

    case Rind:
      new_chain.matrix = new RIND_EM_matrix (1, A, 1, 0, tres);
      break;

    case Irrev:
      new_chain.matrix = new Irrev_EM_matrix (1, A, 1, 0, tres);
      break;

    case Parametric:
      {
	PFunc_EM_matrix* pfunc_matrix = new PFunc_EM_matrix (1, A, tres);
	new_chain.matrix = pfunc_matrix;
	new_chain.matrix_funcs = &pfunc_matrix->funcs;
	new_chain.is_parametric = true;
      }
      break;

    case Hybrid:
      new_chain.matrix = (EM_matrix_base*) 0;
      break;

    default:
      THROWEXPR ("Bad policy");
      break;
    }

  // add chain and return
  chain.push_back (new_chain);
  return new_chain_index;
}

int ECFG_matrix_set::total_states (int chain_idx) const
{
  return observed_states (chain_idx) * chain[chain_idx].classes;
}

int ECFG_matrix_set::observed_states (int chain_idx) const
{
  return observed_states_by_alph_size (chain[chain_idx].alph_size);
}

int ECFG_matrix_set::observed_states_by_alph_size (const vector<int>& alph_size) const
{
  int s = 1;
  for (int i = 0; i < (int) alph_size.size(); ++i)
    s *= alph_size[i];
  return s;
}

void ECFG_matrix_set::eval_funcs (PScores& pscores)
{
  const Alphabet_dictionary dummy_alph_dict;  // passing an empty Alphabet_dictionary to print_state will result in token indices being printed, instead of token strings
  for_contents (vector<ECFG_chain>, this->chain, chain)
    if (chain->is_parametric)
      {
	const int chain_states = chain->matrix->m();
	for (int s = 0; s < chain_states; ++s)
	  {
	    const PFunc& pi_pfunc = chain->matrix_funcs->pi[s];
	    chain->matrix->pi[s] = pi_pfunc.is_null() ? 0. : Score2Prob (pi_pfunc.eval_sc (pscores));

	    if (CTAGGING(-3,ECFG_SCORES))
	      {
		CL << "Initial probability for state (";
		ECFG_builder::print_state (CL, s, dummy_alph_dict, Dummy_alphabet, *chain);
		CL << ") = (";
		ECFG_builder::pfunc2stream (CL, pscores, pi_pfunc);
		CL << ") evaluates to " << chain->matrix->pi[s] << "\n";
	      }

	    chain->matrix->X[0] (s, s) = 0.;
	    for (int d = 0; d < chain_states; ++d)
	      if (s != d)
		{
		  const PFunc& rate_pfunc = chain->matrix_funcs->X[0] (s, d);
		  const double rate = rate_pfunc.is_null() ? 0. : Score2Prob (rate_pfunc.eval_sc (pscores));
		  chain->matrix->X[0] (s, d) = rate;
		  chain->matrix->X[0] (s, s) -= rate;

		  if (CTAGGING(-3,ECFG_SCORES))
		    {
		      CL << "Rate from (";
		      ECFG_builder::print_state (CL, s, dummy_alph_dict, Dummy_alphabet, *chain);
		      CL << ") to (";
		      ECFG_builder::print_state (CL, d, dummy_alph_dict, Dummy_alphabet, *chain);
		      CL << ") = (";
		      ECFG_builder::pfunc2stream (CL, pscores, rate_pfunc);
		      CL << ") evaluates to " << rate << "\n";
		    }
		}
	  }
	if (CTAGGING(-2,ECFG_SCORES))
	  {
	    CL << "Chain (terminal " << chain->state << ") evaluated from PFunc's:\n";
	    chain->matrix->write (CL);
	  }
	chain->matrix->update();
      }
}

bool ECFG_matrix_set::all_chains_use_default_alphabet() const
{
  for_const_contents (vector<ECFG_chain>, chain, c)
    if (!c->uses_default_alphabet())
      return false;
  return true;
}

bool ECFG_matrix_set::has_hybrid_chains() const
{
  for_const_contents (vector<ECFG_chain>, chain, c)
    if (c->matrix == nullptr)
      return true;
  return false;
}

vector<int> ECFG_matrix_set::lineage_chain_index (int chain_idx, const PHYLIP_tree& tree, const Stockholm* stock, bool warn) const
{
  const ECFG_chain& ch = chain[chain_idx];
  if (ch.matrix)
    return vector<int> (tree.nodes(), chain_idx);

  const sstring& default_gs_val = ch.gs_values[0];
  const int default_chain_index = ch.gs_tag_value_chain_index.find (default_gs_val)->second;
  vector<int> index (tree.nodes(), default_chain_index);
  for (int n = 0; n < tree.nodes(); ++n)
    if (tree.node_name[n].size())
      {
	sstring gs_val;

	// if the gs_tag is an implicit one, deduce gs_val automagically
	if (ch.gs_tag == ECFG_IMPLICIT_GS_TAG_NODENAME)
	  gs_val = tree.node_name[n];
	else if (ch.gs_tag[0] == ECFG_IMPLICIT_GS_TAG_EQUALS || ch.gs_tag[0] == ECFG_IMPLICIT_GS_TAG_ANCESTOR)
	  {
	    const sstring gs_tag_node_name (ch.gs_tag.begin() + 1, ch.gs_tag.end());
	    bool match;
	    if (ch.gs_tag[0] == ECFG_IMPLICIT_GS_TAG_EQUALS)
	      match = tree.node_name[n] == gs_tag_node_name;
	    else  // ECFG_IMPLICIT_GS_TAG_ANCESTOR
	      {
		match = false;
		for (int p = n; p >= 0 && !match; p = tree.parent[p])
		  if (tree.node_name[p] == gs_tag_node_name)
		    match = true;
	      }
	    gs_val = match ? ECFG_IMPLICIT_GS_VALUE_TRUE : ECFG_IMPLICIT_GS_VALUE_FALSE;
	  }
	else if (stock)
	  gs_val = stock->get_gs_annot (tree.node_name[n], sstring (ch.gs_tag));

	// select the appropriate chain using gs_val
	const map<sstring,int>::const_iterator chain_iter = ch.gs_tag_value_chain_index.find (gs_val);
	if (chain_iter != ch.gs_tag_value_chain_index.end())
	  index[n] = chain_iter->second;
	else if (warn)
	  CLOGERR << "Warning: no component chain with "
		  << Stockholm_sequence_annotation
		  << " label '" << gs_val
		  << "' in hybrid chain (" << ch.state
		  << "); using default label '" << default_gs_val << "'\n";
      }
  return index;
}

// Do not change default initial values for ECFG_state_info - subclasses depend on these
ECFG_state_info::ECFG_state_info()
  : bifurc (false),
    ldest (UndefinedState),
    rdest (UndefinedState),
    matrix (-1),
    l_context (0),
    l_emit (0),
    r_emit (0),
    r_context (0),
    min_len (0),
    max_len (-1),
    infix (false),
    prefix (false),
    suffix (false),
    gaps_ok (true),
    wild_gaps (true),
    sum_state (false)
{ }

ECFG_state_info::ECFG_state_info (int lsize, int rsize)
  : bifurc (false),
    ldest (UndefinedState),
    rdest (UndefinedState),
    matrix (-1),
    l_context (0),
    l_emit (lsize),
    r_emit (rsize),
    r_context (0),
    mul (lsize + rsize, -1),
    comp (lsize + rsize, false),
    min_len (lsize + rsize),
    max_len (-1),
    infix (false),
    prefix (false),
    suffix (false),
    gaps_ok (true),
    wild_gaps (true),
    sum_state (false)
{ }

ECFG_state_info::ECFG_state_info (int l_context, int l_emit, int r_emit, int r_context)
  : bifurc (false),
    ldest (UndefinedState),
    rdest (UndefinedState),
    matrix (-1),
    l_context (l_context),
    l_emit (l_emit),
    r_emit (r_emit),
    r_context (r_context),
    mul (l_context + l_emit + r_emit + r_context, -1),
    comp (l_context + l_emit + r_emit + r_context, false),
    min_len (l_emit + r_emit),
    max_len (-1),
    infix (false),
    prefix (false),
    suffix (false),
    gaps_ok (true),
    wild_gaps (true),
    sum_state (false)
{ }

ECFG_null_state_info::ECFG_null_state_info()
  : ECFG_state_info (0, 0)
{ }

ECFG_emitl_state_info::ECFG_emitl_state_info (int matrix_idx)
  : ECFG_state_info (1, 0)
{
  matrix = matrix_idx;
  mul[0] = 1;
}

ECFG_emitr_state_info::ECFG_emitr_state_info (int matrix_idx)
  : ECFG_state_info (0, 1)
{
  matrix = matrix_idx;
  mul[0] = 1;
}

ECFG_emitlr_state_info::ECFG_emitlr_state_info (int matrix_idx, int alphabet_size, const char* tag)
  : ECFG_state_info (1, 1)
{
  matrix = matrix_idx;
  mul[0] = 1;
  mul[1] = alphabet_size;
  if (tag)
    annot [sstring (tag)] [sstring ("<>")] = PFunc(1.);
}

ECFG_bifurc_state_info::ECFG_bifurc_state_info (int l, int r)
  : ECFG_state_info (0, 0)
{
  bifurc = true;
  ldest = l;
  rdest = r;
}

void ECFG_scores::init_default_state_names()
{
  for (int s = 0; s < states(); ++s)
    state_info[s].name << ECFG_default_nonterminal << s+1;
}

bool ECFG_scores::is_left_regular() const
{
  for_const_contents (vector<ECFG_state_info>, state_info, info)
    if (info->r_context || info->r_emit || info->bifurc)
      return false;
  return true;
}

bool ECFG_scores::is_right_regular() const
{
  for_const_contents (vector<ECFG_state_info>, state_info, info)
    if (info->l_context || info->l_emit || info->bifurc)
      return false;
  return true;
}

void ECFG_scores::set_infix_len (int max_subseq_len)
{
  vector<sstring> warn_maxlen, warn_minlen, warn_minlen_infix;
  for_contents (vector<ECFG_state_info>, state_info, info)
    {
      if (info->infix)
	info->max_len = max_subseq_len;
      if (info->max_len >= 0 && info->min_len > info->max_len)
	warn_minlen.push_back (info->name);
      if (!info->prefix && !info->suffix && max_subseq_len >= 0)
	{
	  if (info->max_len > max_subseq_len)
	    warn_maxlen.push_back (info->name);
	  if (info->min_len > max_subseq_len)
	    warn_minlen_infix.push_back (info->name);
	}
    }

  if (warn_minlen.size())
    CLOGERR << "Warning -- in grammar "
	    << name
	    << ", the following states have '"
	    << EG_TRANSFORM_MINLEN
	    << "' greater than '"
	    << EG_TRANSFORM_MAXLEN
	    << "', and so will be inaccessible: "
	    << warn_minlen
	    << '\n';

  if (warn_maxlen.size())
    CLOGERR << "Warning -- in grammar "
	    << name
	    << ", the following states have '"
	    << EG_TRANSFORM_MAXLEN
	    << "' set to greater than the overriding maximum infix length of "
	    << max_subseq_len
	    << " specified on the command line, and yet are not designated as '"
	    << EG_TRANSFORM_PREFIX
	    << "' or '"
	    << EG_TRANSFORM_SUFFIX
	    << "': "
	    << warn_maxlen
	    << '\n';

  if (warn_minlen_infix.size())
    CLOGERR << "Warning -- in grammar "
	    << name
	    << ", the following states have '"
	    << EG_TRANSFORM_MINLEN
	    << "' set to greater than the overriding maximum infix length of "
	    << max_subseq_len
	    << " specified on the command line, and yet are not designated as '"
	    << EG_TRANSFORM_PREFIX
	    << "' or '"
	    << EG_TRANSFORM_SUFFIX
	    << "': "
	    << warn_minlen_infix
	    << '\n';
}

const ECFG_chain* ECFG_scores::first_single_pseudoterminal_chain() const
{
  for (int m = 0; m < (int) matrix_set.chain.size(); ++m)
    if (matrix_set.chain[m].word_len == 1 && matrix_set.chain[m].matrix != nullptr)
      return &matrix_set.chain[m];
  return (ECFG_chain*) 0;
}

set<sstring> ECFG_scores::gc_feature_set() const {
  set<sstring> feature;
  for_const_contents (vector<ECFG_state_info>, state_info, info)
    for_const_contents (ECFG_state_info::ECFG_state_annotation, info->annot, a)
    feature.insert (a->first);
  return feature;
}

vector<int> ECFG_scores::nonemit_states_unsorted() const
{
  vector<int> result;
  for (int s = 0; s < states(); ++s)
    if (state_info[s].emit_size() == 0)
      result.push_back(s);
  return result;
}

vector<int> ECFG_scores::nonemit_states() const
{
  const vector<int> unsorted = nonemit_states_unsorted();
  ((ECFG_scores*)this)->add_fake_bifurcation_transitions();  // cast away const
  const vector<int> sorted = Transition_methods::topological_sort (*this, unsorted);
  ((ECFG_scores*)this)->remove_fake_bifurcation_transitions();  // cast away const
  if (CTAGGING(1,ECFG_TOPOLOGICAL_SORT))
    {
      CL << "Sorted null states:";
      for_const_contents (vector<int>, sorted, s)
	CL << " " << state_info[*s].name << '(' << *s << ')';
      CL << "\n";
    }
  return sorted;
}

vector<int> ECFG_scores::emit_states() const
{
  vector<int> result;
  for (int s = 0; s < states(); ++s)
    if (state_info[s].emit_size() > 0)
      result.push_back(s);
  return result;
}

vector<int> ECFG_scores::bifurc_states() const
{
  vector<int> result;
  for (int s = 0; s < states(); ++s)
    if (state_info[s].bifurc)
      result.push_back (s);
  return result;
}

vector<vector<int> > ECFG_scores::left_bifurc() const
{
  vector<vector<int> > result (states());
  const vector<int> bif_states = bifurc_states();
  for (int rdest = 0; rdest < states(); ++rdest)
    for_const_contents (vector<int>, bif_states, b)
      if (state_info[*b].rdest == rdest)
	result[rdest].push_back (*b);
  return result;
}

vector<vector<int> > ECFG_scores::right_bifurc() const
{
  vector<vector<int> > result (states());
  const vector<int> bif_states = bifurc_states();
  for (int ldest = 0; ldest < states(); ++ldest)
    for_const_contents (vector<int>, bif_states, b)
      if (state_info[*b].ldest == ldest)
	result[ldest].push_back (*b);
  return result;
}

vector<int> ECFG_scores::get_pos2term (int state) const
{
  const ECFG_state_info& info = state_info[state];
  const ECFG_chain& chain = matrix_set.chain[info.matrix];
  const Alphabet& alph = alphabet;
  vector<int> pos2term (chain.word_len, -1);
  for (int mul = 1, i = 0; i < chain.word_len; mul *= alph.size(), ++i)
    for (int k = 0; k < (int) info.mul.size(); ++k)
      if (info.mul[k] == mul)
	pos2term[k] = i;
  return pos2term;
}

set<sstring> ECFG_scores::autodetect_potential_fold_string_tags() const
{
  set<sstring> fstag;
  if (!is_left_regular() && !is_right_regular())
    {
      const set<sstring> gc_tag = gc_feature_set();
      const vector<int> emits = emit_states();
      for_const_contents (set<sstring>, gc_tag, gc)
	{
	  bool consistent = true;
	  for (int i = 0; consistent && i < (int) emits.size(); ++i)
	    {
	      const ECFG_state_info& info = state_info[emits[i]];
	      ECFG_state_info::ECFG_state_annotation::const_iterator gc_iter = info.annot.find(*gc);
	      if (gc_iter == info.annot.end())
		consistent = false;
	      else
		{
		  const ECFG_state_info::String_prob_dist& spdist = gc_iter->second;
		  if (info.l_emit == 1 && info.r_emit == 1)
		    for_const_contents (ECFG_state_info::String_prob_dist, spdist, sp)
		      {
			const sstring& annot = sp->first;
			if (!Fold_char_enum::is_lchar(annot[0]) || !Fold_char_enum::is_rchar(annot[1]))
			  {
			    consistent = false;
			    break;
			  }
		      }
		  else if ((info.l_emit == 1 && info.r_emit == 0) || (info.l_emit == 0 && info.r_emit == 1))
		    for_const_contents (ECFG_state_info::String_prob_dist, spdist, sp)
		      {
			const sstring& annot = sp->first;
			if (Fold_char_enum::is_lchar(annot[0]) || Fold_char_enum::is_rchar(annot[0]))
			  {
			    consistent = false;
			    break;
			  }
		      }
		  else
		    consistent = false;
		}
	    }
	  if (consistent)
	    fstag.insert(*gc);
	}
    }
  return fstag;
}

void ECFG_scores::write (ostream& out) const
{
  for (int i = 0; i < (int) matrix_set.chain.size(); ++i)
    matrix_set.chain[i].matrix->write (out);
  for (int src = Start; src < states(); ++src)
    {
      for (int dest = 0; dest < states(); ++dest)
	out << transition (src, dest) << ' ';
      out << transition (src, End) << '\n';
    }
}

void ECFG_scores::read (istream& in)
{
  for (int i = 0; i < (int) matrix_set.chain.size(); ++i)
    matrix_set.chain[i].matrix->read (in);
  for (int src = Start; src < states(); ++src)
    {
      for (int dest = 0; dest < states(); ++dest)
	in >> transition (src, dest);
      in >> transition (src, End);
    }
}

// helper functions for annotate
void annotate_if_wild (sstring& s, int pos, char c) {
  if (s[pos] == ECFG_annotation_wildcard)
    s[pos] = c;
}

sstring sample_string (const ECFG_state_info::String_prob_dist& pdist, const PScores& pscores, bool want_max) {
  vector<double> p;
  vector<sstring> s;
  for_const_contents (ECFG_state_info::String_prob_dist, pdist, sp) {
    s.push_back (sp->first);
    p.push_back (Score2Prob (sp->second.eval_sc (pscores)));
  }
  return s[want_max
	   ? (max_element (p.begin(), p.end()) - p.begin())
	   : Rnd::choose(p)];
}

// annotate
void ECFG_scores::annotate (Stockholm& stock, const ECFG_cell_score_map& annot) const
{
  // initialise all annotations, unless already present
  for_const_contents (vector<ECFG_state_info>, state_info, info)
    for_const_contents (ECFG_state_info::ECFG_state_annotation, info->annot, a)
    {
      const sstring& tag = a->first;
      if (stock.gc_annot.find(tag) == stock.gc_annot.end())
	stock.gc_annot[tag] = sstring (stock.columns(), ECFG_annotation_wildcard);
    }

  // loop over subseq->state mappings
  for_const_contents (ECFG_cell_score_map, annot, ss)
    {
      const Subseq_coords& subseq = ss->first.first;
      const ECFG_state_info& info = state_info[ss->first.second];

      for_const_contents (ECFG_state_info::ECFG_state_annotation, info.annot, a)
	{
	  const sstring& tag = a->first;
	  const ECFG_state_info::String_prob_dist& pdist = a->second;

	  sstring& row_annot = stock.gc_annot[tag];
	  // do the annotation
	  if (pdist.size())
	    {
	      sstring val = sample_string (pdist, pscores, true);
	      if (info.emit_size())  // emit state: mark up emitted columns with annotation string
		{
		  if ((int) val.size() != info.emit_size())
		    THROWEXPR ("Annotation label '" << val << "' for state " << info.name << " (row " << tag << ") has " << val.size() << " characters; expected " << info.emit_size());
		  for (int pos = 0; pos < info.l_emit; ++pos)
		    annotate_if_wild (row_annot, subseq.start + pos, val[pos]);
		  for (int pos = 0; pos < info.r_emit; ++pos)
		    annotate_if_wild (row_annot, subseq.end() - info.r_emit + pos, val[info.l_emit + pos]);
		}
	      else if (info.sum_state && val.size() > 0)  // non-emit sum state: mark up entire subsequence with annotation char
		for (int pos = 0; pos < subseq.len; ++pos)
		  annotate_if_wild (row_annot, subseq.start + pos, val[0]);
	    }
	}
    }
}

// make_GFF
void ECFG_scores::make_GFF (GFF_list& gff_list,
			    const ECFG_cell_score_map& annot,
			    const char* seqname,
			    const ECFG_posterior_probability_calculator* pp_calc,
			    const ECFG_inside_calculator* ins_calc,
			    bool record_probs_of_all_states) const
{
  // sort (subseq,state) tuples inside-->outside
  const ECFG_subseq_state_inside_ordering inside_order (*this);
  vector<ECFG_subseq_state> subseq_state = map_keys (annot);
  sort (subseq_state.begin(), subseq_state.end(), inside_order);
  // set up a container for created IDs
  map<sstring,GFF> id_lookup;
  const sstring id_tag (GFF_ID_tag);
  const sstring parent_tag (GFF_Parent_tag);
  // loop over subseq->state mappings in outside-->inside order
  for_const_reverse_contents (vector<ECFG_subseq_state>, subseq_state, ss)
    {
      const Subseq_coords& subseq = ss->first;
      const int state = ss->second;
      const Loge cyk_ll = ((ECFG_cell_score_map&)annot)[*ss];   // cast away const, we know this is a valid key
      const Loge ll = pp_calc ? pp_calc->post_state_ll(state,subseq) : cyk_ll;

      const ECFG_state_info& info = state_info[state];

      for_const_contents (list<GFF>, info.gff, gff_tmpl)
	{
	  GFF gff (*gff_tmpl);

	  gff.seqname = seqname;
	  gff.start = subseq.start + 1;
	  gff.end = subseq.end();
	  gff.score = Nats2Bits (ll);

	  // group field
	  map<sstring,sstring> group_key_val = gff.get_key_value_map();

	  // handle ID
	  const sstring id_var = group_key_val[id_tag];
	  group_key_val[id_tag] = gff_list.create_unique_id();

	  // handle Parent
	  if (group_key_val.find(parent_tag) != group_key_val.end())
	    {
	      vector<sstring> parent_vals = GFF::split_values (group_key_val[parent_tag]);
	      for_contents (vector<sstring>, parent_vals, parent_val)
		if (id_lookup.find (*parent_val) != id_lookup.end())
		  {
		    const GFF& parent_gff = id_lookup[*parent_val];
		    if (parent_gff.start <= gff.start && parent_gff.end >= gff.end)
		      *parent_val = parent_gff.get_value (GFF_ID_tag);
		  }
	      group_key_val[parent_tag] = GFF::join_values (parent_vals);
	    }

	  // record CYK score
	  sstring cyk_val, cyk_tag;
	  cyk_tag << ECFG_GFF_LogCYK_tag;
	  if (record_probs_of_all_states)
	    cyk_tag << '(' << info.name << ')';
	  cyk_val << Nats2Bits (cyk_ll);
	  group_key_val[cyk_tag] = cyk_val;

	  // record posterior probabilities
	  if (pp_calc)
	    for (int s = 0; s < states(); ++s)
	      if (s == state || record_probs_of_all_states)
		{
		  sstring pp_val, pp_tag;
		  pp_tag << ECFG_GFF_LogPostProb_tag;
		  if (record_probs_of_all_states)
		    pp_tag << '(' << state_info[s].name << ')';
		  pp_val << Nats2Bits (pp_calc->post_state_ll (s, subseq));
		  group_key_val[pp_tag] = pp_val;
		}

	  // record inside probabilities
	  if (ins_calc)
	    for (int s = 0; s < states(); ++s)
	      if (s == state || record_probs_of_all_states)
		{
		  sstring ins_val, ins_tag;
		  ins_tag << ECFG_GFF_LogInsideProb_tag;
		  if (record_probs_of_all_states)
		    ins_tag << '(' << state_info[s].name << ')';
		  ins_val << Nats2Bits (ins_calc->state_inside_ll (s, subseq));
		  group_key_val[ins_tag] = ins_val;
		}

	  // update group field
	  gff.set_values (group_key_val);

	  // add to id_lookup
	  if (id_var.size())
	    id_lookup[id_var] = gff;

	  // add to gff_list
	  gff_list.push_back (gff);
	}
    }
}

void ECFG_scores::make_wiggle (ostream& wig_stream,
			       const ECFG_envelope& env,
			       const ECFG_posterior_probability_calculator& pp_calc,
			       const char* chrom)
{
  // the component weights do not depend on the subsequence, so evaluate them once
  vector<vector<double> > component_weight;
  for_const_contents (list<ECFG_wiggle_track>, wiggle, wig)
    {
      component_weight.push_back (vector<double>());
      for_const_contents (ECFG_wiggle_track::Component_weight_map, wig->component_weight, cw)
	component_weight.back().push_back (Score2Prob (cw->second.eval_sc (pscores)));
    }

  // one pass over the subsequences for all tracks, computing each state's posterior probability
  // at most once per subsequence; each track's sums are accumulated in the same order as one pass per track would
  vector<vector<double> > wig_score (wiggle.size(), vector<double> (env.seqlen, 0.));
  vector<Prob> post_prob (states());
  vector<int> post_prob_subseq (states(), -1);  // the subsequence for which post_prob[state] was computed
  for (int subseq_idx = 0; subseq_idx < env.subseqs(); ++subseq_idx)
    {
      const Subseq_coords& ss = env.subseq[subseq_idx];
      int track = 0;
      for_const_contents (list<ECFG_wiggle_track>, wiggle, wig)
	{
	  vector<double>::const_iterator weight_iter = component_weight[track].begin();
	  vector<double>& track_score = wig_score[track];
	  for_const_contents (ECFG_wiggle_track::Component_weight_map, wig->component_weight, cw)
	    {
	      const int nonterm_index = cw->first.first;
	      const int emit_pos = cw->first.second;
	      const double weight = *weight_iter++;
	      const ECFG_state_info& info = state_info[nonterm_index];
	      if (ss.len >= info.emit_size())
		{
		  const int column = emit_pos < info.l_context + info.l_emit
		    ? (ss.start + emit_pos - info.l_context)
		    : (ss.end() + emit_pos - info.l_context - info.l_emit - info.r_emit);
		  if (post_prob_subseq[nonterm_index] != subseq_idx)
		    {
		      post_prob[nonterm_index] = Nats2Prob (pp_calc.post_state_ll (nonterm_index, ss));
		      post_prob_subseq[nonterm_index] = subseq_idx;
		    }
		  track_score[column] += weight * post_prob[nonterm_index];
		}
	    }
	  ++track;
	}
    }

  write_wiggle (wig_stream, env, wig_score, chrom);
}

// Writes the track scores, however they were worked out: by the loop above, or
// by ECFG_wiggle_accumulator during a streaming Outside fill.
void ECFG_scores::write_wiggle (ostream& wig_stream,
				const ECFG_envelope& env,
				const vector<vector<double> >& wig_score,
				const char* chrom) const
{
  int track = 0;
  for_const_contents (list<ECFG_wiggle_track>, wiggle, wig)
    {
      wig_stream << "track type=wiggle_0 name=" << wig->name << '\n'
		 << "fixedStep chrom=" << chrom << " start=1 step=1\n";  // wiggle coordinates are 1-based
      const vector<double>& track_score = wig_score[track++];
      for (int col = 0; col < env.seqlen; ++col)
	wig_stream << track_score[col] << '\n';
    }
}

bool ECFG_scores::has_parametric_functions() const
{
  if (has_parametric_transitions)
    return true;

  for_const_contents (vector<ECFG_chain>, matrix_set.chain, chain)
    if (chain->is_parametric)
      return true;

  return false;
}

bool ECFG_scores::has_hidden_classes() const
{
  for_const_contents (vector<ECFG_chain>, matrix_set.chain, chain)
    if (chain->classes > 1)
      return true;

  return false;
}

bool ECFG_scores::has_GFF() const
{
  for_const_contents (vector<ECFG_state_info>, state_info, info)
    if (!info->gff.empty())
      return true;
  return false;
}

bool ECFG_scores::has_GC() const
{
  for_const_contents (vector<ECFG_state_info>, state_info, info)
    if (!info->annot.empty())
      return true;
  return false;
}

bool ECFG_scores::has_wiggle() const
{
  return !wiggle.empty();
}

void ECFG_scores::eval_funcs()
{
  if (has_parametric_transitions)
    for (int s = Start; s < states(); ++s)
      for (int d = End; d < states(); ++d)
	if (s != End && d != Start)
	  {
	    const PFunc& pfunc = trans_funcs.transition (s, d);
	    transition (s, d) = pfunc.is_null() ? -InfinityScore : pfunc.eval_sc (pscores);
	  }

  matrix_set.eval_funcs (pscores);

  if (CTAGGING(-3,ECFG_TRANS_SCORES))
    {
      CL << "ECFG_scores transition matrix:\n";
      show_transitions (CL);
    }

  if (CTAGGING(-1,ECFG_SCORES))
    {
      CL << "Evaluated ECFG_scores from PFunc's\n";
      pscores.show (CL);
      if (has_parametric_transitions)
	show_transitions (CL);
      for_const_contents (vector<ECFG_chain>, matrix_set.chain, chain)
	if (chain->is_parametric)
	  {
	    CL << "Chain (terminal " << chain->state << "):\n";
	    chain->matrix->write (CL);
	  }
    }
}

void ECFG_scores::remove_fake_bifurcation_transitions()
{
  for (int s = 0; s < states(); ++s)
    if (state_info[s].bifurc)
      {
	transition (s, state_info[s].ldest) = -InfinityScore;
	transition (s, state_info[s].rdest) = -InfinityScore;
      }
}

void ECFG_scores::add_fake_bifurcation_transitions()
{
  // first add fake transitions for all bifurcations
  for (int s = 0; s < states(); ++s)
    if (state_info[s].bifurc)
      {
	transition (s, state_info[s].ldest) = 0;
	transition (s, state_info[s].rdest) = 0;
      }

  // now figure out which non-emit states have a path to End
  // not sure if this algorithm accurately detects all such paths involving bifurcations.... hmmm...
  const vector<vector<int> > incoming = Transition_methods::incoming_states (*this);
  vector<int> is_empty (states(), 0);
  set<int> new_empties;
  for (int s = 0; s < states(); ++s)
    if (!state_info[s].bifurc && state_info[s].emit_size() == 0 && transition(s,End) > -InfinityScore)
      new_empties.insert (s);
  while (new_empties.size())
    {
      for_const_contents (set<int>, new_empties, s)
	is_empty[*s] = 1;
      set<int> next_new_empties;
      for_const_contents (set<int>, new_empties, dest)
	{
	  for_const_contents (vector<int>, incoming[*dest], src)
	    {
	      const ECFG_state_info& info = state_info[*src];
	      if (info.emit_size() == 0)
		{
		  if (info.bifurc)
		    {
		      if (is_empty[info.ldest] && is_empty[info.rdest])
			next_new_empties.insert (*src);
		    }
		  else
		    next_new_empties.insert (*src);
		}
	    }
	}
      new_empties.swap (next_new_empties);
    }

  // now remove all fake bifurcation transitions, *except* from A->B, where the bifurcation is A->BC (or A->CB) and C is empty.
  for (int s = 0; s < states(); ++s)
    if (state_info[s].bifurc)
      {
	if (!is_empty[state_info[s].rdest])
	  transition (s, state_info[s].ldest) = -InfinityScore;
	if (!is_empty[state_info[s].ldest])
	  transition (s, state_info[s].rdest) = -InfinityScore;
      }
}

void ECFG_scores::show (ostream& out) const
{
  for (int s = 0; s < states(); ++s)
    {
      out << "State " << s << ": ";
      state_info[s].show (out);
    }
  out << "Transition scores:\n";
  show_transitions (out);
}

// limit on the number of columns of a sampled parse tree, when no maximum length is given
#define ECFG_SIMULATION_MAX_COLUMNS 100000000

namespace {
  // an emission in a sampled parse tree
  struct ECFG_sampled_emission
  {
    int state;  // the emitting nonterminal
    vector<int> col_id;  // IDs of the emitted columns, in the order of the rule (left emissions, then right emissions)
  };
}

ECFG_simulation::ECFG_simulation (const ECFG_scores& ecfg, const PHYLIP_tree& tree,
				  int min_len, int max_len, bool want_ancestors, int max_parse_trees)
  : Stockade (0, 0),
    ecfg (ecfg),
    counts (ecfg),
    parse_trees_sampled (0)
{
  const int states = ecfg.states();
  const int alph_size = ecfg.alphabet.size();

  // emissions with context cannot be sampled column by column
  for (int s = 0; s < states; ++s)
    {
      const ECFG_state_info& info = ecfg.state_info[s];
      if (!info.bifurc && info.emit_size() > 0 && (info.l_context || info.r_context))
	THROWEXPR ("Can't simulate from this grammar: nonterminal " << info.name << " emits with context pseudoterminals");
    }

  // outgoing transitions of Start (index 0) and of each non-bifurcation state s (index s+1)
  vector<vector<int> > out_dest (states + 1);
  vector<vector<double> > out_prob (states + 1);
  for (int s = Start; s < states; ++s)
    if (s == Start || !ecfg.state_info[s].bifurc)
      {
	for (int d = End; d < states; ++d)
	  if (d != Start)
	    {
	      const Prob p = Score2Prob (ecfg.transition (s, d));
	      if (p > 0)
		{
		  out_dest[s+1].push_back (d);
		  out_prob[s+1].push_back (p);
		}
	    }
      }

  // Walk a parse tree, depth first, starting from Start. At each null or emit nonterminal, choose_dest(state) gives the
  // next state; at each emission, emit(state) is called; fork() is called at each bifurcation, before its left subtree,
  // and join() before its right subtree. The walk ends when the last subtree ends, or when emit() returns false. The walk is first done with random choices, to sample a parse tree and count its columns
  // (rejecting it if it is too short or too long); then, for the accepted parse tree, again with the recorded
  // choices, to place its columns.
  stack<int> pending;  // right-hand nonterminals of the bifurcations whose left subtrees are being walked
  auto walk = [&] (auto choose_dest, auto emit, auto fork, auto join)
    {
      while (!pending.empty())
	pending.pop();
      int state = Start;
      while (true)
	{
	  // 'state' has just been entered
	  if (state == End)
	    {
	      if (pending.empty())
		return;
	      state = pending.top();
	      pending.pop();
	      join();
	      if (CTAGGING(0,ECFG_SIM))
		CL << "Popping state " << ecfg.state_info[state].name << " from the stack\n";
	      continue;
	    }
	  if (state != Start)
	    {
	      const ECFG_state_info& info = ecfg.state_info[state];
	      if (info.bifurc)
		{
		  if (CTAGGING(0,ECFG_SIM))
		    CL << "Bifurcating: " << info.name << " => " << ecfg.state_info[info.ldest].name
		       << ' ' << ecfg.state_info[info.rdest].name << '\n';
		  pending.push (info.rdest);
		  fork();
		  state = info.ldest;
		  continue;
		}
	      if (info.emit_size() && !emit (state))
		return;
	    }
	  const int dest = choose_dest (state);
	  if (CTAGGING(0,ECFG_SIM))
	    CL << "Transforming: "
	       << (state == Start ? Grammar_start_state_name : ecfg.state_info[state].name.c_str())
	       << " => "
	       << (dest == End ? Grammar_end_state_name : ecfg.state_info[dest].name.c_str())
	       << '\n';
	  state = dest;
	}
    };

  // sample parse trees until one has an acceptable number of columns
  const int col_limit = max_len >= 0 ? max_len : ECFG_SIMULATION_MAX_COLUMNS;
  typedef pair<int,int> Transition;
  vector<Transition> trans;  // transitions of the parse tree, in the order of the walk
  int n_cols = 0;
  while (true)
    {
      if (parse_trees_sampled >= max_parse_trees)
	THROWEXPR ("Sampled " << parse_trees_sampled << " parse trees, none of which had between " << min_len << " and " << col_limit
		   << " columns. Change the length limits, or the grammar's probability of ending the parse.");
      ++parse_trees_sampled;

      trans.clear();
      n_cols = 0;
      bool too_long = false;
      walk ([&] (int state)
	    {
	      const vector<double>& prob = out_prob[state+1];
	      if (prob.empty())
		THROWEXPR ("Can't simulate from this grammar: nonterminal "
			   << (state == Start ? Grammar_start_state_name : ecfg.state_info[state].name.c_str())
			   << " has no rules with nonzero probability");
	      const int dest = out_dest[state+1][Rnd::choose (prob)];
	      trans.push_back (Transition (state, dest));
	      return dest;
	    },
	    [&] (int state)
	    {
	      n_cols += ecfg.state_info[state].emit_size();
	      too_long = n_cols > col_limit;
	      return !too_long;
	    },
	    [] () { },
	    [] () { });

      if (too_long && max_len < 0)
	THROWEXPR ("Sampled a parse tree with more than " << col_limit << " columns; give a maximum length, or change the grammar's probability of ending the parse");
      if (!too_long && n_cols >= min_len)
	break;
    }
  CTAG(3,ECFG_SIM) << "Sampled a parse tree with " << n_cols << " columns (" << parse_trees_sampled << " parse trees sampled)\n";

  // count the transitions of the accepted parse tree
  for_const_contents (vector<Transition>, trans, t)
    ++counts.transition (t->first, t->second);

  // place the columns of the accepted parse tree:
  // replay the walk, inserting each emission's columns into a list of column IDs
  vector<ECFG_sampled_emission> emission;
  list<int> seq;  // column IDs, in alignment order
  {
    list<int>::iterator pos = seq.end();  // insertion point for the next emission
    stack<list<int>::iterator> pending_pos;  // insertion points of the pending right-hand nonterminals
    vector<Transition>::const_iterator next_trans = trans.begin();
    int next_id = 0;
    walk ([&] (int) { return (next_trans++)->second; },
	  [&] (int state)
	  {
	    const ECFG_state_info& info = ecfg.state_info[state];
	    ECFG_sampled_emission em;
	    em.state = state;
	    for (int i = 0; i < info.emit_size(); ++i)
	      em.col_id.push_back (next_id++);
	    seq.insert (pos, em.col_id.begin(), em.col_id.end());
	    for (int i = 0; i < info.r_emit; ++i)  // later emissions go between the left and right emissions
	      --pos;
	    emission.push_back (em);
	    return true;
	  },
	  [&] () { pending_pos.push (pos); },
	  [&] ()
	  {
	    pos = pending_pos.top();
	    pending_pos.pop();
	  });
  }

  // map column IDs to alignment columns
  vector<int> id2col (n_cols);
  int n_col = 0;
  for_const_contents (list<int>, seq, col_id)
    id2col[*col_id] = n_col++;

  // the rows are the named leaves, and (optionally) the named internal nodes
  typedef map<int,int> Node_row_map;
  Node_row_map node2row;
  for (int n = 0, r = 0; n < tree.nodes(); ++n)
    if (tree.node_name[n].size() && (want_ancestors || tree.is_leaf (n)))
      node2row[n] = r++;

  // create the Stockade
  Stockade stockade (node2row.size(), n_cols);
  for_const_contents (Node_row_map, node2row, nr)
    {
      const int r = nr->second;
      stockade.align.row_name[r]
	= stockade.np[r].name
	= tree.node_name[nr->first];

      stockade.np[r].seq = Biosequence (n_cols);
      stockade.np[r].dsq = Digitized_biosequence (n_cols);
      stockade.np[r].prof_w = Weight_profile (n_cols);
      stockade.np[r].prof_sc = Score_profile (n_cols);

      for (int c = 0; c < n_cols; ++c)
	stockade.align.path.row(r)[c] = true;
    }

  // annotation rows
  for (int s = 0; s < states; ++s)
    for_const_contents (ECFG_state_info::ECFG_state_annotation, ecfg.state_info[s].annot, a)
      if (stockade.align.gc_annot.find (a->first) == stockade.align.gc_annot.end())
	stockade.align.set_gc_annot (a->first, sstring (n_cols, ECFG_annotation_wildcard));

  // the chain used on each branch (indexed by [chain][node]; at the root, the chain whose initial distribution is used),
  // and the rate matrices of these chains, with the total rate out of each state
  const int n_chains = ecfg.matrix_set.chain.size();
  vector<vector<int> > lineage_chain (n_chains);
  vector<array2d<double> > rate (n_chains);
  vector<vector<double> > exit_rate (n_chains);
  for (int c = 0; c < n_chains; ++c)
    {
      const ECFG_chain& chain = ecfg.matrix_set.chain[c];
      if (chain.matrix)
	{
	  const EM_matrix_base& em_mat = *chain.matrix;
	  const int m = em_mat.m();
	  rate[c] = array2d<double> (m, m, 0.);
	  exit_rate[c] = vector<double> (m, 0.);
	  for (int i = 0; i < m; ++i)
	    for (int j = 0; j < m; ++j)
	      if (i != j)
		exit_rate[c][i] += (rate[c](i,j) = max (0., (double) em_mat.R (i+1, j+1)));
	}
      else
	{
	  if (chain.gs_tag != ECFG_IMPLICIT_GS_TAG_NODENAME
	      && chain.gs_tag[0] != ECFG_IMPLICIT_GS_TAG_EQUALS
	      && chain.gs_tag[0] != ECFG_IMPLICIT_GS_TAG_ANCESTOR)
	    CLOGERR << "Warning: hybrid chain (" << chain.state << ") is selected by "
		    << Stockholm_sequence_annotation << " tag '" << chain.gs_tag
		    << "', which has no values in a simulation; using the component labeled '"
		    << chain.gs_values[0] << "' on every branch\n";
	}
      lineage_chain[c] = ecfg.matrix_set.lineage_chain_index (c, tree, (const Stockholm*) 0, false);
      if (CTAGGING(1,ECFG_SIM))
	CL << "Chain " << c << ": component chain at each node (" << lineage_chain[c] << ")\n";
    }

  // sample the alignment columns
  vector<int> node_state (tree.nodes());
  for (int e = 0; e < (int) emission.size(); ++e)
    {
      const ECFG_sampled_emission& em = emission[e];
      const ECFG_state_info& info = ecfg.state_info[em.state];
      const vector<int>& node_chain = lineage_chain[info.matrix];

      // annotations
      for_const_contents (ECFG_state_info::ECFG_state_annotation, info.annot, tag_val)
	if (tag_val->second.size())
	  {
	    const sstring val = sample_string (tag_val->second, ecfg.pscores, false);
	    if ((int) val.size() != info.emit_size())
	      THROWEXPR ("Annotation label '" << val << "' for state " << info.name << " (row " << tag_val->first
			 << ") has " << val.size() << " characters; expected " << info.emit_size());
	    sstring& row_annot = stockade.align.gc_annot[tag_val->first];
	    for (int k = 0; k < info.emit_size(); ++k)
	      row_annot[id2col[em.col_id[k]]] = val[k];
	  }

      // simulate the Markov chain on the tree
      const int root_chain = node_chain[tree.root];
      node_state[tree.root] = Rnd::choose (ecfg.matrix_set.chain[root_chain].matrix->pi);
      ++counts.stats[root_chain].s[node_state[tree.root]];  // increment start count
      for_rooted_branches_pre (tree, b)
	{
	  const int
	    p = (*b).first,
	    n = (*b).second;
	  const double t = (*b).length;
	  const int c = node_chain[n];
	  const array2d<double>& rate_matrix = rate[c];
	  Update_statistics& stats = counts.stats[c];
	  int state = node_state[p];
	  double tsim = 0.;
	  vector<double> rate_matrix_row (rate_matrix.xsize());
	  while (true)
	    {
	      const double r = exit_rate[c][state];
	      const double wait_time = r > 0 ? (-Math_fn::math_log (Rnd::prob()) / r) : t;
	      if (r <= 0 || tsim + wait_time > t)
		{
		  stats.w[state] += t - tsim;  // increment wait time
		  break;
		}

	      tsim += wait_time;
	      stats.w[state] += wait_time;  // increment wait time

	      for (int j = 0; j < (int) rate_matrix_row.size(); ++j)
		rate_matrix_row[j] = rate_matrix (state, j);
	      const int next_state = Rnd::choose (rate_matrix_row);
	      ++stats.u(state,next_state);  // increment transition usage
	      state = next_state;
	    }
	  node_state[n] = state;
	  if (CTAGGING(1,ECFG_SIM))
	    CL << "Emission " << e << ", node " << n << ", parent " << p
	       << ": parent state " << node_state[p] << ", child state " << node_state[n] << '\n';
	}

      // write the emitted symbols into the rows
      for_const_contents (Node_row_map, node2row, nr)
	{
	  Named_profile& np = stockade.np[nr->second];
	  for (int k = 0; k < info.emit_size(); ++k)
	    {
	      const int pos = info.l_context + k;  // position in the rule's list of pseudoterminals
	      int esym = (node_state[nr->first] / info.mul[pos]) % alph_size;
	      if (info.comp[pos])
		esym = ecfg.alphabet.complement (esym);

	      const int ecol = id2col[em.col_id[k]];
	      np.seq[ecol] = ecfg.alphabet.int2char (esym);
	      np.dsq[ecol] = esym;
	      np.prof_w[ecol][esym] = (Prob) 1.;
	      np.prof_sc[ecol][esym] = (Score) 0;
	    }
	}
    }

  // add tree to Stockade
  sstring tree_string;
  tree.write (tree_string, 0);
  tree_string.chomp();
  stockade.align.add_gf_annot (sstring (Stockholm_New_Hampshire_tag), tree_string);

  // assign Stockade
  ((Stockade&) *this) = stockade;
}

void ECFG_simulation::add_counts_to_stockade()
{
  sstring counts_text;
  ECFG_builder::chain_counts2stream (counts_text, ecfg.alphabet, ecfg, counts);
  const vector<sstring> counts_lines = counts_text.split ("\n");
  for_const_contents (vector<sstring>, counts_lines, cl)
    align.add_gf_annot (sstring (EG_CHAIN_COUNTS), *cl);
}

ECFG_subseq_state_inside_ordering::ECFG_subseq_state_inside_ordering (const ECFG_scores& ecfg)
{
  const vector<int> emit_states = ecfg.emit_states();
  const vector<int> nonemit_states = ecfg.nonemit_states();
  // nonemit_states are topologically sorted; see Transition_methods::topological_sort()
  // inside algorithm fills emit states, then null states in reverse topological order
  int order = 0;
  state_order[End] = order++;
  for_const_contents (vector<int>, emit_states, s)
    state_order[*s] = order++;
  for_const_reverse_contents (vector<int>, nonemit_states, s)
    state_order[*s] = order++;
  state_order[Start] = order;
}

ECFG_counts::ECFG_counts (const ECFG_scores& ecfg) :
  ECFG<Prob> (ecfg, 0.),
  ecfg (&ecfg),
  stats (ecfg.matrix_set.chain.size(), Update_statistics (0)),
  filled_down (ecfg.matrix_set.chain.size(), false),

  state_annot_count (ecfg.states(), vector<String_counts> (ecfg.gc_feature_set().size())),

  var_counts (ecfg.pscores)
{
  for (int i = 0; i < (int) stats.size(); ++i)
    if (ecfg.matrix_set.chain[i].type != Hybrid)
      stats[i] = Update_statistics (ecfg.matrix_set.chain[i].matrix->m());
}

void ECFG_counts::clear (double pseud_init, double pseud_mutate, double pseud_wait)
{
  for (int i = 0; i < (int) stats.size(); ++i)
    {
      if (ecfg->matrix_set.chain[i].type == Parametric)  // don't use pseudocounts on parametric chains
	stats[i].clear (0., 0., 0.);
      else
	stats[i].clear (pseud_init, pseud_mutate, pseud_wait);
    }
  for (int src = Start; src < states(); ++src)
    {
      transition (src, End) = 0.;
      for (int dest = 0; dest < states(); ++dest)
	transition (src, dest) = 0.;
    }
  for (int s = 0; s < states(); ++s)
    for_contents (vector<String_counts>, state_annot_count[s], sc)
      sc->clear();
}

void ECFG_counts::update_ecfg (ECFG_scores& ecfg)
{
  // if nothing to update, bail
  const bool update_params = ecfg.has_parametric_functions();
  if (!update_params && !ecfg.update_rates && !ecfg.update_rules)
    {
      CLOGERR << "Warning: ECFG is not updatable\n";
      return;
    }

  // update the various bits
  if (ecfg.update_rates || update_params)
    transform_ecfg_stats (ecfg);

  if (ecfg.update_rates)
    update_ecfg_rates (ecfg);

  if (ecfg.update_rules)
    update_ecfg_rules (ecfg);

  if (update_params)
    update_ecfg_params (ecfg);
}

// Back-transform the eigenvector-basis counts into wait times and transition
// usages. This is a separate step from the chain M-step below because a
// parametric grammar needs the statistics whether or not its chain matrices
// are updated directly: inc_var_counts reads them to get the counts of the
// parameters the matrices are functions of. It must happen exactly once per
// set of counts, since transform accumulates into stats[i].w and stats[i].u.
void ECFG_counts::transform_ecfg_stats (const ECFG_scores& ecfg)
{
  for (int i = 0; i < (int) stats.size(); ++i)
    {
      // skip if this is a lineage-dependent model
      if (ecfg.matrix_set.chain[i].type == Hybrid)
	continue;

      // skip if fill_down() not called
      if (!filled_down[i])
	continue;

      stats[i].transform (*ecfg.matrix_set.chain[i].matrix, true);
      if (CTAGGING(2,ECFG_STATS))
	CL << "Update statistics for matrix #" << i << ":\n" << stats[i];
    }
}

void ECFG_counts::update_ecfg_rates (ECFG_scores& ecfg)
{
  // update substitution rates
  for (int i = 0; i < (int) stats.size(); ++i)
    {
      // skip if this is a lineage-dependent model
      if (ecfg.matrix_set.chain[i].type == Hybrid)
	continue;

      // skip if fill_down() not called
      if (!filled_down[i])
	continue;

      ecfg.matrix_set.chain[i].matrix->quick_M (stats[i], true, true);
    }
}

void ECFG_counts::update_ecfg_rules (ECFG_scores& ecfg)
{
  // log counts
  if (CTAGGING(2,ECFG_STATS))
    {
      CL << "ECFG transition counts:\n";
      show_transitions (CL);
    }

  // update rule probs
  for (int src = Start; src < ecfg.states(); ++src)
    {
      ECFG_state_info* info = src >= 0 ? &ecfg.state_info[src] : 0;
      if (info ? info->bifurc : false)
	continue;
      double norm = transition (src, End);
      for (int dest = 0; dest < ecfg.states(); ++dest)
	norm += transition (src, dest);
      if (norm > 0)
	{
	  ecfg.transition (src, End) = Prob2Score (transition (src, End) / norm);
	  for (int dest = 0; dest < ecfg.states(); ++dest)
	    ecfg.transition (src, dest) = Prob2Score (transition (src, dest) / norm);
	}
    }
}

// Convert the expected sufficient statistics into counts for the grammar's
// parameters, at the current parameter values.
void ECFG_counts::fill_var_counts (PCounts& counts, const ECFG_scores& ecfg)
{
  if (ecfg.pcounts.groups())
    counts = ecfg.pcounts;
  else
    counts.clear();
  inc_var_counts (counts, ecfg);
}

void ECFG_counts::update_ecfg_params (ECFG_scores& ecfg)
{
  // var_counts holds the counts at the parameter values the E-step ran at;
  // it is what gets reported as the expected-counts block, so it is computed
  // once, here, and not touched again.
  fill_var_counts (var_counts, ecfg);

  if (CTAGGING(3,ECFG_COUNTS))
    {
      CL << "Converted ECFG_counts to PCounts:\n";
      var_counts.show (CL);
      if (ecfg.pcounts.groups())
	{
	  CL << "Pseudocounts:\n";
	  ecfg.pcounts.show (CL);
	}
    }

  // The objective the loop below is climbing, for the log. Both calls need
  // the chains rebuilt from the parameters, because update_ecfg_rates has
  // just overwritten the parametric chains' matrices with the rev estimate;
  // that costs an eigendecomposition apiece, so it is done only when asked for.
  const bool log_mstep = CTAGGING(5,RATE_EM_MSTEP);
  Loge ell_before = 0.;
  if (log_mstep)
    {
      ecfg.eval_funcs();
      ell_before = chain_expected_log_likelihood (ecfg);
      CTAG(5,RATE_EM RATE_EM_MSTEP) << "Expected log-likelihood before parametric M-step: " << ell_before << "\n";
    }

  // Update the groups in sequence, re-deriving the counts from the current
  // parameters before each one, so that every group is maximized given the
  // groups already updated. Updating them all from one set of counts, as this
  // used to, is a Jacobi iteration rather than a maximization: when k trained
  // rates multiply the same rates they each receive the same count and the
  // same waiting time, so the correct factor is applied k times instead of
  // once, which diverges for k >= 3. See section 7 of doc/EM-audit.md.
  //
  // Only the counts change between groups, not the statistics: the E-step is
  // over, and inc_var_counts reads the parameter functions and pscores
  // directly, so no eval_funcs() or eigendecomposition is needed in the loop.
  // Groups are visited in index order, which is as good as any: every order is
  // a conditional maximization, and they differ only in rate of convergence.
  PCounts group_counts (ecfg.pscores);
  bool first = true;
  for_const_contents (set<int>, ecfg.mutable_pgroups, g)
    {
      if (first)
	{
	  group_counts = var_counts;  // the first group sees the counts as they stand
	  first = false;
	}
      else
	fill_var_counts (group_counts, ecfg);
      group_counts.optimise_group (*g, ecfg.pscores);
    }

  if (log_mstep)
    {
      ecfg.eval_funcs();
      const Loge ell_after = chain_expected_log_likelihood (ecfg);
      CTAG(5,RATE_EM RATE_EM_MSTEP) << "Expected log-likelihood after parametric M-step: " << ell_after << "\n";
      if (ell_after < ell_before)
	CTAG(5,RATE_EM RATE_EM_MSTEP)
	  << "Warning: the parametric M-step lowered the expected complete-data log-likelihood by "
	  << ell_before - ell_after << " nats; a conditional maximization cannot do that\n";
    }
}

// The expected complete-data log-likelihood of the substitution process,
// summed over the grammar's chains, at their current matrices. Call
// ECFG_scores::eval_funcs() first if the parameters have moved.
Loge ECFG_counts::chain_expected_log_likelihood (const ECFG_scores& ecfg) const
{
  Loge ell = 0.;
  for (int c = 0; c < (int) stats.size(); ++c)
    {
      if (ecfg.matrix_set.chain[c].type == Hybrid || !filled_down[c])
	continue;
      NatsPMulAcc (ell, stats[c].expected_log_likelihood (*ecfg.matrix_set.chain[c].matrix));
    }
  return ell;
}

void ECFG_counts::show (const ECFG_scores& ecfg, ostream& out) const
{
  for (int c = 0; c < (int) stats.size(); ++c)
    {
      out << "Chain " << c << "\n";
      if (!filled_down[c])
	out << "[not filled]\n";
      else
	out << stats[c];
    }
  if (ecfg.has_parametric_functions())
    {
      out << "Parameter counts:\n";
      var_counts.show (out);
    }
  out << "Transition counts:\n";
  show_transitions (out);
}

void ECFG_counts::inc_var_counts (PCounts&           var_counts,
				  const ECFG_scores& ecfg,
				  const Prob         weight)
{
  if (ecfg.has_parametric_transitions)
    for (int s = Start; s < states(); ++s)
      for (int d = End; d < states(); ++d)
	if (s != End && d != Start)
	  {
	    const PFunc& pfunc = ecfg.trans_funcs.transition (s, d);
	    if (!pfunc.is_null())
	      pfunc.inc_var_counts (var_counts, ecfg.pscores, weight * transition (s, d));
	  }

  for (int c = 0; c < (int) stats.size(); ++c)
    {
      const ECFG_chain& chain = ecfg.matrix_set.chain[c];
      if (chain.type == Hybrid)  // skip if this chain is a lineage-dependent model
	continue;
      chain.inc_var_counts (stats[c], var_counts, ecfg.pscores, weight);
    }

  for (int s = 0; s < states(); ++s)
    {
      const ECFG_state_info& info = ecfg.state_info[s];
      const set<sstring> gc_feat_set = ecfg.gc_feature_set();
      int n_feat = 0;
      for_const_contents (set<sstring>, gc_feat_set, f)
	{
	  // (look the row up without adding it: a state that does not annotate a row must not acquire an empty annotation for it)
	  const ECFG_state_info::ECFG_state_annotation::const_iterator annot_iter = info.annot.find (*f);
	  if (annot_iter != info.annot.end())
	    {
	      const ECFG_state_info::String_prob_dist& sprob = annot_iter->second;
	      const String_counts& scount = state_annot_count[s][n_feat];
	      for_const_contents (String_counts, scount, sc) {
		ECFG_state_info::String_prob_dist::const_iterator sprob_iter = sprob.find (sc->first);
		if (sprob_iter != sprob.end())
		  sprob_iter->second.inc_var_counts (var_counts, ecfg.pscores, weight * sc->second);
	      }
	    }
	  ++n_feat;
	}
    }
}

void ECFG_state_info::show (ostream& out) const
{
  out << "name=" << name << " bifurc=" << bifurc << " ldest=" << ldest << " rdest=" << rdest << " matrix=" << matrix;
  out << " l_context=" << l_context << " l_emit=" << l_emit << " r_emit=" << r_emit << " r_context=" << r_context;

  out << " mul=(" << mul << ')';

  out << " comp=(" << comp << ')';

  out << '\n';
}
