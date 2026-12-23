#include <queue>
#include "ecfg/ecfgdp.h"
#include "hmm/singletmpl.h"
#include "util/vector_output.h"
#include "ecfg/ecfgsexpr.h"

#if defined(BEAGLE_INCLUDED) && BEAGLE_INCLUDED
#include "libhmsbeagle/beagle.h"
#endif /* BEAGLE_INCLUDED */


#define ECFGDP_REPORT_INTERVAL 100000  /* number of bifurcations between logfile messages during DP */
#define ECFG_MIN_TRACEBACK_ERROR_TOLERANCE  1e-3  /* max permissible error for ECFG traceback */

ECFG_matrix::ECFG_matrix (const ECFG_scores& ecfg, Stockholm& stock, const ECFG_envelope& env, int groups, int pinned, bool spine)
  : ecfg (ecfg),
    env (env),
    stock (stock),
    tree (stock),
    final_loglike (-InfinityLoge),
    bifs_done (0),
    last_bifs_done (0),
    total_bifs (env.n_bif()),
    win_groups (groups),
    win_group_rows (groups > 0 ? env.max_band_subseqs_per_end() : 0),
    win_long_rows (groups > 0 ? env.long_subseqs() : 0),
    win_pinned (groups > 0 ? pinned : 0),
    win_lo (0),
    win_hi (-1),
    spine_states (0),
    lineage_chain_index (ecfg.matrix_set.chain.size()),
    lineage_matrix (ecfg.matrix_set.chain.size())
{
  // display ECFG
  if (CTAGGING(1,ECFG_SCORES ECFGDP ECFG_SHOW))
    {
      CL << "About to allocate DP matrix for the following ECFG:\n";
      ecfg.show (CL);
    }

  // allocate DP matrix: one row per subsequence, or, for a window, the rows of
  // the prefixes and the suffixes plus a rotating block for each of `groups`
  // end positions
  const int cell_rows = groups > 0
    ? win_long_rows + (win_pinned + groups) * win_group_rows
    : env.subseqs();
  if (CTAGGING(3,ALLOC))
    CL << "Allocating " << sizeof(Loge)*(size_t)cell_rows*ecfg.states() << " bytes for DP matrix ("
       << cell_rows << (groups > 0 ? " window rows * " : " subseqs * ") << ecfg.states() << " states)\n";
  cell.resize (cell_rows, ecfg.states(), -InfinityLoge);  // default cell score is -infinity

  // allocate the spine
  if (groups > 0 && spine)
    {
      spine_state = vector<int> (ecfg.states(), -1);
      for (int s = 0; s < ecfg.states(); ++s)
	if (ecfg.state_info[s].bifurc && spine_state[ecfg.state_info[s].ldest] < 0)
	  spine_state[ecfg.state_info[s].ldest] = spine_states++;
      if (spine_states > 0)
	{
	  if (CTAGGING(3,ALLOC))
	    CL << "Allocating " << sizeof(Loge)*(size_t)env.subseqs()*(size_t)spine_states
	       << " bytes for the DP spine (" << env.subseqs() << " subseqs * " << spine_states
	       << " of " << ecfg.states() << " states)\n";
	  this->spine = vector<Loge> ((size_t) env.subseqs() * (size_t) spine_states, -InfinityLoge);
	}
      else
	spine_state.clear();
    }

  // prepare ECFG
  ((ECFG_scores&) ecfg).eval_funcs();  // cast away const (lazy hack, to ensure PFunc's are eval'd before any DP is done)

  // initialise ECFG summary data
  emit_states = ecfg.emit_states();
  // nonemit_states are sorted; see Transition_methods::topological_sort()
  nonemit_states = ecfg.nonemit_states();
  // inside algorithm fills null states in reverse topological order
  inside_fill_states = emit_states;
  inside_fill_states.insert (inside_fill_states.end(), nonemit_states.rbegin(), nonemit_states.rend());
  // outside algorithm fills null states in topological order
  outside_fill_states = emit_states;
  outside_fill_states.insert (outside_fill_states.end(), nonemit_states.begin(), nonemit_states.end());
  // incoming & outgoing states
  incoming = Transition_methods::selected_incoming_states (ecfg, outside_fill_states);
  outgoing = Transition_methods::selected_outgoing_states (ecfg, inside_fill_states);
  // incoming & outgoing transition log-likelihoods
  incoming_ll = vector<vector<Loge> > (ecfg.states(), vector<Loge>());
  outgoing_ll = vector<vector<Loge> > (ecfg.states(), vector<Loge>());
  start_ll = vector<Loge> (ecfg.states());
  end_ll = vector<Loge> (ecfg.states());
  for (int s = 0; s < ecfg.states(); ++s)
    {
      for (int i = 0; i < (int) incoming[s].size(); ++i)
	incoming_ll[s].push_back (trans_ll (incoming[s][i], s));
      for (int i = 0; i < (int) outgoing[s].size(); ++i)
	outgoing_ll[s].push_back (trans_ll (s, outgoing[s][i]));
      start_ll[s] = trans_ll (Start, s);
      end_ll[s] = trans_ll (s, End);
    }
  // bifurcations
  left_bifurc = ecfg.left_bifurc();
  right_bifurc = ecfg.right_bifurc();
  // log
  if (CTAGGING(-1,ECFG_SORT_STATES))
    {
      CL << "ECFG emit states: " << emit_states << "\n";
      CL << "ECFG nonemit states: " << nonemit_states << "\n";
      CL << "ECFG inside fill states: " << inside_fill_states << "\n";
      CL << "ECFG outside fill states: " << outside_fill_states << "\n";
    }

  // initialize hybrid chain stuff
  for (int c = 0; c < (int) ecfg.matrix_set.chain.size(); ++c)
    {
      lineage_chain_index[c] = ecfg.matrix_set.lineage_chain_index (c, tree, &stock, true);
      lineage_matrix[c] = vector<const EM_matrix_base*> (tree.nodes(), (const EM_matrix_base*) 0);
      for (int n = 0; n < tree.nodes(); ++n)
	lineage_matrix[c][n] = ecfg.matrix_set.chain[lineage_chain_index[c][n]].matrix;
      if (CTAGGING(3,HYBRID_CHAIN))
	CL << "lineage_chain_index[" << c << "] = (" << lineage_chain_index[c] << ")\n";
    }
}

void ECFG_matrix::spine_save (int subseq_idx)
{
  if (spine_states <= 0)
    return;
  const int row = row_of (subseq_idx);
  for (int s = 0; s < ecfg.states(); ++s)
    if (spine_state[s] >= 0)
      spine[(size_t) subseq_idx * (size_t) spine_states + (size_t) spine_state[s]] = cell (row, s);
}

// Declares that the window holds the band's rows for the end positions in
// [lo,hi], and clears the rows of any end position that has just come into it.
// The subsequences longer than max_subseq_len -- the prefixes and the suffixes,
// which a longer subsequence's parent can only be -- are not in the window at
// all: they keep a row each for the whole fill, because a subsequence that
// contains one of them is itself one of them.
void ECFG_matrix::window_set (int lo, int hi)
{
  if (!windowed())
    return;
  if (hi - lo >= win_groups)
    THROWEXPR ("DP window of end positions [" << lo << ',' << hi << "] is wider than its "
	       << win_groups << " rotating blocks of rows");
  // A cell that the fill never writes -- a state that neither the Inside nor
  // the Outside recursion fills, at a subsequence out of its range -- has to
  // read as -infinity, as it would in a matrix that held every subsequence, so
  // every end position's rows are cleared as it comes into the window.
  for (int end = lo; end <= hi; ++end)
    if ((end < win_lo || end > win_hi) && !pinned (end))
      {
	const int first_row = win_long_rows + (win_pinned + (end % win_groups)) * win_group_rows;
	for (int row = first_row; row < first_row + win_group_rows; ++row)
	  for (int s = 0; s < ecfg.states(); ++s)
	    cell (row, s) = -InfinityLoge;
      }
  win_lo = lo;
  win_hi = hi;
}

void ECFG_matrix::show (ostream& out) const
{
  save_flags (out);
  out << "States:";
  for (int state = 0; state < ecfg.states(); ++state)
    out << ' ' << ecfg.state_info[state].name << '(' << state << ')';
  out << '\n';
  out << "Subseq       State:";
  for (int state = 0; state < ecfg.states(); ++state)
    {
      out.width(11);
      right_align(out);
      out << ecfg.desc (state);
    }
  out << "\n";
  for (int subseq = 0; subseq < env.subseqs(); ++subseq)
    {
      if (!resident (subseq))
	continue;
      out << '#';
      sstring subseq_desc;
      subseq_desc << subseq << " (" << env.subseq[subseq].start << '+' << env.subseq[subseq].len << "): ";
      out.width(18);  // = 5+2+4+1+4+3
      left_align(out);
      out << subseq_desc;
      right_align(out);
      for (int state = 0; state < cell.ysize(); ++state)
	{
	  out << ' ';
	  out.width (10);
	  ShowScore (Nats2Score(cell_at(subseq,state)), out);
	}
      out << " (et)\n";
      show_emit (subseq, out);
    }
  out << " (e) = emit score, (et) = emit score + transition scores\n";
  out << "Final score: " << Nats2Score(final_loglike) << '\n';
  restore_flags (out);
}

void ECFG_matrix::show_progress (const char* algorithm_name, int subseq_idx, bool outside, int done)
{
  bifs_done += env.n_bif (subseq_idx);
  const int total_subseqs = env.subseqs();
  const int subseqs_done = done >= 0 ? done : (outside ? (total_subseqs - subseq_idx) : (subseq_idx + 1));
  if (bifs_done - last_bifs_done > ECFGDP_REPORT_INTERVAL / tree.nodes()
      || subseqs_done == total_subseqs)
    {
      CTAG(5,ECFGDP) << algorithm_name << ": finished " << subseqs_done << " of " << total_subseqs << " subseqs ("
		     << ((int)(1000.*(double)subseqs_done/(double)total_subseqs))/10.
		     << "%) and " << bifs_done << " of " << total_bifs << " bifurcations ("
		     << ((int)(1000.*bifs_done/total_bifs))/10. << "%)\n";
      last_bifs_done = bifs_done;
    }
}

ECFG_emit_loglike_table::ECFG_emit_loglike_table (int subseqs, int states)
  : env (0),
    state_kind (states, (int) By_subseq),
    state_offset (states),
    col_slots (0),
    subseq_slots (states),
    subseqs (subseqs),
    allocated (false)
{
  for (int s = 0; s < states; ++s)
    state_offset[s] = s;
}

void ECFG_emit_loglike_table::init (const ECFG_scores& ecfg, const ECFG_envelope& env, const vector<vector<map<sstring,Loge> > >& state_annot)
{
  clear();
  this->env = &env;
  subseqs = env.subseqs();
  const int states = ecfg.states();
  state_kind = vector<int> (states, (int) Null);
  state_offset = vector<int> (states, -1);
  col_slots = subseq_slots = 0;

  // representative states of the emission signatures seen so far
  vector<int> signature_state;
  for (int s = 0; s < states; ++s)
    {
      const ECFG_state_info& info = ecfg.state_info[s];
      if (info.bifurc || info.emit_size() == 0)
	continue;

      // classify the state
      Kind k = By_subseq;
      if (info.r_emit == 0 && info.r_context == 0)
	k = By_start;
      else if (info.l_emit == 0 && info.l_context == 0)
	k = By_end;
      state_kind[s] = k;

      // look for a state with the same emission signature
      for_const_contents (vector<int>, signature_state, t)
	{
	  const ECFG_state_info& tinfo = ecfg.state_info[*t];
	  if (state_kind[*t] == k
	      && tinfo.matrix == info.matrix
	      && tinfo.l_context == info.l_context && tinfo.l_emit == info.l_emit
	      && tinfo.r_emit == info.r_emit && tinfo.r_context == info.r_context
	      && tinfo.mul == info.mul && tinfo.comp == info.comp
	      && tinfo.gaps_ok == info.gaps_ok && tinfo.wild_gaps == info.wild_gaps
	      && state_annot[*t] == state_annot[s])
	    {
	      state_offset[s] = state_offset[*t];
	      break;
	    }
	}

      // new signature
      if (state_offset[s] < 0)
	{
	  signature_state.push_back (s);
	  if (k == By_subseq)
	    state_offset[s] = subseq_slots++;
	  else
	    state_offset[s] = (col_slots++) * (env.seqlen + 1);
	}
    }

  if (CTAGGING(3,ALLOC))
    CL << "Emission log-likelihoods: " << col_slots << " by column, " << subseq_slots << " by subsequence, "
       << (col_slots + subseq_slots) << " emission signatures for " << states << " states\n";
}

void ECFG_emit_loglike_table::do_alloc()
{
  const size_t col_entries = env ? (size_t) col_slots * (env->seqlen + 1) : 0;
  const size_t subseq_entries = (size_t) subseqs * subseq_slots;
  if (CTAGGING(3,ALLOC))
    CL << "Allocating " << sizeof(Loge) * (col_entries + subseq_entries) << " bytes for emit scores ("
       << col_slots << " by column, " << subseqs << " subseqs * " << subseq_slots << " by subsequence)\n";
  col_ll = vector<Loge> (col_entries, 0.);
  col_filled = vector<char> (col_entries, (char) false);
  subseq_ll = vector<Loge> (subseq_entries, 0.);
  last_subseq_filled = vector<int> (subseq_slots, -1);
  allocated = true;
}

void ECFG_emit_loglike_table::clear()
{
  vector<Loge>().swap (col_ll);
  vector<char>().swap (col_filled);
  vector<Loge>().swap (subseq_ll);
  vector<int>().swap (last_subseq_filled);
  allocated = false;
}

void ECFG_emit_loglike_table::swap (ECFG_emit_loglike_table& table)
{
  std::swap (env, table.env);
  state_kind.swap (table.state_kind);
  state_offset.swap (table.state_offset);
  std::swap (col_slots, table.col_slots);
  std::swap (subseq_slots, table.subseq_slots);
  std::swap (subseqs, table.subseqs);
  std::swap (allocated, table.allocated);
  col_ll.swap (table.col_ll);
  col_filled.swap (table.col_filled);
  subseq_ll.swap (table.subseq_ll);
  last_subseq_filled.swap (table.last_subseq_filled);
}

void ECFG_EM_matrix::use_precomputed (Emit_loglike_matrix& el)
{
  emit_loglike.swap (el);
  el.clear();
  fill_up_flag = false;
}

void ECFG_EM_matrix::show_emit (int subseq, ostream& out) const
{
  out.width(19);
  left_align(out);
  out << "";
  right_align(out);
  for (int state = 0; state < ecfg.states(); ++state)
    {
      const int sz = ecfg.state_info[state].emit_size();
      out << ' ';
      out.width (10);
      if (sz && env.subseq[subseq].len >= sz)
	ShowScore (Nats2Score (emit_loglike (subseq, state)), out);
      else
	out << "";
    }
  out << "  (e)\n";
}

ECFG_EM_matrix::ECFG_EM_matrix (const ECFG_scores& ecfg, Stockholm& stock,
				const Aligned_score_profile& asp, const ECFG_envelope& env,
				bool use_fast_prune, int groups, int block, int reach, int pinned)
  : ECFG_matrix (ecfg, stock, env, groups, pinned, block > 0),
    asp (asp),
    ll_row (ecfg.states()),
    prob_row (ecfg.states()),
    use_fast_prune (use_fast_prune),
    fast_prune (ecfg.matrix_set.chain.size()),
    fill_up_flag (true),
    block (windowed() ? block : 0),
    reach (windowed() ? reach : 0),
    lowest_block (0)

{
  // one checkpoint for every block but the lowest, which needs none
  if (this->block > 0)
    {
      const size_t blocks = (size_t) (env.seqlen / this->block) + 1;
      const size_t words = blocks * (size_t) this->reach * (size_t) win_group_rows * (size_t) ecfg.states();
      if (CTAGGING(3,ALLOC))
	CL << "Allocating " << sizeof(Loge)*words << " bytes for " << blocks << " DP checkpoints of "
	   << this->reach << " end positions, every " << this->block << " end positions\n";
      checkpoint = vector<Loge> (words, -InfinityLoge);
    }

  // debug: switch off fast_prune via logging
  if (CTAGGING(-99,NO_FAST_PRUNE))
    {
      this->use_fast_prune = use_fast_prune = false;
      CL << "Switched off fast_prune\n";
    }

  // create colmat, ll_row, prob_row
  Column_matrix tmp_colmat;
  colmat = vector<Column_matrix> (ecfg.states(), tmp_colmat);

  // allocate colmat, ll_row, prob_row; prepare one Fast_prune for each chain that is used
  if (CTAGGING(-1,ECFG_EM_MATRIX))
    asp.show (CL);
  vector<bool> fast_prune_prepared (fast_prune.size(), false);
  for (int s = 0; s < ecfg.states(); ++s)
    if (ecfg.state_info[s].emit_size())
      {
	const int chain_idx = ecfg.state_info[s].matrix;
	const int chain_states = ecfg.matrix_set.total_states (chain_idx);
	colmat[s].alloc (tree.nodes(),
			 chain_states,
			 false); // don't allocate class labels
	if (use_fast_prune && !fast_prune_prepared[chain_idx])
	  {
	    fast_prune[chain_idx].prepare (tree, lineage_matrix[chain_idx], colmat[s]);
	    fast_prune_prepared[chain_idx] = true;
	  }
	ll_row[s] = vector<Loge> (chain_states);
	prob_row[s] = vector<Prob> (chain_states);
      }

  // initialise feature lookup
  set<sstring> feature = ecfg.gc_feature_set();
  align_annot = vector<const char*> ((int) feature.size(), (const char*) 0);
  state_annot = vector<vector<map<sstring,Loge> > > (ecfg.states(), vector<map<sstring,Loge> > ((int) feature.size()));
  int n_feature = 0;
  for_const_contents (set<sstring>, feature, f)  
    {
      CTAG(1,ECFG_EM_MATRIX) << "State annotations for '#=GC " << *f << "':";
      for (int s = 0; s < ecfg.states(); ++s)
	{
	  const ECFG_state_info& info = ecfg.state_info[s];
	  const ECFG_state_info::ECFG_state_annotation::const_iterator a = info.annot.find (*f);
	  if (a != info.annot.end())
	    {
	      for_const_contents (ECFG_state_info::String_prob_dist, a->second, sp) {
		const Score sc = sp->second.eval_sc (ecfg.pscores);
		state_annot[s][n_feature][sp->first] = Score2Nats (sc);
		CL << " '" << sp->first << "' : " << Score2Prob(sc) << " (" << ecfg.state_info[s].name << ")   ";
	      }
	    }
	}
      CL << '\n';
      Stockholm::Annotation::const_iterator row_annot = stock.gc_annot.find (*f);
      if (row_annot != stock.gc_annot.end())
	{
	  align_annot[n_feature] = (row_annot->second.c_str());
	  CL << "Alignment annotation:\n" << align_annot[n_feature] << '\n';
	}
      ++n_feature;
    }

  // set up emit_loglike (its entries are allocated when they are first filled)
  emit_loglike.init (ecfg, env, state_annot);
}

void ECFG_EM_matrix::show_coords (ostream& out, int subseq_idx, int state_idx) const
{
  const Subseq_coords& subseq = env.subseq[subseq_idx];
  out << "Subsequence #" << subseq_idx
      << " (coords " << subseq.start << "+" << subseq.len
      << "), state #" << state_idx << " (" << ecfg.desc(state_idx) << ")\n";
  ecfg.state_info[state_idx].show (out);
}

void ECFG_EM_matrix::get_partials (int state, Partial_map& with_context, Partial_map& with_wildcards)
{
  const ECFG_state_info& info = ecfg.state_info[state];
  const ECFG_chain& chain = ecfg.matrix_set.chain[info.matrix];
  const int chain_states = ecfg.matrix_set.total_states (info.matrix);
  const int env_subseqs = env.subseqs();

  // get the Column_matrix, and create a dummy Fast_prune object
  Column_matrix& cm = colmat[state];

  Fast_prune fp;
  fp.prepare (tree, lineage_matrix[info.matrix], cm);

  // init the Partial_map's
  with_context.clear();
  with_wildcards.clear();

  const vector<double> empty_partial_vec (env_subseqs * chain_states, (double) 0.);
  vector<Phylogeny::Node> nodes_with_sequence;
  for_rooted_nodes_pre (tree, b)
    {
      const Phylogeny::Node n = (*b).second;
      if (tree.node2row[n] >= 0)
	{
	  nodes_with_sequence.push_back(n);
	  with_context[n] = empty_partial_vec;
	  if (info.has_context())
	    with_wildcards[n] = empty_partial_vec;
	}
    }

  // make a vector of iterators for quick access
  typedef vector<double>::iterator vec_dbl_iter;
  vector<vec_dbl_iter>
    with_context_vec (tree.nodes()),
    with_wildcards_vec (tree.nodes());
  for_const_contents (vector<Phylogeny::Node>, nodes_with_sequence, n)
    {
      with_context_vec[*n] = with_context[*n].begin();
      if (info.has_context())
	with_wildcards_vec[*n] = with_wildcards[*n].begin();
    }

  // loop over subseqs
  for (int subseq_idx = 0; subseq_idx < env.subseqs(); ++subseq_idx)
    {
      const Subseq_coords& subseq = env.subseq[subseq_idx];
      // call initialise() and copy the results into the partials
      // wildcards
      if (info.has_context())
	{
	  info.initialise (ecfg.alphabet, chain.classes, asp, subseq, stock, tree, cm, &fp, true);  // context columns replaced by wildcard symbols

	  for_const_contents (vector<Phylogeny::Node>, nodes_with_sequence, n)
	    {
	      vec_dbl_iter& n_iter = with_wildcards_vec[*n];
	      vec_dbl_iter F_iter = fp.F[*n].begin();
	      for (int s = 0; s < chain_states; ++s)
		*(n_iter++) = *(F_iter++);
	    }
	}

      // context
      info.initialise (ecfg.alphabet, chain.classes, asp, subseq, stock, tree, cm, &fp, false);  // actual context columns used

      for_const_contents (vector<Phylogeny::Node>, nodes_with_sequence, n)
	{
	  vec_dbl_iter& n_iter = with_context_vec[*n];
	  vec_dbl_iter F_iter = fp.F[*n].begin();
	  for (int s = 0; s < chain_states; ++s)
	    *(n_iter++) = *(F_iter++);
	}
    }
}

void ECFG_EM_matrix::get_branch_transition_matrices_and_root_prior (int state, Transition_matrix_map& branch_transmat, vector<Prob>& root_prior)
{
  const ECFG_state_info& info = ecfg.state_info[state];
  const vector<const EM_matrix_base*>& lineage_mx = lineage_matrix[info.matrix];
  const int chain_states = ecfg.matrix_set.total_states (info.matrix);

  branch_transmat.clear();
  for_rooted_branches_pre (tree, b)
    {
      const array2d<Prob> bt = ((EM_matrix_base*) lineage_mx[(*b).second])->create_conditional_substitution_matrix ((*b).length);  // cast away const
      vector<double> bt_vec (chain_states * chain_states);
      for (int i = 0; i < chain_states; ++i)
	for (int j = 0; j < chain_states; ++j)
	  bt_vec[i*chain_states + j] = bt(i,j);
      branch_transmat[(*b).second].swap (bt_vec);
    }
  root_prior = ((EM_matrix_base*) lineage_mx[tree.root])->create_prior();  // cast away const
}

void ECFG_EM_matrix::use_precomputed_phyloemit (Emit_loglike_matrix& phyloemit)
{
  // calls use_precomputed() then iterates over all cells calling calc_annot_emit_ll() & adding to emit_loglike
  use_precomputed (phyloemit);
  Loge annot_emit_ll;
  for (int subseq_idx = 0; subseq_idx < env.subseqs(); ++subseq_idx)
    for_const_contents (vector<int>, inside_fill_states, s)
      {
	Loge& ell = emit_loglike.entry (subseq_idx, *s);
	if (calc_annot_emit_ll (subseq_idx, *s, annot_emit_ll))
	  NatsPMulAcc (ell, annot_emit_ll);
	else
	  ell = -InfinityLoge;
      }
}

void ECFG_EM_matrix::compute_phylo_likelihoods_with_beagle()
{
#if defined(BEAGLE_INCLUDED) && BEAGLE_INCLUDED

  // set up the outputs & inputs
  const int subseqs = env.subseqs();
  Emit_loglike_matrix emit_loglike_matrix (subseqs, ecfg.states());

  Partial_map with_context, with_wildcards;
  Transition_matrix_map branch_transmat;
  vector<Prob> root_prior;

  // dummy variables for the Beagle-esque aspects of the model & algorithm (pattern weights, categories, etc.)
  const int cumulativeScalingIndex = BEAGLE_OP_NONE;
  const int categoryWeightsIndex = 0;
  const int stateFrequencyIndex = 0;

  const vector<double> patternWeights (subseqs, 1.);

  double dummy_rate[1], dummy_weight[1];
  dummy_rate[0] = dummy_weight[0] = 1.;

  double dummy_loglike_sum;

  // Beagle likes the leaf node indices to be lower than the internal node indices, so reorder the tree...
  vector<int> tree2beagle (tree.nodes());
  int beagle_node = 0;
  for (Phylogeny::Node_const_iter n = tree.leaves_begin(); n != tree.leaves_end(); ++n)
    tree2beagle[*n] = beagle_node++;
  for (Phylogeny::Node_const_iter n = tree.internals_begin(); n != tree.internals_end(); ++n)
    tree2beagle[*n] = beagle_node++;

  const int rootIndex = tree2beagle[tree.root];

  // get Beagle resource list
  BeagleResourceList* rList;
  rList = beagleGetResourceList();

  // loop over states
  for (int state = 0; state < ecfg.states(); ++state)
    if (ecfg.state_info[state].total_size() > 0)
      {
	// get partials (i.e. sequences), transition matrices & prior
	CTAG(5,BEAGLE) << "Preparing partials for Beagle\n";
	get_partials (state, with_context, with_wildcards);

	CTAG(5,BEAGLE) << "Preparing transition matrices for Beagle\n";
	get_branch_transition_matrices_and_root_prior (state, branch_transmat, root_prior);

	const int ctmc_states = (int) root_prior.size();

	// create Beagle instance
	CTAG(5,BEAGLE) << "Requesting Beagle instance for nonterminal " << ecfg.state_info[state].name << " (" << ctmc_states << " states)\n";
	BeagleInstanceDetails instDetails;
	int instance = beagleCreateInstance(tree.leaves(),           /**< Number of tip data elements (input) */
					    tree.nodes(),	           /**< Number of partials buffers to create (input) */
					    0,		           /**< Number of compact state representation buffers to create (input) */
					    ctmc_states,             /**< Number of states in the continuous-time Markov chain (input) */
					    subseqs,                 /**< Number of site patterns to be handled by the instance (input) */
					    1,		           /**< Number of rate matrix eigen-decomposition buffers to allocate (input) -- this must be at least 1, even though we don't use eigen-decompositions, because Beagle needs somewhere to put the state frequencies */
					    tree.nodes(),	           /**< Number of rate matrix buffers (input) */
					    1,                       /**< Number of rate categories (input) */
					    0,                       /**< Number of scaling buffers */
					    nullptr,			   /**< List of potential resource on which this instance is allowed (input, NULL implies no restriction */
					    0,			   /**< Length of resourceList list (input) */
					    BEAGLE_FLAG_PROCESSOR_GPU,            	   /**< Bit-flags indicating preferred implementation charactertistics, see BeagleFlags (input) */
					    0,                       /**< Bit-flags indicating required implementation characteristics, see BeagleFlags (input) */
					    &instDetails);
	if (instance < 0)
	  THROWEXPR ("Failed to obtain BEAGLE instance");

	// describe the instance
	int rNumber = instDetails.resourceNumber;
	if (CTAGGING(5,BEAGLE))
	  {
	    sstring beagle_log;
	    beagle_log << "Obtained Beagle instance for resource #" << rNumber;
	    beagle_log << "\n\tName : " << rList->list[rNumber].name;
	    beagle_log << "\n\tDesc : " << rList->list[rNumber].description;
	    beagle_log << "\n\tImpl : " << "GET INFO";
	    beagle_log << "\n\tFlags:";

	    if (instDetails.flags & BEAGLE_FLAG_PROCESSOR_CPU) beagle_log << " PROCESSOR_CPU";
	    if (instDetails.flags & BEAGLE_FLAG_PROCESSOR_GPU) beagle_log << " PROCESSOR_GPU";
	    if (instDetails.flags & BEAGLE_FLAG_PROCESSOR_FPGA) beagle_log << " PROCESSOR_FPGA";
	    if (instDetails.flags & BEAGLE_FLAG_PROCESSOR_CELL) beagle_log << " PROCESSOR_CELL";
	    if (instDetails.flags & BEAGLE_FLAG_PRECISION_DOUBLE) beagle_log << " PRECISION_DOUBLE";
	    if (instDetails.flags & BEAGLE_FLAG_PRECISION_SINGLE) beagle_log << " PRECISION_SINGLE";
	    if (instDetails.flags & BEAGLE_FLAG_COMPUTATION_ASYNCH) beagle_log << " COMPUTATION_ASYNCH";
	    if (instDetails.flags & BEAGLE_FLAG_COMPUTATION_SYNCH)  beagle_log << " COMPUTATION_SYNCH";
	    if (instDetails.flags & BEAGLE_FLAG_EIGEN_REAL)beagle_log << " EIGEN_RAW";
	    if (instDetails.flags & BEAGLE_FLAG_EIGEN_COMPLEX)beagle_log << " EIGEN_COMPLEX";
	    if (instDetails.flags & BEAGLE_FLAG_SCALING_MANUAL)beagle_log << " SCALING_MANUAL";
	    if (instDetails.flags & BEAGLE_FLAG_SCALING_AUTO)beagle_log << " SCALING_AUTO";
	    if (instDetails.flags & BEAGLE_FLAG_SCALING_ALWAYS)beagle_log << " SCALING_ALWAYS";
	    if (instDetails.flags & BEAGLE_FLAG_SCALERS_RAW)beagle_log << " SCALERS_RAW";
	    if (instDetails.flags & BEAGLE_FLAG_SCALERS_LOG)beagle_log << " SCALERS_LOG";
	    if (instDetails.flags & BEAGLE_FLAG_VECTOR_NONE)    beagle_log << " VECTOR_NONE";
	    if (instDetails.flags & BEAGLE_FLAG_VECTOR_SSE)    beagle_log << " VECTOR_SSE";
	    if (instDetails.flags & BEAGLE_FLAG_THREADING_NONE)    beagle_log << " THREADING_NONE";
	    if (instDetails.flags & BEAGLE_FLAG_THREADING_OPENMP)    beagle_log << " THREADING_OPENMP";

	    CL << beagle_log << "\n";
	  }

	// set dummy rate categories
	beagleSetCategoryRates(instance, &dummy_rate[0]);
	beagleSetCategoryWeights(instance, 0, &dummy_weight[0]);

	// set dummy pattern weights
	beagleSetPatternWeights(instance, &patternWeights[0]);

	// allocate space for transitionMatrices
	double* transitionMatrix = (double*) malloc (ctmc_states * ctmc_states * sizeof(double));

	// set transitionMatrices one at a time
	CTAG(5,BEAGLE) << "Sending transition matrices to Beagle instance\n";
	for_rooted_branches_pre (tree, b)
	  {
	    const Phylogeny::Node child = (*b).second;
	    const Transition_matrix_map::const_iterator tmx_iter = branch_transmat.find(child);
	    if (tmx_iter == branch_transmat.end())
	      THROWEXPR("Can't find node " << child);
	    const vector<double>& tmx = tmx_iter->second;
	    beagleSetTransitionMatrix(instance,
				      tree2beagle[child],
				      &tmx[0]);
	  }

	// free space for transitionMatrices
	free (transitionMatrix);

	// set prior for root
	CTAG(5,BEAGLE) << "Sending state frequencies to Beagle instance\n";
	beagleSetStateFrequencies(instance, stateFrequencyIndex, &root_prior[0]);

	// set the sequences for each tip using the partial likelihood arrays with context
	CTAG(5,BEAGLE) << "Sending partials to Beagle instance\n";
	for (Phylogeny::Node_const_iter n = tree.leaves_begin(); n != tree.leaves_end(); ++n)
	  beagleSetTipPartials(instance, tree2beagle[*n], &with_context[*n][0]);

	// create a list of partial likelihood update operations
	// the order is [dest, destScaling, source1, matrix1, source2, matrix2]
	vector<int> ops (BEAGLE_OP_COUNT * tree.internals());
	int k = 0;
	for_rooted_nodes_post (tree, b)
	  {
	    Phylogeny::Node n = (*b).second;
	    if (tree.is_internal(n))
	      {
		Phylogeny::Node_vector kids = tree.children (n, tree.parent[n]);
		if (kids.size() != 2)
		  THROWEXPR ("Beagle can only handle binary trees");
		ops[k] = tree2beagle[n];  // dest
		ops[k+1] = BEAGLE_OP_NONE;  // destinationScaleWrite
		ops[k+2] = BEAGLE_OP_NONE;  // destinationScaleRead
		ops[k+3] = tree2beagle[kids[0]];  // source1
		ops[k+4] = tree2beagle[kids[0]];  // matrix1
		ops[k+5] = tree2beagle[kids[1]];  // source2
		ops[k+6] = tree2beagle[kids[1]];  // matrix2
		k += BEAGLE_OP_COUNT;
	      }
	  }

	// update the partials
	CTAG(5,BEAGLE) << "Scheduling pruning at Beagle instance\n";
	beagleUpdatePartials(instance,          // instance
			     &ops[0],           // operations
			     tree.internals(),  // operationCount
			     BEAGLE_OP_NONE);   // cumulative scaling index

	// calculate the site likelihoods at the root node
	CTAG(5,BEAGLE) << "Scheduling root node calculations at Beagle instance\n";
	beagleCalculateRootLogLikelihoods(instance,                // instance
					  &rootIndex,              // bufferIndices
					  &categoryWeightsIndex,   // weights
					  &stateFrequencyIndex,    // stateFrequencies
					  &cumulativeScalingIndex, // cumulative scaling index
					  1,                       // count
					  &dummy_loglike_sum);     // sum over subseqs

	CTAG(5,BEAGLE) << "Requesting likelihoods from Beagle instance\n";
	vector<double> subseqLogLike (subseqs);
	beagleGetSiteLogLikelihoods(instance,
				    &subseqLogLike[0]);

	// copy subseq log-likelihoods into emit_loglike_matrix
	for (int n = 0; n < subseqs; ++n)
	  emit_loglike_matrix.entry (n, state) = subseqLogLike[n];

	// repeat for with_wildcards; subtract
	if (with_wildcards.size())
	  {
	    // set the sequences for each tip using the partial likelihood arrays with wildcards
	    CTAG(5,BEAGLE) << "Sending partials to Beagle instance (with wildcards)\n";
	    for (Phylogeny::Node_const_iter n = tree.leaves_begin(); n != tree.leaves_end(); ++n)
	      beagleSetTipPartials(instance, tree2beagle[*n], &with_wildcards[*n][0]);

	    // update the partials
	    CTAG(5,BEAGLE) << "Scheduling pruning at Beagle instance (with wildcards)\n";
	    beagleUpdatePartials(instance,          // instance
				 &ops[0],           // operations
				 tree.internals(),  // operationCount
				 BEAGLE_OP_NONE);   // cumulative scaling index

	    // calculate the site likelihoods at the root node
	    CTAG(5,BEAGLE) << "Scheduling root node calculations at Beagle instance (with wildcards)\n";
	    beagleCalculateRootLogLikelihoods(instance,                // instance
					      &rootIndex,              // bufferIndices
					      &categoryWeightsIndex,   // weights
					      &stateFrequencyIndex,    // stateFrequencies
					      &cumulativeScalingIndex, // cumulative scaling index
					      1,                       // count
					      &dummy_loglike_sum);     // sum over subseqs

	    CTAG(5,BEAGLE) << "Requesting likelihoods from Beagle instance (with wildcards)\n";
	    beagleGetSiteLogLikelihoods(instance,
					&subseqLogLike[0]);

	    // subtract subseq log-likelihoods from emit_loglike_matrix
	    for (int n = 0; n < subseqs; ++n)
	      {
		Loge& ell = emit_loglike_matrix.entry (n, state);
		NatsPMulAcc (ell, -subseqLogLike[n]);
	      }
	  }

	// let Beagle clean up
	CTAG(5,BEAGLE) << "Finalizing Beagle instance\n";
	beagleFinalizeInstance(instance);

	CTAG(5,BEAGLE) << "Finalized Beagle instance\n";
      }

  use_precomputed_phyloemit (emit_loglike_matrix);

#else /* BEAGLE_INCLUDED */
  CLOGERR << "An attempt was made to use the Beagle library to compute phylogenetic likelihoods.\nHowever, this program was not compiled with Beagle support.\nTry re-running 'configure' and ensuring that the Beagle library is detected.\n";
#endif /* BEAGLE_INCLUDED */
}

void ECFG_EM_matrix::reconstruct_MAP (Stockholm& stock, const ECFG_cell_score_map& annot, const char* ancrec_tag_cstr, bool annotate_MAP, bool annotate_postprobs, Prob min_reported_postprob)
{
  // #=GR tag
  const sstring ancrec_tag (ancrec_tag_cstr);
  sstring ancrec_tag_pp;
  ancrec_tag_pp << ancrec_tag << '_' << Stockholm_posterior_probability_tag;

  // prepare a list of ancestral nodes to reconstruct, and associated info
  vector<int> nodes_to_build;
  vector<sstring> names_of_nodes_to_build;
  map<int,Alignment_path::Row> row_path;
  map<int,sstring> seq, ppchars;

  // iterate over phylogeny
  for_rooted_nodes_post (tree, b)
    {
      const int node = (*b).second;

      // get node name, for the log
      const sstring node_name = tree.node_specifier (node);

      // which alignment row is this node's, if any? Stockholm_tree has already
      // matched them up, and a row and its node need not spell the name the
      // same way, so go by that rather than by looking the name up here
      const int row_index = tree.node2row[node];

      // get row_path
      if (row_index >= 0)
	row_path[node] = stock.path.row (row_index);
      else
	row_path[node] = vector<bool> (stock.columns(), true);

      // create ancestral reconstruction string
      seq[node] = sstring (stock.columns(), Alignment::gap_char());
      ppchars[node] = sstring (stock.columns(), Alignment::gap_char());

      // flag this node for building
      nodes_to_build.push_back (node);
      names_of_nodes_to_build.push_back (node_name);
    }

  // print log message
  CTAG(7,ANCREC) << "Reconstructing the following nodes: (" << names_of_nodes_to_build << ")\n";

  // container for postprob annotations
  typedef map<Phylogeny::Node,list<sstring> > Postprob_annot_map;
  Postprob_annot_map annot_map;

  // loop over nonterminals in parse tree
  for_const_contents (ECFG_cell_score_map, annot, ecsm_ptr)
    {
      const Subseq_coords& coords = ecsm_ptr->first.first;
      const int ecfg_state = ecsm_ptr->first.second;

      // get state info
      const ECFG_state_info& info = ecfg.state_info[ecfg_state];
      if (info.emit_size())
	{
	  CTAG(6,ANCREC) << "Reconstructing nonterminal " << info.name << " at subsequence (" << coords.start << ".." << coords.end() << ")\n";

	  // get chain
	  const ECFG_chain& chain = ecfg.matrix_set.chain[info.matrix];

	  // call fill_down
	  fill_down (env.find_subseq_idx (coords.start, coords.len), ecfg_state);

	  // loop over nodes we want to reconstruct
	  vector<int> sym_idx;
	  for_const_contents (vector<int>, nodes_to_build, n)
	    {
	      // find max a posteriori chain state at this node (and record postprobs of all states)
	      typedef map<sstring,Prob> Tuple_prob_map;
	      Tuple_prob_map tuple_postprob;

	      int ml_chain_state = -1;
	      Prob ml_chain_state_prob = 0.;
	      const EM_matrix_base& matrix (chain.matrix ? *chain.matrix : *lineage_matrix[info.matrix][*n]);
	      for (int chain_state = 0; chain_state < matrix.m(); ++chain_state)
		{
		  const Prob chain_state_prob = colmat[ecfg_state].node_post_prob (*n, chain_state, tree, matrix);
		  if (ml_chain_state < 0 || chain_state_prob > ml_chain_state_prob)
		    {
		      ml_chain_state = chain_state;
		      ml_chain_state_prob = chain_state_prob;
		    }

		  // accumulate postprob of this emit tuple
		  if (chain_state_prob >= min_reported_postprob)
		    {
		      sstring tuple;
		      bool found_nongap = false;
		      chain.get_symbol_indices (chain_state, sym_idx);
		      for (int emit_pos = 0; emit_pos < info.l_emit + info.r_emit; ++emit_pos)
			{
			  const int col = info.column_index (coords, emit_pos);
			  if (col >= 0 && col < (int) row_path[*n].size() && row_path[*n][col])
			    {
			      const int emit_sym = sym_idx[emit_pos];
			      const char emit_char = ecfg.alphabet.int2char (emit_sym);
			      tuple << emit_char;
			      found_nongap = true;
			    }
			  else
			    tuple << Alignment::gap_char();
			}
		      if (chain.class_labels.size())
			tuple << chain.class_labels[sym_idx.back()];
		      if (found_nongap)
			tuple_postprob[tuple] += chain_state_prob;
		    }
		}

	      // populate ancestral sequence for this node
	      vector<int> rebuilt_cols;
	      vector<sstring> emit_state;
	      vector<char> emit_chars;
	      const int ppdec = (int) (ml_chain_state_prob * 10 + .5);
	      const char ppchar =
		ppdec < 0
		? (char) '0'
		: (ppdec > 9
		   ? (char) '+'
		   : (char) ('0' + ppdec));
	      for (int emit_pos = 0; emit_pos < info.l_emit + info.r_emit; ++emit_pos)
		{
		  const int col = info.column_index (coords, emit_pos);
		  const int pos = emit_pos + info.l_context;
		  if (col >= 0 && col < (int) row_path[*n].size() && row_path[*n][col])
		    {
		      const int emit_sym = (ml_chain_state / info.mul[emit_pos]) % ecfg.alphabet.size();
		      const char emit_char = ecfg.alphabet.int2char (emit_sym);
		      emit_chars.push_back (emit_char);
		      seq[*n][col] = emit_char;
		      ppchars[*n][col] = ppchar;
		    }
		  rebuilt_cols.push_back (col + 1);
		  emit_state.push_back (chain.state[pos]);
		}

	      // add posterior probability info to Stockholm
	      const sstring node_name = tree.node_specifier (*n);
	      if (annotate_postprobs && !tuple_postprob.empty())
		{
		  sstring gs_val;
		  gs_val << "Nonterm " << info.name << " columns (";
		  for (int i = 0; i < (int) rebuilt_cols.size(); ++i)
		    gs_val << (i > 0 ? "," : "") << rebuilt_cols[i];
		  gs_val << ")";
		  for_const_contents (Tuple_prob_map, tuple_postprob, tp)
		    {
		      if (tp->second > 1. + POSTPROB_TOLERANCE)
			CTAG(9,POSTPROB) << "Posterior probability of tuple '" << tp->first
					 << "' at node " << node_name << " is " << tp->second
					 << ", above 1 by " << (tp->second - 1.)
					 << ", which is more than rounding explains; reporting it as 1\n";
		      gs_val << " P(" << tp->first << ")=" << min(1.,tp->second);
		    }
		  gs_val << '\n';
		  annot_map[*n].push_front (gs_val);
		}

	      // print log message
	      CTAG(3,ANCREC) << "Reconstructed sequence " << tree.node_specifier(*n) << " columns (" << rebuilt_cols << ") pseudoterminals (" << emit_state << ") chars (" << emit_chars << ") with post.prob. " << ml_chain_state_prob << '\n';
	    }
	}
    }

  // update Stockholm alignment
  for_const_contents (vector<int>, nodes_to_build, n)
    {
      // get node name
      sstring node_name = tree.node_specifier (*n);

      // if the node has no row, add one, so that the #=GR annot will show up;
      // if it has one, annotate it under the name it carries, which is not
      // always the name the tree gives the node
      if (tree.node2row[*n] < 0)
	{
	  const int new_row_index = stock.add_row (row_path[*n], node_name);
	  stock.update_row_index();
	  tree.node2row[*n] = new_row_index;
	}
      else
	node_name = stock.row_name[tree.node2row[*n]];

      // set #=GS annotations
      if (annotate_postprobs && annot_map.find(*n) != annot_map.end())
	{
	  sstring gs_val = stock.get_gs_annot (node_name, ancrec_tag_pp);
	  for_const_contents (list<sstring>, annot_map[*n], s)
	    gs_val << *s;
	  stock.set_gs_annot (node_name, ancrec_tag_pp, gs_val);
	}

      // set #=GR annotations
      if (annotate_MAP)
	{
	  stock.set_gr_annot (node_name, ancrec_tag, seq[*n]);
	  stock.set_gr_annot (node_name, ancrec_tag_pp, ppchars[*n]);
	}
    }
}

// The Inside fill runs forwards over the end positions and the Outside fill
// backwards, so one of them has to be able to go back. Keeping a checkpoint of
// `reach` consecutive end positions every `block` of them costs
// seqlen*reach/block end positions of storage and a window of block + 2*reach,
// which is smallest when block is about sqrt(seqlen*reach): then the matrix
// costs about 2*sqrt(seqlen*reach) + 2*reach end positions instead of all
// seqlen of them, at the price of filling each end position twice.
void ECFG_EM_matrix::checkpoint_plan (const ECFG_scores& ecfg, const ECFG_envelope& env, bool want,
					  int& groups, int& block, int& reach, int& pinned)
{
  groups = block = reach = pinned = 0;
  if (!want || !env.banded() || env.seqlen <= 0)
    return;
  // How far either side of an end position the recursions read the band: a
  // subsequence's bifurcation partners reach max_subseq_len away, and the
  // emitting states of the grammar a further emit_size().
  int emit = 0;
  for (int s = 0; s < ecfg.states(); ++s)
    emit = max (emit, ecfg.state_info[s].emit_size());
  const int r = min (env.seqlen, env.max_subseq_len + emit);
  const int p = min (env.seqlen, emit + 1);
  int b = (int) (sqrt ((double) env.seqlen * (double) max (r, 1)) + 0.5);
  b = max (b, 1);
  const long long g = (long long) b + 2ll * (long long) r + 1ll;
  // the window, the pinned rows and the checkpoints must cost less than the
  // whole matrix
  const long long windowed_rows = (long long) env.long_subseqs()
    + (g + (long long) p) * (long long) env.max_band_subseqs_per_end()
    + (long long) ((env.seqlen / b) + 1) * (long long) r * (long long) env.max_band_subseqs_per_end();
  if (g > (long long) env.seqlen || windowed_rows >= (long long) env.subseqs())
    return;
  groups = (int) g;
  block = b;
  reach = r;
  pinned = p;
}

ECFG_inside_matrix::ECFG_inside_matrix (const ECFG_scores& ecfg, Stockholm& stock,
					const Aligned_score_profile& asp, const ECFG_envelope& env,
					bool use_fast_prune, int groups, int block, int reach, int pinned)
  : ECFG_EM_matrix (ecfg, stock, asp, env, use_fast_prune, groups, block, reach, pinned),
    state_inside_ll_remembered (false)
{ }

void ECFG_inside_matrix::fill_subseq_states (int subseq_idx)
{
  for_const_contents (vector<int>, inside_fill_states, s)
    fill_sum_state (subseq_idx, *s);
}

void ECFG_inside_matrix::fill()
{
  if (block > 0)
    fill_checkpointed();
  else
    fill_whole();

  // do start transitions
  const int final_subseq_idx = env.subseqs() - 1;
  for_const_contents (vector<int>, inside_fill_states, d)
    NatsPSumAcc (final_loglike, NatsPMul (start_ll[*d], cell_at (final_subseq_idx, *d)));

  // warn if score is negative & infinite
  if (final_loglike <= -InfinityLoge)
    CLOGERR << "Warning: inside algorithm yielded log-likelihood score of -infinity; check your grammar!\n";

  // print matrix to log for debugging
  if (CTAGGING(-1,INSIDE_MATRIX))
    {
      CL << "Inside matrix:\n";
      show(CL);
    }
}

// Fills the matrix one end position at a time, keeping only a window of it and a
// checkpoint every `block` end positions, so that ensure_ends() can give the
// Outside fill any end position back. See doc/memory.md.
//
// Two passes, because the two chains of subsequences longer than max_subseq_len
// pull in opposite directions. A prefix (0,len) is split by the envelope into
// (0,mid) and (mid,len-mid) with len-mid at most max_subseq_len, so it reads
// only end positions in [len-max_subseq_len,len]: the forward pass has them.
// A suffix (start,seqlen-start) is split into (start,mid-start) and
// (mid,seqlen-mid) with mid-start at most max_subseq_len, so it reads the band
// at [start,start+max_subseq_len] -- around its own start, wherever that is --
// and the shorter suffixes above it. That is a backward recursion, so it gets a
// pass of its own, walking the band back the same way the Outside fill will.
// Copies the band rows of one end position between the matrix and a checkpoint.
// The prefixes and the suffixes are not copied: they keep their rows for the
// whole fill.
void ECFG_EM_matrix::checkpoint_save (int b, int end)
{
  if (pinned (end))
    return;  // a pinned end position keeps its rows for the whole fill
  const int slot = end - (block_start (b) - reach);
  Loge* to = &checkpoint[(((size_t) b * reach + slot) * win_group_rows) * ecfg.states()];
  for (int row = 0; row < win_group_rows; ++row)
    for (int st = 0; st < ecfg.states(); ++st)
      *to++ = cell (win_long_rows + (win_pinned + (end % win_groups)) * win_group_rows + row, st);
}

void ECFG_EM_matrix::checkpoint_load (int b, int end)
{
  if (pinned (end))
    return;
  const int slot = end - (block_start (b) - reach);
  const Loge* from = &checkpoint[(((size_t) b * reach + slot) * win_group_rows) * ecfg.states()];
  for (int row = 0; row < win_group_rows; ++row)
    for (int st = 0; st < ecfg.states(); ++st)
      cell (win_long_rows + (win_pinned + (end % win_groups)) * win_group_rows + row, st) = *from++;
}

// Fills the band's rows for the end positions in [lo,hi], in ascending order,
// which is the order the Inside recursion needs: a subsequence's children end no
// later than it does. The prefixes and the suffixes are left alone -- they keep
// their rows, so they are filled once and once only.
void ECFG_EM_matrix::fill_ends (int lo, int hi)
{
  // The forward fill has already been over these cells once, and the emission
  // table is indexed by subsequence, not by window row, so every emission
  // log-likelihood they need is still in it. Emit_loglike_matrix only remembers
  // which of its by-subsequence entries it filled last, though, so without this
  // it would prune all over again -- which on a grammar with pair emissions is
  // most of the run time.
  const bool saved_fill_up_flag = fill_up_flag;
  fill_up_flag = false;

  vector<int> group;
  for (int end = lo; end <= hi; ++end)
    {
      // get_subseqs_ending_at() lists a group in order of ascending start, which
      // is descending length; the Inside recursion needs the shorter ones first,
      // so it reads the group backwards
      env.get_subseqs_ending_at (end, group);
      for (int i = (int) group.size() - 1; i >= 0; --i)
	if (!env.is_long (group[i]))
	  {
	    env.get_bif_in (env.subseq[group[i]], bif_in);
	    fill_subseq_states (group[i]);
	  }
    }

  fill_up_flag = saved_fill_up_flag;
}

// The suffixes, longest last. Each of them reads the band around its own start,
// which is why the band's rows are copied into the spine; the rest of what it
// reads is a shorter suffix, or the band at the very top of the alignment, whose
// rows are pinned.
void ECFG_EM_matrix::fill_suffixes()
{
  const int last = env.seqlen;
  for (int start = last; start >= 0; --start)
    {
      const int idx = env.find_subseq_idx (start, last - start);
      if (idx < 0 || !env.is_long (idx))
	continue;
      env.get_bif_in (env.subseq[idx], bif_in);
      fill_subseq_states (idx);
    }
}

void ECFG_EM_matrix::materialize_block (int b, int hi)
{
  const int lo = max (0, block_start (b) - reach);
  window_set (lo, hi);
  for (int end = lo; end < block_start (b); ++end)
    checkpoint_load (b, end);
  fill_ends (block_start (b), min (block_start (b + 1) - 1, hi));
}

void ECFG_EM_matrix::ensure_ends (int lo, int hi)
{
  if (block <= 0)
    return;
  if (hi > win_hi)
    {
      // The fill has been asked to go back up, which happens once, between the
      // pass that fills the suffixes and the Outside fill. Start again from the
      // block that holds the top of the range.
      lowest_block = block_of (hi);
      win_lo = 0;
      win_hi = -1;
      const int blo = max (0, block_start (lowest_block) - reach);
      window_set (blo, hi);
      for (int end = blo; end < block_start (lowest_block); ++end)
	checkpoint_load (lowest_block, end);
      fill_ends (block_start (lowest_block), hi);
    }
  else if (hi < win_hi)
    win_hi = hi;  // keep the window inside the ring as it walks down
  while (lo < win_lo)
    {
      if (lowest_block <= 0)
	THROWEXPR ("End position " << lo << " is below the first block");
      materialize_block (--lowest_block, win_hi);
    }
}

void ECFG_EM_matrix::fill_checkpointed()
{
  CTAG(4,INSIDE_MATRIX) << "ECFG_inside_matrix::fill: envelope has " << env.subseqs()
			<< " subsequences, held " << win_groups << " end positions at a time with a checkpoint every "
			<< block << ".\n";
  vector<int> group;
  int subseqs_done = 0;
  const int last = env.seqlen;

  // forward pass: the band and the prefixes
  for (int end = 0; end <= last; ++end)
    {
      window_set (max (0, end - reach), end);
      // shortest first: see fill_ends()
      env.get_subseqs_ending_at (end, group);
      for (int i = (int) group.size() - 1; i >= 0; --i)
	if (!(env.is_long (group[i]) && env.subseq[group[i]].end() == last))  // not a suffix
	  {
	    env.get_bif_in (env.subseq[group[i]], bif_in);
	    fill_subseq_states (group[i]);
	    if (!env.is_long (group[i]))
	      spine_save (group[i]);
	  }
      // is this end position part of a checkpoint? (the block above the one
      // that holds the last end position is never recomputed, so it needs none)
      const int next = block_of (end) + 1;
      if (next <= block_of (last) && block_start (next) - reach <= end && end < block_start (next))
	checkpoint_save (next, end);
      for_const_contents (vector<int>, group, ss)
	show_progress ("Inside", *ss, false, ++subseqs_done);
    }
  lowest_block = block_of (last);
  // The ring of rows is wider than the window the forward pass needed, so the
  // end positions just below it are still there: say so, since the backward
  // pass reads them before it needs a block back.
  win_lo = max (0, block_start (lowest_block) - reach);


  fill_suffixes();
}

void ECFG_inside_matrix::fill_whole()
{
  CTAG(4,INSIDE_MATRIX) << "ECFG_inside_matrix::fill: envelope has " << env.subseqs() << " subsequences.\n";
  for (int source_subseq_idx = 0; source_subseq_idx < env.subseqs(); ++source_subseq_idx)
    {
      env.get_bif_in (env.subseq[source_subseq_idx], bif_in);
      fill_subseq_states (source_subseq_idx);
      show_progress ("Inside", source_subseq_idx, false);
    }
}

Loge ECFG_inside_matrix::state_inside_ll (int state, const Subseq_coords& subseq) const
{
  const int idx = env.find_subseq_idx (subseq.start, subseq.len);
  if (idx < 0)
    return -InfinityLoge;
  if (state_inside_ll_remembered)
    {
      const State_inside_ll_map::const_iterator i = remembered_state_inside_ll.find (make_pair (idx, state));
      if (i == remembered_state_inside_ll.end())
	THROWEXPR ("Inside log-likelihood of state #" << state << " at subsequence #" << idx
		   << " (" << subseq.start << '+' << subseq.len << ") was not remembered during the fill");
      return i->second;
    }
  return cell_at (idx, state);
}

void ECFG_inside_matrix::remember_state_inside_ll (int state, int subseq_idx)
{
  remembered_state_inside_ll[make_pair (subseq_idx, state)] = cell_at (subseq_idx, state);
}

// The number of rows a streaming fill needs: a permanent one for each
// subsequence longer than max_subseq_len, and a ring buffer of lookahead()+1
// end positions, each with room for every subsequence of the band that can end
// there. Returns -1 (one row per subsequence) if the fill will not be streamed.
// How many end positions the streaming Outside window rotates between: 0 if the
// matrix is to be held whole, which is also the answer when the window would be
// no smaller than the envelope (no --length, say), so that there is nothing to
// be gained by windowing it.
static int ecfg_outside_window_groups (const ECFG_scores& ecfg, const ECFG_envelope& env, bool stream)
{
  if (!stream || !env.banded())
    return 0;
  int emit = 0;
  for (int s = 0; s < ecfg.states(); ++s)
    emit = max (emit, ecfg.state_info[s].emit_size());
  const int groups = min (env.seqlen, max (env.max_subseq_len, emit)) + 1;
  const long long rows = (long long) env.long_subseqs()
    + (long long) groups * (long long) env.max_band_subseqs_per_end();
  return rows < (long long) env.subseqs() ? groups : 0;
}

ECFG_outside_matrix::ECFG_outside_matrix (ECFG_inside_matrix& inside, ECFG_counts* counts, bool stream)
  : ECFG_matrix (inside.ecfg, inside.stock, inside.env,
		 ecfg_outside_window_groups (inside.ecfg, inside.env, stream)),
    inside (inside),
    counts (counts),
    want_substitution_counts (true),
    stream (windowed()),
    consumer (0)
{
  if (counts)
    lineage_stats = inside.get_lineage_stats(*counts);

  if (stream && CTAGGING(3,ALLOC))
    CL << "Streaming Outside: " << win_long_rows << " rows for the prefixes and suffixes, "
       << win_groups << " end positions of " << win_group_rows << " rows for the band, out of "
       << env.subseqs() << " subsequences\n";
}

vector<vector<Update_statistics*> > ECFG_EM_matrix::get_lineage_stats (ECFG_counts& counts)
{
  vector<vector<Update_statistics*> > lineage_stats (ecfg.matrix_set.chain.size(), vector<Update_statistics*> (tree.nodes()));
  for (int c = 0; c < (int) ecfg.matrix_set.chain.size(); ++c)
    for (int n = 0; n < tree.nodes(); ++n)
      lineage_stats[c][n] = &counts.stats[lineage_chain_index[c][n]];
  return lineage_stats;
}

// How many end positions beyond its own can a subsequence's Outside row be
// read from? The Outside value of a subsequence D is a sum over the
// subsequences that contain D's parent S, which is D widened by the emission of
// the state. The band limits those to ends at most max_subseq_len beyond
// S.start, which is at most max_subseq_len beyond D's own end; the prefixes and
// the suffixes are longer than that, but they are always held.
int ECFG_outside_matrix::lookahead() const
{
  int emit = 0;
  for (int s = 0; s < ecfg.states(); ++s)
    emit = max (emit, ecfg.state_info[s].emit_size());
  return min (env.seqlen, max (env.max_subseq_len, emit));
}

void ECFG_outside_matrix::fill_cell (int dest_subseq_idx, int d, Loge inside_final_ll,
				     vector<Subseq::Bifurc_out_l>& bif_outl, vector<Subseq::Bifurc_out_r>& bif_outr,
				     int& bif_outl_subseq_idx, int& bif_outr_subseq_idx)
{
  const char* aa;
  sstring aa_str;
  bool aa_has_wildcards;
  const Subseq_coords& subseq = env.subseq[dest_subseq_idx];
  Loge ll = -InfinityLoge;

  // get info for dest state
  const ECFG_state_info& info = ecfg.state_info[d];

  // find source subseq, check if it's in envelope
  const int source_subseq_idx = env.find_subseq_idx (subseq.start - info.l_emit, subseq.len + info.emit_size());
  if (source_subseq_idx >= 0)
    {
      // get source subseq
      const Subseq_coords& src_subseq = env.subseq[source_subseq_idx];
      const Subseq_coords& dest_emit_coords (src_subseq);  // create alias to help illuminate confusing coords conventions

      // check source subseq is in minlen/maxlen range for this state; if not, move on to next state
      if (info.out_of_range (dest_emit_coords))
	return;

      // check state info for number of emitted symbols; if source subseq is too short, move on to next state
      if (info.emit_size() > dest_emit_coords.len)
	return;

      // get inside score
      const Loge inside_minus_final_ll = NatsPMul (inside.cell_at (source_subseq_idx, d), -inside_final_ll);

      // do start transitions
      if (source_subseq_idx == env.subseqs() - 1)
	{
	  ll = inside.start_ll[d];
	  if (counts)
	    inside.add_trans_counts (Start, d, Nats2Prob (NatsPMul (ll, inside_minus_final_ll)), *counts);
	}

      // loop over incoming transitions
      const vector<int>& incoming_d = incoming[d];
      const vector<Loge>& incoming_ll_d = incoming_ll[d];
      for (int incoming_idx = 0; incoming_idx < (int) incoming_d.size(); ++incoming_idx)
	{
	  const int s = incoming_d[incoming_idx];
	  // get emit coords for source state, & check these are in envelope
	  // (this is necessary because emission is outside subsequence for outside DP)
	  const ECFG_state_info& src_info = ecfg.state_info[s];
	  const int src_emit_coords_idx = env.find_subseq_idx (src_subseq.start - src_info.l_emit,
							       src_subseq.len + src_info.emit_size());
	  if (src_emit_coords_idx >= 0)
	    {
	      // calculate transition score; add counts
	      const Loge incoming_ll_s_d = NatsPMul (cell_at (source_subseq_idx, s), incoming_ll_d[incoming_idx]);
	      if (counts)
		inside.add_trans_counts (s, d, Nats2Prob (NatsPMul (incoming_ll_s_d, inside_minus_final_ll)), *counts);
	      NatsPSumAcc (ll, incoming_ll_s_d);
	    }
	}

      // loop over incoming bifurcations to left
      // (the bifurcation subseq indices depend only on the source subseq, so they are reused between states)
      if (!left_bifurc[d].empty())
	{
	  if (bif_outl_subseq_idx != source_subseq_idx)
	    {
	      env.get_bif_outl (dest_emit_coords, bif_outl);
	      bif_outl_subseq_idx = source_subseq_idx;
	    }
	  for_const_contents (vector<Subseq::Bifurc_out_l>, bif_outl, b)
	    for_const_contents (vector<int>, left_bifurc[d], s)
	    NatsPSumAcc (ll, NatsPMul (cell_at (b->out, *s), inside.cell_at (b->l, ecfg.state_info[*s].ldest)));
	}

      // loop over incoming bifurcations to right
      if (!right_bifurc[d].empty())
	{
	  if (bif_outr_subseq_idx != source_subseq_idx)
	    {
	      env.get_bif_outr (dest_emit_coords, bif_outr);
	      bif_outr_subseq_idx = source_subseq_idx;
	    }
	  for_const_contents (vector<Subseq::Bifurc_out_r>, bif_outr, b)
	    for_const_contents (vector<int>, right_bifurc[d], s)
	    NatsPSumAcc (ll, NatsPMul (cell_at (b->out, *s), inside.cell_at (b->r, ecfg.state_info[*s].rdest)));
	}

      // add emit score, *after* calculating post_prob
      const Prob post_prob = Nats2Prob (NatsPMul (ll, inside_minus_final_ll));
      NatsPMulAcc (ll, inside.emit_loglike (source_subseq_idx, d));

      // call fill_down to accumulate EM_matrix counts
      if (counts && want_substitution_counts)
	inside.fill_down (source_subseq_idx, d, counts, &lineage_stats, post_prob);

      // accumulate annotation counts
      if (counts)
	for (int a = 0; a < (int) inside.align_annot.size(); ++a)
	  if ((aa = inside.align_annot[a]) != 0)
	    {
	      const ECFG_EM_matrix::String_loglike_dist& sa = inside.state_annot[d][a];
	      if (sa.size() > 0) {
		get_annot_string (info, aa, src_subseq, aa_str, aa_has_wildcards);
		if (aa_has_wildcards) {
		  Loge sa_ll = -InfinityLoge;
		  for_const_contents (ECFG_EM_matrix::String_loglike_dist, sa, sl) {
		    if (wildcard_match (aa_str, sl->first))
		      NatsPSumAcc (sa_ll, sl->second);
		  }
		  for_const_contents (ECFG_EM_matrix::String_loglike_dist, sa, sl) {
		    if (wildcard_match (aa_str, sl->first))
		      counts->state_annot_count[d][a][sl->first] += post_prob * Nats2Prob (NatsPMul (sl->second, -sa_ll));
		  }
		} else
		  counts->state_annot_count[d][a][aa_str] += post_prob;
	      }
	    }

      // count end transitions
      if (counts && subseq.len == 0)
	{
	  const Loge end_ll = inside.end_ll[d];
	  inside.add_trans_counts (d, End, Nats2Prob (NatsPMul3 (ll, end_ll, -inside_final_ll)), *counts);
	}
    }
  // store
  cell_ref (dest_subseq_idx, d) = ll;
}

void ECFG_outside_matrix::fill()
{
  if (stream && env.banded())
    fill_streaming();
  else
    fill_whole();

  // print matrix to log for debugging
  if (CTAGGING(-1,OUTSIDE_MATRIX))
    {
      CL << "Outside matrix:\n";
      show(CL);
    }
}

// The envelope's own order: descending subsequence index, which is descending
// length and, within a length, descending start.
void ECFG_outside_matrix::fill_whole()
{
  const Loge inside_final_ll = inside.final_loglike;
  vector<Subseq::Bifurc_out_l> bif_outl;
  vector<Subseq::Bifurc_out_r> bif_outr;
  int bif_outl_subseq_idx = -1, bif_outr_subseq_idx = -1;  // the source subseqs of bif_outl and bif_outr
  for (int dest_subseq_idx = env.subseqs() - 1; dest_subseq_idx >= 0; --dest_subseq_idx)
    {
      for_const_contents (vector<int>, outside_fill_states, d)
	fill_cell (dest_subseq_idx, *d, inside_final_ll, bif_outl, bif_outr, bif_outl_subseq_idx, bif_outr_subseq_idx);
      if (consumer)
	consumer->subseq_complete (dest_subseq_idx);
      show_progress ("Outside", dest_subseq_idx, true);
    }
  if (consumer)
    consumer->fill_complete();
}

// One end position at a time, from the end of the alignment backwards, and
// within an end position in order of ascending start, which is descending
// length. That visits every subsequence that an Outside cell reads before the
// cell itself, so the values are the same as fill_whole()'s; what it buys is
// that a row can be released once the sweep has passed lookahead() positions
// beyond it, so only a window of the matrix is ever held.
void ECFG_outside_matrix::fill_streaming()
{
  const Loge inside_final_ll = inside.final_loglike;
  vector<Subseq::Bifurc_out_l> bif_outl;
  vector<Subseq::Bifurc_out_r> bif_outr;
  int bif_outl_subseq_idx = -1, bif_outr_subseq_idx = -1;
  const int ahead = lookahead();
  int subseqs_done = 0;
  vector<int> group;
  window_set (env.seqlen, env.seqlen);
  for (int end = env.seqlen; end >= 0; --end)
    {
      env.get_subseqs_ending_at (end, group);
      window_set (end, min (env.seqlen, end + ahead));
      // a checkpointed Inside matrix has to recompute the end positions below
      // this one before they can be read
      inside.ensure_ends (max (0, end - inside.reach), min (env.seqlen, end + inside.reach));
      for_const_contents (vector<int>, group, ss)
	for_const_contents (vector<int>, outside_fill_states, d)
	  fill_cell (*ss, *d, inside_final_ll, bif_outl, bif_outr, bif_outl_subseq_idx, bif_outr_subseq_idx);
      // every row this group's posteriors depend on is still held, so now is
      // the time to compute them
      if (consumer)
	for_const_contents (vector<int>, group, ss)
	  consumer->subseq_complete (*ss);
      for_const_contents (vector<int>, group, ss)
	show_progress ("Outside", *ss, true, ++subseqs_done);
      if (consumer)
	consumer->end_position_complete (end);
    }
  if (consumer)
    consumer->fill_complete();
}

// the checkpointed Inside fill is only any use with a streaming Outside fill,
// which is what walks it back; and it is only correct without counts, because
// the Outside fill accumulates those as it reads the Inside matrix down
static int ecfg_inside_plan (const ECFG_scores& ecfg, const ECFG_envelope& env, bool want, int which)
{
  int plan[4] = { 0, 0, 0, 0 };
  ECFG_EM_matrix::checkpoint_plan (ecfg, env, want, plan[0], plan[1], plan[2], plan[3]);
  return plan[which];
}

ECFG_inside_outside_matrix::ECFG_inside_outside_matrix (const ECFG_scores& ecfg, Stockholm& stock, const Aligned_score_profile& asp, const ECFG_envelope& env, ECFG_counts* counts, bool use_fast_prune, bool stream, bool checkpoint_inside)
  : inside (ecfg, stock, asp, env, use_fast_prune,
	    ecfg_inside_plan (ecfg, env, checkpoint_inside && stream && !counts, 0),
	    ecfg_inside_plan (ecfg, env, checkpoint_inside && stream && !counts, 1),
	    ecfg_inside_plan (ecfg, env, checkpoint_inside && stream && !counts, 2),
	    ecfg_inside_plan (ecfg, env, checkpoint_inside && stream && !counts, 3)),
    outside (inside, counts, stream),
    post_state_ll_remembered (false)
{ }

void ECFG_inside_outside_matrix::fill()
{
  inside.fill();
  outside.fill();
}

Loge ECFG_inside_outside_matrix::post_transition_ll (int src_state, int dest_state, int subseq_idx) const
{
  const Subseq_coords& dest_subseq = inside.env.subseq[subseq_idx];
  Subseq_coords src_subseq = dest_subseq;

  Loge inout_loglike = -InfinityLoge;
  bool coords_ok = false;
  if (src_state == Start)
    {
      if (subseq_idx == inside.env.subseqs() - 1)
	{
	  coords_ok = true;
	  // get inside-outside log-likelihood
	  inout_loglike = inside.cell_at (subseq_idx, dest_state);
	}
    }
  else
    {
      // Find actual emit coords of src_state, and check it's in envelope
      const ECFG_state_info& src_state_info = inside.ecfg.state_info[src_state];
      src_subseq.start -= src_state_info.l_emit;
      src_subseq.len += src_state_info.emit_size();

      if (inside.env.find_subseq_idx (src_subseq.start, src_subseq.len) >= 0)
	{
	  coords_ok = true;
	  // get inside-outside log-likelihood
	  inout_loglike = outside.cell_at (subseq_idx, src_state);
	  if (dest_state != End)
	    NatsPMulAcc (inout_loglike, inside.cell_at (subseq_idx, dest_state));
	}
    }

  return coords_ok
    ? NatsPMul3 (inout_loglike,
		 inside.trans_ll (src_state, dest_state),
		 -inside.final_loglike)
    : -InfinityLoge;
}

// Reads remembered_post_state_ll after a streaming fill, otherwise the matrix
Loge ECFG_inside_outside_matrix::post_state_ll (int dest_state, int subseq_idx) const
{
  if (post_state_ll_remembered)
    {
      const Post_state_ll_map::const_iterator i = remembered_post_state_ll.find (pair<int,int> (subseq_idx, dest_state));
      if (i == remembered_post_state_ll.end())
	THROWEXPR ("Posterior probability of state " << dest_state << " at subsequence #" << subseq_idx
		   << " was not remembered during the streaming Outside fill");
      return i->second;
    }
  return compute_post_state_ll (dest_state, subseq_idx);
}

void ECFG_inside_outside_matrix::remember_post_state_ll (int dest_state, int subseq_idx)
{
  remembered_post_state_ll[pair<int,int> (subseq_idx, dest_state)] = compute_post_state_ll (dest_state, subseq_idx);
}

Loge ECFG_inside_outside_matrix::compute_post_state_ll (int dest_state, int subseq_idx) const
{
  Loge state_ll = -InfinityLoge;

  // sum over transitions
  for_const_contents (vector<int>, inside.incoming[dest_state], s)
    NatsPSumAcc (state_ll, post_transition_ll (*s, dest_state, subseq_idx));

  // A posterior above 1 by more than POSTPROB_TOLERANCE means the Inside and
  // Outside matrices disagree. Report every term of the sum, not only the
  // large ones: the sum can exceed the tolerance while each term is within it.
  if (Nats2Prob(state_ll) > 1. + POSTPROB_TOLERANCE)
    {
      CTAG(9,POSTPROB) << "Posterior probability of state " << dest_state
		       << " over subsequence " << subseq_idx << " is "
		       << Nats2Prob(state_ll) << ", above 1 by more than rounding"
		       << " explains; its incoming transitions are\n";
      for_const_contents (vector<int>, inside.incoming[dest_state], s)
	CTAG(9,POSTPROB) << "  from state " << *s << ": "
			 << Nats2Prob (post_transition_ll (*s, dest_state, subseq_idx))
			 << " (Outside " << Nats2Score (outside.cell_at (subseq_idx, *s))
			 << ", Inside " << Nats2Score (inside.cell_at (subseq_idx, dest_state))
			 << ", transition " << Nats2Score (inside.trans_ll (*s, dest_state))
			 << ", final " << Nats2Score (inside.final_loglike) << ")\n";
    }

  if (subseq_idx == inside.env.subseqs() - 1)
    NatsPSumAcc (state_ll, post_transition_ll (Start, dest_state, subseq_idx));

  // sum over bifurcations
  const Subseq_coords& subseq = inside.env.subseq[subseq_idx];
  Loge bif_ll = -InfinityLoge;

  if (!inside.left_bifurc[dest_state].empty())
    {
      vector<Subseq::Bifurc_out_l> bif_outl;
      inside.env.get_bif_outl (subseq, bif_outl);
      for_const_contents (vector<Subseq::Bifurc_out_l>, bif_outl, b)
	for_const_contents (vector<int>, inside.left_bifurc[dest_state], s)
	NatsPSumAcc (bif_ll, NatsPMul (outside.cell_at (b->out, *s), inside.cell_at (b->l, inside.ecfg.state_info[*s].ldest)));
    }

  if (!inside.right_bifurc[dest_state].empty())
    {
      vector<Subseq::Bifurc_out_r> bif_outr;
      inside.env.get_bif_outr (subseq, bif_outr);
      for_const_contents (vector<Subseq::Bifurc_out_r>, bif_outr, b)
	for_const_contents (vector<int>, inside.right_bifurc[dest_state], s)
	NatsPSumAcc (bif_ll, NatsPMul (outside.cell_at (b->out, *s), inside.cell_at (b->r, inside.ecfg.state_info[*s].rdest)));
    }

  NatsPSumAcc (state_ll, NatsPMul3 (bif_ll, inside.cell_at (subseq_idx, dest_state), -inside.final_loglike));

  // return
  return state_ll;
}

Loge ECFG_inside_outside_matrix::post_transition_ll (int src_state, int dest_state, const Subseq_coords& subseq) const
{
  return post_transition_ll (src_state, dest_state, inside.env.find_subseq_idx (subseq.start, subseq.len));
}

Loge ECFG_inside_outside_matrix::post_state_ll (int dest_state, const Subseq_coords& subseq) const
{
  return post_state_ll (dest_state, inside.env.find_subseq_idx (subseq.start, subseq.len));
}

void ECFG_inside_outside_matrix::annotate (Stockholm& stock, GFF_list& gff_list, const sstring& seqname, const ECFG_cell_score_map& annot, const sstring& logpostprob_tag) const
{
  sstring ppbycol (stock.columns(), ECFG_annotation_wildcard);
  for_const_contents (ECFG_cell_score_map, annot, ss)
    {
      const Subseq_coords& subseq = ss->first.first;
      const int state = ss->first.second;
      const ECFG_state_info& info = inside.ecfg.state_info[state];

      const Loge state_ll = post_state_ll (state, subseq);
      const Prob state_pp = Nats2Prob (state_ll);

      annotate_post_prob (gff_list, seqname, state, subseq);

      const char pp_char = '0' + minmax ((int) (10.*state_pp), 0, 9);
      if (info.emit_size())  // emit state: mark up postprob annotation columns with a postprob summary char (0-9)
	{
	  for (int pos = 0; pos < info.l_emit; ++pos)
	    ppbycol[subseq.start + pos] = pp_char;
	  for (int pos = 0; pos < info.r_emit; ++pos)
	    ppbycol[subseq.end() - info.r_emit + pos] = pp_char;
	}
    }
  stock.set_gc_annot (logpostprob_tag, ppbycol);
}

void ECFG_inside_outside_matrix::annotate_all_post_state_ll (GFF_list& gff_list, const sstring& seqname, const ECFG_cell_score_map& annot, const sstring& annot_tag, double min_postprob) const
{
  for (int subseq_idx = 0; subseq_idx < inside.env.subseqs(); ++subseq_idx)
    {
      const Subseq_coords& subseq = inside.env.subseq[subseq_idx];
      if (subseq.len > 0)
	for_const_contents (vector<int>, inside.inside_fill_states, s)
	  {
	    ECFG_cell_score_map::const_iterator annot_state_iter = annot.find (ECFG_subseq_state (subseq, *s));
	    const bool annot_found = annot_state_iter != annot.end();
	    const Prob pp = Nats2Prob (post_state_ll (*s, subseq_idx));
	    if (pp >= min_postprob || annot_found)
	      {
		map<sstring,sstring> extra;
		if (annot_found)
		  extra[annot_tag] = sstring("1");
		annotate_post_prob (gff_list, seqname, *s, subseq, &extra);
	      }
	  }
    }
}

void ECFG_inside_outside_matrix::annotate_post_prob (GFF_list& gff_list, const sstring& seqname, int state, const Subseq_coords& subseq, const map<sstring,sstring>* extra_annotations) const
{
  const int subseq_idx = inside.env.find_subseq_idx (subseq.start, subseq.len);
  push_post_prob_gff (gff_list, seqname, state, subseq, post_state_ll (state, subseq_idx),
		      inside.state_inside_ll (state, subseq), extra_annotations);
}

void ECFG_inside_outside_matrix::push_post_prob_gff (GFF_list& gff_list, const sstring& seqname, int state, const Subseq_coords& subseq, Loge inout_ll, Loge inside_ll, const map<sstring,sstring>* extra_annotations) const
{
  const Log2 inout_lg = Nats2Bits (inout_ll);
  const Log2 inside_lg = Nats2Bits (inside_ll);

  GFF gff;
  gff.seqname = seqname.size() ? seqname : inside.stock.get_name();
  gff.source = inside.ecfg.name;
  gff.feature = inside.ecfg.state_info[state].name;
  gff.start = subseq.start + 1;
  gff.end = subseq.end();
  gff.score = inout_lg;

  const sstring unique_id = gff_list.create_unique_id();
  gff.set_value (GFF_ID_tag, unique_id.c_str());

  sstring inout_tag, inout_score_str;
  inout_score_str << inout_lg;
  gff.set_value (ECFG_GFF_LogPostProb_tag, inout_score_str.c_str());

  sstring inside_tag, inside_score_str;
  inside_score_str << inside_lg;
  gff.set_value (ECFG_GFF_LogInsideProb_tag, inside_score_str.c_str());

  if (extra_annotations)
    {
      typedef map<sstring,sstring> AnnotMap;
      for_const_contents (AnnotMap, *extra_annotations, tv)
	gff.set_value (tv->first.c_str(), tv->second.c_str());
    }

  gff_list.push_back (gff);
}

void ECFG_inside_outside_matrix::annotate_hidden_classes (Stockholm& stock, const ECFG_cell_score_map& annot)
{
  set<sstring> feature_names;
  for_const_contents (vector<ECFG_chain>, inside.ecfg.matrix_set.chain, chain)
    if (chain->classes > 1)
      feature_names.insert (chain->class_row);

  const int align_cols = stock.columns();
  const sstring default_annot (align_cols, ECFG_annotation_wildcard);
  for_rooted_nodes_post (inside.tree, n)
    {
      const int align_row = inside.tree.node2row[(*n).second];
      if (align_row >= 0)
	{
	  const sstring& row_name = stock.row_name[align_row];
	  for_const_contents (set<sstring>, feature_names, feature_name)
	    stock.gr_annot[row_name][*feature_name] = default_annot;
	}
    }

  for_const_contents (ECFG_cell_score_map, annot, ss)
    {
      const Subseq_coords& subseq = ss->first.first;
      const int state = ss->first.second;
      const ECFG_state_info& info = inside.ecfg.state_info[state];

      if (info.emit_size())
	{
	  const ECFG_chain& chain = inside.ecfg.matrix_set.chain[info.matrix];
	  if (chain.class_labels.size())
	    {
	      const int subseq_idx = inside.env.find_subseq_idx (subseq.start, subseq.len);
	      inside.fill_up (subseq_idx, state);
	      inside.fill_down (subseq_idx, state);

	      Column_matrix& colmat (inside.colmat[state]);
	      const int observed_states = inside.ecfg.matrix_set.observed_states (info.matrix);
	      for_rooted_nodes_post (inside.tree, b)
		{
		  const Phylogeny::Node node = (*b).second;
		  const int align_row = inside.tree.node2row[node];
		  if (align_row >= 0)
		    {
		      // get column indices
		      vector<int> cols;
		      for (int pos = 0; pos < info.l_emit; ++pos)
			cols.push_back (subseq.start + pos);
		      for (int pos = 0; pos < info.r_emit; ++pos)
			cols.push_back (subseq.end() - info.r_emit + pos);
		      // check for gaps
		      int n_gaps = 0;
		      for_const_contents (vector<int>, cols, col)
			if (!stock.path (align_row, *col))
			  ++n_gaps;
		      if (!colmat.gapped[node] && n_gaps < info.emit_size())
			{
			  const sstring& row_name = stock.row_name[align_row];
			  sstring& gr = stock.gr_annot[row_name][chain.class_row];

			  const EM_matrix_base& matrix (chain.matrix ? *chain.matrix : *inside.lineage_matrix[info.matrix][node]);
			  vector<double> class_post_prob (chain.classes, 0.);
			  for (int c = 0; c < chain.classes; ++c)
			    for (int s = c * observed_states; s < (c+1) * observed_states; ++s)
			      class_post_prob[c] += colmat.node_post_prob (node, s, inside.tree, matrix);

			  const int ml_class = max_element (class_post_prob.begin(), class_post_prob.end()) - class_post_prob.begin();
			  const sstring& class_label = chain.class_labels[ml_class];
			  for (int pos = 0; pos < info.emit_size(); ++pos)
			    gr[cols[pos]] = class_label[pos];
			}
		    }
		}
	    }
	}
    }
}

// ---------------------------------------------------------------------------
// Posterior consumers for the streaming Outside algorithm

ECFG_traced_posteriors::ECFG_traced_posteriors (ECFG_inside_outside_matrix& inout, const ECFG_cell_score_map& annot)
  : inout (inout)
{
  for_const_contents (ECFG_cell_score_map, annot, ss)
    {
      const Subseq_coords& subseq = ss->first.first;
      const int subseq_idx = inout.inside.env.find_subseq_idx (subseq.start, subseq.len);
      if (subseq_idx >= 0)
	traced_states[subseq_idx].push_back (ss->first.second);
    }
}

void ECFG_traced_posteriors::subseq_complete (int subseq_idx)
{
  const map<int,vector<int> >::const_iterator i = traced_states.find (subseq_idx);
  if (i != traced_states.end())
    for_const_contents (vector<int>, i->second, s)
      {
	inout.remember_post_state_ll (*s, subseq_idx);
	inout.inside.remember_state_inside_ll (*s, subseq_idx);
      }
}

ECFG_wiggle_accumulator::ECFG_wiggle_accumulator (const ECFG_scores& ecfg, const ECFG_envelope& env,
						  const ECFG_posterior_probability_calculator& pp_calc)
  : ecfg (ecfg), env (env), pp_calc (pp_calc),
    wig_score (ecfg.wiggle.size(), vector<double> (env.seqlen, 0.)),
    flush_above (env.seqlen),
    post_prob (ecfg.states()),
    post_prob_subseq (ecfg.states(), -1)
{
  // the component weights do not depend on the subsequence, so evaluate them once
  for_const_contents (list<ECFG_wiggle_track>, ecfg.wiggle, wig)
    {
      component_weight.push_back (vector<double>());
      for_const_contents (ECFG_wiggle_track::Component_weight_map, wig->component_weight, cw)
	component_weight.back().push_back (Score2Prob (cw->second.eval_sc (ecfg.pscores)));
    }

  // A term of column c comes from a subsequence whose end is at least
  // c - max(l_emit,r_context) + 1 and at most c + l_context + max_subseq_len, so
  // once the fill has passed below c - column_reach no more terms can arrive,
  // and a ring buffer spanning that whole range of ends holds every column that
  // is still open.
  int reach = 1, behind = 0;
  for (int s = 0; s < ecfg.states(); ++s)
    {
      const ECFG_state_info& info = ecfg.state_info[s];
      reach = max (reach, max (info.l_emit, info.r_context));
      behind = max (behind, info.l_context);
    }
  column_reach = reach;
  // One slot per column. Most of them are empty most of the time: a subsequence
  // of the band adds terms only to the columns within max_subseq_len of its own
  // end, which flush_column() adds up as soon as the fill has passed them. The
  // prefixes and the suffixes, of which there are only two per length, can add
  // a term to any column, so the slots have to be there for the whole fill.
  pending = vector<vector<vector<Keyed_term> > > (ecfg.wiggle.size(),
						  vector<vector<Keyed_term> > (max (env.seqlen, 1)));
}

// The body of the whole-matrix pass's innermost loop, for one subsequence, with
// each term keyed by (subsequence index, component) so that flush_column() can
// add the terms up in the order the whole-matrix pass would.
void ECFG_wiggle_accumulator::subseq_complete (int subseq_idx)
{
  const Subseq_coords& ss = env.subseq[subseq_idx];
  int track = 0;
  for_const_contents (list<ECFG_wiggle_track>, ecfg.wiggle, wig)
    {
      vector<double>::const_iterator weight_iter = component_weight[track].begin();
      const long long components = (long long) wig->component_weight.size();
      long long component = 0;
      for_const_contents (ECFG_wiggle_track::Component_weight_map, wig->component_weight, cw)
	{
	  const int nonterm_index = cw->first.first;
	  const int emit_pos = cw->first.second;
	  const double weight = *weight_iter++;
	  const ECFG_state_info& info = ecfg.state_info[nonterm_index];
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
	      if (column >= 0 && column < env.seqlen)
		pending[track][column].push_back
		  (Keyed_term ((long long) subseq_idx * components + component, weight * post_prob[nonterm_index]));
	    }
	  ++component;
	}
      ++track;
    }
}

void ECFG_wiggle_accumulator::end_position_complete (int end)
{
  while (flush_above > 0 && flush_above > end + column_reach)
    flush_column (--flush_above);
}

void ECFG_wiggle_accumulator::fill_complete()
{
  while (flush_above > 0)
    flush_column (--flush_above);
}

void ECFG_wiggle_accumulator::flush_column (int column)
{
  for (int track = 0; track < (int) wig_score.size(); ++track)
    {
      vector<Keyed_term>& terms = pending[track][column];
      sort (terms.begin(), terms.end());
      double& score = wig_score[track][column];
      for_const_contents (vector<Keyed_term>, terms, t)
	score += t->term;
      vector<Keyed_term>().swap (terms);
    }
}

ECFG_postprob_annotator::ECFG_postprob_annotator (const ECFG_inside_outside_matrix& inout, const sstring& seqname,
						  const ECFG_cell_score_map& annot, const sstring& annot_tag, double min_postprob)
  : inout (inout), seqname (seqname), annot_tag (annot_tag), annot (annot), min_postprob (min_postprob)
{ }

void ECFG_postprob_annotator::subseq_complete (int subseq_idx)
{
  const Subseq_coords& subseq = inout.inside.env.subseq[subseq_idx];
  if (subseq.len == 0)
    return;
  const long long states = (long long) inout.inside.inside_fill_states.size();
  long long state_order = 0;
  for_const_contents (vector<int>, inout.inside.inside_fill_states, s)
    {
      const ECFG_cell_score_map::const_iterator annot_state_iter = annot.find (ECFG_subseq_state (subseq, *s));
      const bool annot_found = annot_state_iter != annot.end();
      const Loge ll = inout.compute_post_state_ll (*s, subseq_idx);
      const Prob pp = Nats2Prob (ll);
      if (pp >= min_postprob || annot_found)
	{
	  Keyed_record r;
	  r.key = (long long) subseq_idx * states + state_order;
	  r.subseq_idx = subseq_idx;
	  r.state = *s;
	  r.in_parse = annot_found;
	  r.ll = ll;
	  r.inside_ll = inout.inside.state_inside_ll (*s, subseq);
	  pending.push_back (r);
	}
      ++state_order;
    }
}

void ECFG_postprob_annotator::flush (GFF_list& gff_list)
{
  sort (pending.begin(), pending.end());
  for_const_contents (vector<Keyed_record>, pending, r)
    {
      map<sstring,sstring> extra;
      if (r->in_parse)
	extra[annot_tag] = sstring ("1");
      inout.push_post_prob_gff (gff_list, seqname, r->state, inout.inside.env.subseq[r->subseq_idx],
				r->ll, r->inside_ll, r->in_parse ? &extra : (const map<sstring,sstring>*) 0);
    }
  vector<Keyed_record>().swap (pending);
}

ECFG_CYK_matrix::ECFG_CYK_matrix (const ECFG_scores& ecfg, Stockholm& stock,
				  const Aligned_score_profile& asp, const ECFG_envelope& env, bool use_fast_prune,
				  int groups, int block, int reach, int pinned)
  : ECFG_EM_matrix (ecfg, stock, asp, env, use_fast_prune, groups, block, reach, pinned),  // Fast_prune rescales, so there is no need to guard against underflow on large alignments
    final_state (UndefinedState)
{ }

void ECFG_CYK_matrix::fill_subseq_states (int subseq_idx)
{
  for_const_contents (vector<int>, inside_fill_states, s)
    if (ecfg.state_info[*s].sum_state)
      fill_sum_state (subseq_idx, *s);  // sum state: fill by summing probs (like Inside)
    else
      fill_max_state (subseq_idx, *s);  // not a sum state: fill by taking max's
}

void ECFG_CYK_matrix::fill_whole()
{
  for (int source_subseq_idx = 0; source_subseq_idx < env.subseqs(); ++source_subseq_idx)
    {
      env.get_bif_in (env.subseq[source_subseq_idx], bif_in);
      fill_subseq_states (source_subseq_idx);
      show_progress ("CYK", source_subseq_idx, false);
    }
}

void ECFG_CYK_matrix::fill()
{
  // handle case of no subsequences
  if (env.subseqs() == 0)
	final_state = End;

  // main DP loop
  if (block > 0)
    fill_checkpointed();
  else
    fill_whole();

  // do start transitions
  const int final_subseq_idx = env.subseqs() - 1;
  for_const_contents (vector<int>, inside_fill_states, d)
  {
    const Loge f_ll =  NatsPMul (start_ll[*d], cell_at (final_subseq_idx, *d));
    if (f_ll > final_loglike)
      {
	final_loglike = f_ll;
	final_state = *d;
      }
  }

  // warn if score is negative & infinite
  if (final_loglike <= -InfinityLoge)
    CLOGERR << "Warning: CYK algorithm yielded log-likelihood score of -infinity; check your grammar!\n";

  // print matrix to log for debugging
  if (CTAGGING(-1,CYK_MATRIX))
    {
      CL << "CYK matrix:\n";
      show(CL);
    }
}

ECFG_cell_score_map ECFG_CYK_matrix::traceback()
{
  // sanity check on CYK matrix
  if (final_state == UndefinedState)
    THROWEXPR ("Traceback start co-ords undefined");

  if (final_loglike <= -InfinityLoge)
    THROWEXPR ("Final score is -infinity; traceback likely to break");

  // init traceback vars
  int subseq_idx = env.subseqs() - 1;
  int traceback_state = final_state;
  // The cells of the parse tree still to visit. With the whole matrix in memory
  // the order does not matter and a stack is as good as anything; with a
  // checkpointed matrix the traceback has to take them in order of descending
  // end position, so that it can walk the window down behind it, and the
  // priority queue below does that. A cell's children end no later than it
  // does, so a parent is always reached before its children either way, and the
  // parse tree -- and so everything this function returns or annotates -- is
  // the same.
  priority_queue<pair<int,pair<int,int> > > pending;  // (end, (subseq_idx, state))
  stack<int> subseq_idx_stack;
  stack<int> state_stack;
  ECFG_cell_score_map trace;

  // print log message
  CTAG(4,CYK_TRACEBACK) << "Starting CYK traceback at subseq #" << subseq_idx << ", state #" << traceback_state << "\n";

  // start traceback
  while (true)
  {
    // remember coords for later log message
    const int last_state = traceback_state;
    const int last_subseq_idx = subseq_idx;

    // terminate this branch of the parse tree if we've reached the End state
    if (traceback_state == End)
    {
      if (block > 0)
	{
	  if (pending.empty()) break;
	  subseq_idx = pending.top().second.first;
	  traceback_state = pending.top().second.second;
	  pending.pop();
	}
      else
	{
	  if (state_stack.empty()) break;

	  subseq_idx = subseq_idx_stack.top();
	  traceback_state = state_stack.top();

	  subseq_idx_stack.pop();
	  state_stack.pop();
	}

      continue;
    }

    // make sure a checkpointed matrix holds this cell and everything it reads
    if (block > 0)
      ensure_ends (max (0, env.subseq[subseq_idx].end() - reach),
		   min (env.seqlen, env.subseq[subseq_idx].end() + reach));

    // get subseq & state info
    const Subseq_coords& subseq = env.subseq[subseq_idx];
    const ECFG_state_info& info = ecfg.state_info[traceback_state];

    // print log message
    if (CTAGGING(3,CYK_TRACEBACK))
      CL << "CYK traceback: at subsequence (" << subseq.start << ',' << subseq.end() << ") state " << info.name << '\n';

    // set up traceback score vars
    const Loge traceback_ll = cell_at (subseq_idx, traceback_state);
    Loge test_ll, best_ll = -InfinityLoge;

    // annotate
    trace[ECFG_subseq_state (subseq, traceback_state)] = traceback_ll;

    // check for bifurcation
    if (info.bifurc)
      {
	const int l = info.ldest;
	const int r = info.rdest;
	int best_l_idx = -1, best_r_idx = -1;

	env.get_bif_in (subseq, bif_in);
	for_const_contents (vector<Subseq::Bifurc_in>, bif_in, b)
	  if ((test_ll = NatsPMul (cell_at (b->l, l), cell_at (b->r, r))) > best_ll)
	    {
	      best_l_idx = b->l;
	      best_r_idx = b->r;
	      best_ll = test_ll;
	    }

	if (best_l_idx < 0)
	  THROWEXPR ("ECFG traceback failed: couldn't find bifurcation at subseq #" << subseq_idx << ", state #" << traceback_state);

	if (block > 0)
	  {
	    // take the child that ends later first
	    pending.push (make_pair (env.subseq[best_l_idx].end(), make_pair (best_l_idx, l)));
	    pending.push (make_pair (env.subseq[best_r_idx].end(), make_pair (best_r_idx, r)));
	    traceback_state = End;  // move on to the next cell in the queue
	  }
	else
	  {
	    subseq_idx_stack.push (best_r_idx);
	    subseq_idx = best_l_idx;
	    state_stack.push (r);
	    traceback_state = l;
	  }

      }
    else  // not a bifurcation
      {
	// get the skinny on this cell
	const int dest_subseq_idx = env.find_subseq_idx (subseq.start + info.l_emit, subseq.len - info.emit_size());
	if (dest_subseq_idx >= 0)
	  {
	    // get dest subseq
	    const Subseq_coords& dest = env.subseq[dest_subseq_idx];

	    // retrieve emit score calculated in fill()
	    const Loge emit_ll = emit_loglike (subseq_idx, traceback_state);

	    // do end transitions
	    int next_state = UndefinedState;
	    if (dest.len == 0 && (test_ll = NatsPMul (end_ll[traceback_state], emit_ll)) > best_ll)
	      {
		next_state = End;
		best_ll = test_ll;
	      }

	    // loop over outgoing transitions
	    for_const_contents (vector<int>, outgoing[traceback_state], d)
	      if ((test_ll = NatsPMul3 (cell_at (dest_subseq_idx, *d),
					 trans_ll (traceback_state, *d),
					 emit_ll)) > best_ll)
		  {
		    next_state = *d;
		    best_ll = test_ll;
		  }

	    if (next_state == UndefinedState)
	      THROWEXPR ("ECFG traceback failed: couldn't find dest state at subseq #" << subseq_idx << ", state #" << traceback_state);

	    if (block > 0)
	      {
		// Every successor goes through the queue, this one included, so
		// that the end positions come out in descending order and the
		// window only ever walks down. Following this one in place would
		// take the window below an end position still in the queue, and
		// every such cell would then have to be refilled from its
		// checkpoint a second time.
		if (next_state != End)
		  pending.push (make_pair (env.subseq[dest_subseq_idx].end(), make_pair (dest_subseq_idx, next_state)));
		traceback_state = End;
	      }
	    else
	      {
		traceback_state = next_state;
		subseq_idx = dest_subseq_idx;
	      }
	  }
	else
	  THROWEXPR ("ECFG traceback failed: couldn't find dest subseq at subseq #" << subseq_idx << ", state #" << traceback_state);
      }		// end if (info.bifurc)

    if (!info.sum_state && abs (best_ll - traceback_ll) > ECFG_MIN_TRACEBACK_ERROR_TOLERANCE)
      CLOGERR << "Warning: ECFG traceback log-likelihood at subseq #" << last_subseq_idx << ", state #" << last_state
	      << " is " << best_ll << "; expected " << traceback_ll << "\n";
  }			// end while (1)

  return trace;
}

void ECFG_trainer::do_dp (bool do_outside)
{
  loglike = 0.;
  if (do_outside)
    counts.clear (pseud_init, pseud_mutate, pseud_wait);  // reset counts to pseudocounts
  for (int n = 0; n < (int) stock_db.size(); ++n)
    {
      Stockholm* stock = stock_db[n];

      CTAG(4,ECFG_EM) << "Starting dynamic programming for alignment #" << n+1
		      << " (" << stock->rows() << " rows, " << stock->columns() << " columns)\n";

      const Aligned_score_profile& asp = asp_vec[n];
      ECFG_auto_envelope env (*stock, ecfg, max_subseq_len);
      ECFG_inside_matrix inside (ecfg, *stock, asp, env, use_fast_prune);  // the outside pass prunes again for fill_down, using the same method, so the likelihoods agree
      inside.fill();	// calls fill_up() for each allowed subsequence, state pair

      CTAG(4,ECFG_EM) << "Alignment #" << n+1 << " inside log-likelihood is "
		      << Nats2Bits (inside.final_loglike) << " bits\n";

      if (inside.final_loglike <= -InfinityLoge)
	{
	  CLOGERR << "Skipping zero-probability alignment (this is not good. Check your grammar)\n";
	  continue;
	}
      NatsPMulAcc (loglike, inside.final_loglike);
      if (do_outside)
	{
	  ECFG_outside_matrix outside (inside, &counts);
	  // the chain counts are also what a parametric grammar's parameters are
	  // estimated from, so fill_down is needed whenever either is updated
	  outside.want_substitution_counts = ecfg.update_rates || ecfg.has_parametric_functions();
	  outside.fill();	// calls fill_up() and fill_down()
	}
    }

  // warn if not all matrices filled down (e.g., short alignment)
  if (do_outside && (ecfg.update_rates || ecfg.has_parametric_functions()))
    for (int i = 0; i < (int) counts.stats.size(); ++i)
      if (ecfg.matrix_set.chain[i].matrix && !counts.filled_down[i])
	CLOGERR << "Warning: insufficient data to optimize rate matrix #" << i+1 << "\n";
}

void ECFG_trainer::iterate_quick_EM (int forgive)
{
  // bail if nothing to update
  const bool ecfg_parametric = ecfg.has_parametric_functions();
  if (!ecfg.update_rates && !ecfg.update_rules && !ecfg_parametric)
    {
      CLOGERR << "Warning: tried to run EM without updating rates, rules _or_ params. This has no effect";
      return;
    }

  // if no parameter pseudocounts have been specified, borrow the global ones for chains.
  // this prevents some unpleasant side-effects of training without priors
  // (basically, rates can become huge, diagonalization can fail, log-likelihoods can even go positive...)
  // IH, 2/19/2007
  if (ecfg_parametric && ecfg.pcounts.groups() == 0)
    {
      CLOGERR << "Warning: no pseudocounts for grammar parameters. Using chain pseudocounts.\n";
      ecfg.pcounts = PCounts (ecfg.pscores);
      for (int g = 0; g < ecfg.pscores.groups(); ++g)
	{
	  const int s = ecfg.pscores.group_size(g);
	  if (s == 1)
	    {
	      ecfg.pcounts[PVar(g,0)] = pseud_mutate;
	      ecfg.pcounts.wait[g] = pseud_wait;
	    }
	  else
	    for (int v = 0; v < s; ++v)
	      ecfg.pcounts[PVar(g,v)] = pseud_init;
	}
    }

  // set up EM vars
  ECFG_matrix_set matrix_set = (ECFG_matrix_set &)ecfg.matrix_set;	// cast away const
  best_loglike = 0;
  int dec = 0;

  // the parameters for an ECFG_scores are currently split between several places...
  // ...this is clearly terrible design, and should be intelligently updated
  // (probably in a generic EM algorithm)
  Concrete_sparse_transition_scores
    best_transmat (ecfg.states(), -InfinityScore),
    old_transmat (ecfg.states(), -InfinityScore);  // the ECFG's transition matrix (null rule probabilities)
  vector <EM_matrix_params> best_params, old_params;  // the initial distributions & rate matrices for the Markov chains
  PScores best_pscores, old_pscores;  // the parameter values, for ECFGs in which the transitions/chains are parametric

  int iters_done = 0;
  for (int iter = 0; ; ++iter)
  {
    // check for max iterations
    if (em_max_iter >= 0 && iter >= em_max_iter)
    {
      CTAG(7,ECFG_EM ECFG_EM_PROGRESS) << "EM hit " << em_max_iter << " iterations; stopping\n";
      break;
    }

    // save old scores
    old_transmat.assign_transition_matrix (ecfg);
    old_params.clear();
    for_contents (vector<ECFG_chain>, ecfg.matrix_set.chain, em_mat)
      if (em_mat->matrix)
	old_params.push_back ((EM_matrix_params&) *em_mat->matrix);
    old_pscores = ecfg.pscores;

    // get new counts
    do_dp (true);

    // write grammar with counts to training log
    if (training_log)
      {
	ECFG_scores ecfg_copy (ecfg);
	sstring iter_str, loglike_str, best_loglike_str;
	iter_str << EG_EM_UPDATE << " " << iter;
	loglike_str << EG_EM_BITS << " " << -Nats2Bits(loglike);
	best_loglike_str << EG_EM_BEST_BITS << " " << -Nats2Bits(loglike);
	ecfg_copy.meta.insert(ecfg_copy.meta.begin(),SExpr(best_loglike_str.begin(),best_loglike_str.end()));
	ecfg_copy.meta.insert(ecfg_copy.meta.begin(),SExpr(loglike_str.begin(),loglike_str.end()));
	ecfg_copy.meta.insert(ecfg_copy.meta.begin(),SExpr(iter_str.begin(),iter_str.end()));
	ECFG_builder::ecfg2stream (*training_log, ecfg_copy.alphabet, ecfg_copy, iter>0 ? &counts : 0);
	training_log->flush();
      }

    // update ECFG
    counts.update_ecfg (ecfg);
    ++iters_done;

    if (CTAGGING(5,ECFG_EM ECFG_COUNTS))
      counts.show (ecfg, CL);

    // dump ECFG to logfile if appropriate
    if (CTAGGING(1,ECFG_EM ECFG_EM_SEXPR))
      {
	CL << "Grammar after EM iteration #" << iter+1 << ":\n";
	ECFG_builder::ecfg2stream (CL, ecfg.alphabet, ecfg);
      }

    // check for increase in log-likelihood
    const Loge prev_best = best_loglike;
    if (iter == 0 || loglike > best_loglike)
    {
      best_loglike = loglike;
      best_transmat = old_transmat;
      best_params = old_params;
      best_pscores = old_pscores;

      save_grammar();
    }

    // print log message
    CTAG(6,ECFG_EM ECFG_EM_PROGRESS) << "EM iteration #" << iter+1
				     << ": log-likelihood = " << Nats2Bits(loglike) << " bits\n";

    // check for decrease in log-likelihood
    if (iter > 0)
    {
      const double inc = (loglike - prev_best) / (abs(prev_best) < TINY ? 1. : abs(prev_best));  // IH, 4/20/2005
      CTAG(3,ECFG_EM ECFG_EM_PROGRESS) << "(previous best = " << Nats2Bits(prev_best)
				       << " bits; fractional improvement = " << inc << ")\n";
      if (inc < em_min_inc)
      {
        if (loglike < prev_best)
          CTAG(7,ECFG_EM ECFG_EM_PROGRESS) << "Warning: log-likelihood dropped from " << Nats2Bits(prev_best)
					   << " to " << Nats2Bits(loglike) << " bits during EM\n";
        if (++dec > forgive)
        {
          CTAG(7,ECFG_EM ECFG_EM_PROGRESS) << "Failed EM improvement threshold for the " << dec << "th time; stopping\n";
          break;
        }
      }
      else
        dec = 0;
    }	// end if (iter > 0)
  }	// end for (int iter = 0; ; ++iter)

  // The best log-likelihood is only updated the round *after* the parameters
  // that scored it were calculated, so the last maximisation step's parameters
  // have not been scored when the loop ends, however it ended. Score them, so
  // that the grammar left in ecfg is one whose log-likelihood is known: EM's
  // monotonicity guarantee does not cover this step, since pseudocounts and
  // the clamping of negative expected counts can both lower the likelihood.
  //
  // With em_max_iter == 0 no maximisation step ran, so there is nothing to
  // score and the grammar is returned as it came in.
  if (iters_done > 0)
    {
      CTAG(6,ECFG_EM ECFG_EM_PROGRESS) << "Checking post-iteration log-likelihood\n";
      do_dp (false);
      CTAG(6,ECFG_EM ECFG_EM_PROGRESS) << "Post-iteration log-likelihood = " << Nats2Bits(loglike) << " bits\n";
      // if log-likelihood hasn't improved (and we did at least one EM iteration), restore the best parameters
      if (em_max_iter != 0 && loglike < best_loglike)
	{
	  ecfg.assign_transition_matrix (best_transmat);
	  for (int i = 0, j = 0; i < (int) ecfg.matrix_set.chain.size(); ++i)
	    if (ecfg.matrix_set.chain[i].matrix)
	      {
		ecfg.matrix_set.chain[i].matrix->assign_matrix_params (best_params[j++]);
		ecfg.matrix_set.chain[i].matrix->update();
	      }
	  ecfg.pscores = best_pscores;

	  save_grammar();  // hook to save intermediate grammar to file
	}
      else  // log-likelihood did improve (or we didn't do any EM iterations, so have nothing to improve on)
	best_loglike = loglike;
    }

  // and return
  CTAG(6,ECFG_EM) << "Best log-likelihood: " << Nats2Bits(best_loglike) << "\n";
}
