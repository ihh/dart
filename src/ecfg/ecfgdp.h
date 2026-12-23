#ifndef ECFGDP_INCLUDED
#define ECFGDP_INCLUDED

#include "ecfg/ecfg.h"
#include "ecfg/ecfgenv.h"
#include "ecfg/fastprune.h"

// Stockholm #=GR tag for ancestral sequence reconstructions:
// maximum a posteriori (MAP) residue states for each sequence,
// conditional on MAP Cocke-Younger-Kasami (CYK) parse tree.
#define CYK_MAP_reconstruction_tag "ancrec_CYK_MAP"

// min postprob for ancrec reporting
#define DEFAULT_MIN_ANCREC_POSTPROB 0.01

// A posterior probability is a sum of exponentiated log-messages, so it lands
// a few ulps either side of its true value and one that should be exactly 1
// can come out just above it. Reported probabilities are clamped to 1, and an
// excess beyond this tolerance is logged under the POSTPROB tag: it is more
// than rounding, and means the Inside and Outside matrices disagree. The
// largest excess over the test corpus is 5e-13, on the 602-sequence alignment
// of python/XGram/data/rf00001.stk under `rev`; a four-taxon tree is within
// two ulps.
#define POSTPROB_TOLERANCE 1e-6

// Emission log-likelihoods of the states of an ECFG, for the subsequences of an envelope.
// The emission of a state that emits only on the left, with no context on the right,
// depends only on the start of the subsequence; one that emits only on the right, with no
// context on the left, depends only on its end. These are stored once per column.
// Others (such as base pairs) are stored per subsequence, and null & bifurcation states not at all.
// States with the same emission signature (chain, emitted & context columns, gap handling and
// annotation) share their entries.
// Entries that have not been filled are zero.
class ECFG_emit_loglike_table
{
public:
  enum Kind { Null = 0, By_start = 1, By_end = 2, By_subseq = 3 };

  // constructors
  ECFG_emit_loglike_table() : env (0), col_slots (0), subseq_slots (0), subseqs (0), allocated (false) { }
  ECFG_emit_loglike_table (int subseqs, int states);  // an entry for each (subseq,state) pair, with no sharing between states

  // initialiser: classifies the states and decides which share entries, but does not allocate the entries (see alloc())
  void init (const ECFG_scores& ecfg, const ECFG_envelope& env, const vector<vector<map<sstring,Loge> > >& state_annot);

  // allocate (and zero) the entries, if this has not been done yet
  inline void alloc() { if (!allocated) do_alloc(); }
  // free the entries
  void clear();
  void swap (ECFG_emit_loglike_table& table);

  // accessors
  inline Kind kind (int state) const { return (Kind) state_kind[state]; }
  inline Loge operator() (int subseq_idx, int state) const
  {
    switch (state_kind[state])
      {
      case By_start: return col_ll[state_offset[state] + env->subseq[subseq_idx].start];
      case By_end: return col_ll[state_offset[state] + env->subseq[subseq_idx].end()];
      case By_subseq: return subseq_ll[(size_t) subseq_idx * subseq_slots + state_offset[state]];
      default: break;
      }
    return 0.;
  }

  // entry to write, for a state that is not a null state (allocates the entries if necessary)
  inline Loge& entry (int subseq_idx, int state)
  {
    alloc();
    switch (state_kind[state])
      {
      case By_start: return col_ll[state_offset[state] + env->subseq[subseq_idx].start];
      case By_end: return col_ll[state_offset[state] + env->subseq[subseq_idx].end()];
      default: break;
      }
    return subseq_ll[(size_t) subseq_idx * subseq_slots + state_offset[state]];
  }

  // entry that must be filled before the emission of (subseq,state) can be read,
  // or null if the state does not emit, or the entry has already been filled
  // (by this or another state with the same emission signature).
  // It is then marked as filled: the caller must fill it.
  inline Loge* entry_to_fill (int subseq_idx, int state)
  {
    alloc();
    switch (state_kind[state])
      {
      case By_start:
      case By_end:
	{
	  const Subseq_coords& subseq = env->subseq[subseq_idx];
	  const int idx = state_offset[state] + (state_kind[state] == By_start ? subseq.start : subseq.end());
	  if (col_filled[idx])
	    return 0;
	  col_filled[idx] = true;
	  return &col_ll[idx];
	}
      case By_subseq:
	{
	  // states that share an entry are filled one after another for each subseq during DP,
	  // so it is enough to remember the last subseq filled
	  const int slot = state_offset[state];
	  if (last_subseq_filled[slot] == subseq_idx)
	    return 0;
	  last_subseq_filled[slot] = subseq_idx;
	  return &subseq_ll[(size_t) subseq_idx * subseq_slots + slot];
	}
      default:
	break;
      }
    return 0;
  }

private:
  const ECFG_envelope* env;
  vector<int> state_kind;  // state_kind[state] is the Kind of the state
  vector<int> state_offset;  // state_offset[state] is the offset of the state's column in col_ll (By_start, By_end) or its slot in subseq_ll (By_subseq)
  int col_slots, subseq_slots, subseqs;  // number of columns of col_ll per position (seqlen+1 positions each), number of slots per subseq in subseq_ll, number of subseqs
  bool allocated;
  vector<Loge> col_ll;  // col_ll[offset + position]
  vector<char> col_filled;  // col_filled[offset + position] is true if col_ll[offset + position] has been filled
  vector<Loge> subseq_ll;  // subseq_ll[subseq_idx * subseq_slots + slot]
  vector<int> last_subseq_filled;  // last_subseq_filled[slot] is the subseq whose entry was filled last for slot
  void do_alloc();
};

// DP matrix base class
// Cell scores are stored in this class, but intermediate emission log-likelihoods (as e.g. computed by libHMSBeagle) are stored in a subclass
struct ECFG_matrix : ECFG_enum, Stream_saver
{
  // data
  const ECFG_scores& ecfg;
  const ECFG_envelope& env;
  Stockholm& stock;
  Stockholm_tree tree;
  array2d<Loge> cell;   // cell(row,state); row_of() gives the row of a subsequence
  Loge final_loglike;
  double bifs_done, last_bifs_done, total_bifs;  // progress tracking

  // Row residency. A matrix that holds every subsequence has win_groups == 0,
  // and then a subsequence's row is its own index. A matrix that holds only a
  // window of them (see doc/memory.md) puts the subsequences longer than
  // max_subseq_len -- the prefixes and the suffixes, which any longer
  // subsequence's parent can be -- in the first win_long_rows rows, where they
  // stay for the whole fill, and gives each end position in [win_lo,win_hi] a
  // block of win_group_rows rows, win_groups of which rotate. Since the window
  // is never wider than win_groups end positions, no two resident end positions
  // share a block.
  // win_pinned end positions at the top of the alignment keep their rows for the
  // whole fill as well: the suffixes read them whatever their own start is.
  int win_groups, win_group_rows, win_long_rows, win_pinned, win_lo, win_hi;
  inline bool windowed() const { return win_groups > 0; }
  inline int row_of (int subseq_idx) const
  {
    if (win_groups == 0)
      return subseq_idx;
    if (env.is_long (subseq_idx))
      return env.long_row (subseq_idx);
    const Subseq_coords& ss = env.subseq[subseq_idx];
    const int end = ss.start + ss.len;
    if (end > env.seqlen - win_pinned)
      return win_long_rows + (env.seqlen - end) * win_group_rows + env.band_index (subseq_idx);
    if (end < win_lo || end > win_hi)
      return -1;
    return win_long_rows + (win_pinned + (end % win_groups)) * win_group_rows + env.band_index (subseq_idx);
  }
  inline bool pinned (int end) const { return end > env.seqlen - win_pinned; }
  inline bool resident (int subseq_idx) const { return row_of (subseq_idx) >= 0; }

  // The spine: a copy of the band's rows, kept for the whole fill, at the few
  // states that the subsequences longer than max_subseq_len read wherever they
  // are. A suffix (start,seqlen-start) is split by the envelope into
  // (start,mid-start) and (mid,seqlen-mid), so it, and the Outside cell of
  // anything above it, reads the band around its own start, whatever that is;
  // and the states it reads there are the left-hand children of the grammar's
  // bifurcations, of which there are only a handful. spine_state[state] is the
  // state's place in the copy, or -1 if it is not copied.
  int spine_states;
  vector<int> spine_state;
  vector<Loge> spine;  // spine[subseq_idx * spine_states + spine_state[state]]
  inline Loge spine_cell (int subseq_idx, int state) const
  {
    return spine[(size_t) subseq_idx * (size_t) spine_states + (size_t) spine_state[state]];
  }
  void spine_save (int subseq_idx);  // copies a band row into the spine

  // Cell accessors that go through row_of(). Reading a subsequence that the
  // matrix does not hold is a bug in the fill order, so it throws rather than
  // returning a wrong answer quietly.
  inline Loge cell_at (int subseq_idx, int state) const
  {
    const int row = row_of (subseq_idx);
    if (row >= 0)
      return cell (row, state);
    if (spine_states > 0 && spine_state[state] >= 0)
      return spine_cell (subseq_idx, state);
    THROWEXPR ("DP matrix no longer holds subsequence #" << subseq_idx
	       << " (" << env.subseq[subseq_idx].start << '+' << env.subseq[subseq_idx].len << ')');
  }
  inline Loge& cell_ref (int subseq_idx, int state) { return cell (row_of (subseq_idx), state); }

  // Declares which end positions the window holds, and clears the rows of the
  // ones that have just come into it.
  void window_set (int lo, int hi);

  // ECFG summary data
  vector<int> emit_states, nonemit_states, inside_fill_states, outside_fill_states;
  vector<vector<int> > incoming, outgoing, left_bifurc, right_bifurc;
  vector<vector<Loge> > incoming_ll, outgoing_ll;
  vector<Loge> start_ll, end_ll;

  // data for hybrid chains
  vector<vector<int> > lineage_chain_index;  // lineage_chain_index[chain][node] is a vector tracking assignments of branches to component chain indices for chain #n
  vector<vector<const EM_matrix_base*> > lineage_matrix;  // lineage_matrix[n] is a vector tracking assignments of branches to EM_matrix_base* pointers for chain #n

  // constructor. `groups` is the number of end positions the window rotates
  // between: 0, the default, holds every subsequence and needs no window.
  ECFG_matrix (const ECFG_scores& ecfg, Stockholm& stock, const ECFG_envelope& env, int groups = 0, int pinned = 0, bool spine = false);
  // virtual destructor, to keep gcc happy
  virtual ~ECFG_matrix() { }

  // ECFG_subseq_score_calculator method
  Loge state_ll (int state, const Subseq_coords& subseq) const;

  // transition log-likelihood
  inline Loge trans_ll (int src_state, int dest_state) const;

  // helpers for calculating annotation log-likelihoods
  static inline bool wildcard_match (const sstring& a, const sstring& b);
  static inline void get_annot_string (const ECFG_state_info& info, const char* aa, const Subseq_coords& subseq, sstring& aa_str, bool& has_wildcards);

  // show methods
  void show (ostream& out) const;
  virtual void show_emit (int subseq, ostream& out) const { }
  void show_progress (const char* algorithm_name, int subseq_idx, bool outside, int done = -1);
};

// DP matrix with EM-related data
// This class contains the emit log-likelihood table that could be optimized using libHMSBeagle
struct ECFG_EM_matrix : ECFG_matrix
{
  // alignment info
  const Aligned_score_profile& asp;
  vector<const char*> align_annot;   // accessed as align_annot[featureIndex]
  typedef map<sstring,Loge> String_loglike_dist;
  vector<vector<String_loglike_dist> > state_annot;  // accessed as state_annot[stateIndex][featureIndex][columnAnnotationString]

  // emit log-likelihoods for each (subseq,state) pair.
  // filling this data structure is expensive, but the structure can be re-used between CYK, Inside & Outside algorithms.
  // in theory the algorithm to fill the structure can be parallelized....
  // Filling this table could be optimized using libHMSBeagle (NB there is additional code involved too, due to probabilistic annotation tracks and context-dependent emissions)
  typedef ECFG_emit_loglike_table Emit_loglike_matrix;
  Emit_loglike_matrix emit_loglike;  // accessed as emit_loglike(subseq_idx,state)
  void use_precomputed (Emit_loglike_matrix& emit_loglike);  // takes emit_loglike (leaving it empty), clears fill_up_flag

  // workspace
  vector<Column_matrix> colmat;   // colmat[nonterm] = scratch Column_matrix, indexed by nonterm
  vector<vector<Loge> > ll_row;  // ll_row[nonterm][state] = scratch log-likelihood vector for unattached rows, indexed by nonterm & chain state
  vector<vector<Prob> > prob_row;  // prob_row[nonterm][state] = scratch probability vector for unattached rows, indexed by nonterm & chain state
  void clear_unattached_row_scratch (int state_idx)  // reset ll_row[state_idx] and prob_row[state_idx] to probability zero
  {
    fill (ll_row[state_idx].begin(), ll_row[state_idx].end(), -InfinityLoge);
    fill (prob_row[state_idx].begin(), prob_row[state_idx].end(), 0.);
  }
  bool use_fast_prune;  // set this to do pruning in probability space (with rescaling), rather than in log space
  vector<Fast_prune> fast_prune;  // probability-space pruning, indexed by chain (states that share a chain share one); only used if use_fast_prune is TRUE
  bool fill_up_flag;  // clear this flag if emit_loglike() is precomputed
  vector<Subseq::Bifurc_in> bif_in;  // scratch, used to store bifurcation list returned by envelope during DP

  // constructor
  // Checkpointing (Grice, Hughey & Speck's idea, adapted to the band; see
  // doc/memory.md). The Inside and CYK recursions at end position e read only
  // the end positions in [e-max_subseq_len,e], so a run of max_subseq_len
  // consecutive end positions is enough to restart either of them. With
  // checkpoints that far apart every `block` end positions, the forward fill can
  // throw away all but a window of the matrix, and whatever reads the matrix
  // backwards afterwards -- the Outside fill, or the CYK traceback -- can have
  // any end position back by recomputing the block it is in.
  int block;                 // end positions between checkpoints, 0 if not checkpointing
  int reach;                 // end positions a checkpoint holds; how far either side of an
                             // end position the backward pass reads the matrix
  int lowest_block;          // the lowest block that has been recomputed into the window
  vector<Loge> checkpoint;   // checkpoint[((b*reach + i)*win_group_rows + j)*states() + s]

  // Works out how far either side of an end position the backward pass reads
  // this matrix, how many end positions to put between checkpoints, how many the
  // window therefore has to hold, and how many to pin at the top of the
  // alignment; `block` and `groups` come back as 0 if checkpointing is not worth
  // it, or not possible.
  static void checkpoint_plan (const ECFG_scores& ecfg, const ECFG_envelope& env, bool want,
			       int& groups, int& block, int& reach, int& pinned);

  // Makes sure the window holds every end position in [lo,hi], recomputing
  // blocks from their checkpoints if it has to.
  void ensure_ends (int lo, int hi);

  // fills one subsequence's cells: Inside sums, CYK maximizes
  virtual void fill_subseq_states (int subseq_idx) { THROWEXPR ("fill_subseq_states not implemented"); }

  // fills the matrix a window at a time, keeping checkpoints
  void fill_checkpointed();
  // fills the subsequences longer than max_subseq_len whose end is the end of
  // the alignment, longest last
  void fill_suffixes();
  // fills the band's rows for the end positions in [lo,hi], which must already be
  // in the window, and whose own reads must be in it too
  void fill_ends (int lo, int hi);
  // recomputes block b from its checkpoint, keeping the end positions up to hi
  void materialize_block (int b, int hi);
  // copies one end position's band rows to and from checkpoint b
  void checkpoint_save (int b, int end);
  void checkpoint_load (int b, int end);
  // the lowest end position of block b, and the block an end position is in
  inline int block_start (int b) const { return b * block; }
  inline int block_of (int end) const { return end / block; }

  ECFG_EM_matrix (const ECFG_scores& ecfg, Stockholm& stock, const Aligned_score_profile& asp, const ECFG_envelope& env, bool use_fast_prune = false, int groups = 0, int block = 0, int reach = 0, int pinned = 0);

  // EM methods
  inline bool calc_annot_emit_ll (int subseq_idx, int state_idx, Loge& annot_emit_ll);  // calculates likelihood due to probabilistic/deterministic annotation tracks, places in annot_emit_ll, returns true if annot_emit_ll > -InfinityLoge
  inline void fill_up (int subseq_idx, int state_idx);  // fills emit_loglike(subseq_idx,state_idx), unless it has been filled already
  inline bool compute_emit_ll (int subseq_idx, int state_idx, Loge& emit_ll, bool condition_on_context = true, bool fill_colmat = false);  // does Felsenstein pruning; returns TRUE if pruning was done (i.e. kosher emit state); if fill_colmat is TRUE, leaves colmat[state_idx] filled, ready for fill_down
  inline void fill_down (int subseq_idx, int state_idx, ECFG_counts* counts = 0, vector<vector<Update_statistics*> >* lineage_stats = 0, double weight = 1.);  // updates stats, returns log-likelihood

  // Beagle helper methods
  typedef map<Phylogeny::Node,vector<double> > Partial_map;   // indexing: Partial_map[node][subseq*STATES + state]
  typedef map<Phylogeny::Node,vector<double> > Transition_matrix_map;  // indexing: Transition_matrix_map[childNode][i*STATES + j]
  void get_partials (int state, Partial_map& with_context, Partial_map& with_wildcards);  // both Partial_map's are cleared; with_wildcards is only filled if state has emit context
  void get_branch_transition_matrices_and_root_prior (int state, Transition_matrix_map& branch_transmat, vector<Prob>& root_prior);
  void use_precomputed_phyloemit (Emit_loglike_matrix& phyloemit);  // calls use_precomputed() then iterates over all cells calling calc_annot_emit_ll() & adding to emit_loglike

  // main Beagle method called by users of this class
  void compute_phylo_likelihoods_with_beagle();  // call before fill()

  // methods to fill cells
  // These methods assume that env.get_bif_in() has already been called by the fill routine.
  inline void fill_sum_state (int subseq_idx, int state_idx);
  inline void fill_max_state (int subseq_idx, int state_idx);

  // method for accumulating transition counts
  inline void add_trans_counts (int src_state, int dest_state, double weight, ECFG_counts& counts) const;

  // ancestral state reconstruction
  void reconstruct_MAP (Stockholm& stock, const ECFG_cell_score_map& annot, const char* ancrec_tag = CYK_MAP_reconstruction_tag, bool annotate_map = true, bool annotate_postprobs = false, Prob min_reported_postprob = DEFAULT_MIN_ANCREC_POSTPROB);

  // display
  void show_emit (int subseq, ostream& out) const;
  void show_coords (ostream& out, int subseq_idx, int state_idx) const;

  // other helpers
  vector<vector<Update_statistics*> > get_lineage_stats (ECFG_counts& counts);
};

// ECFG trainer
struct ECFG_trainer
{
  // data
  ECFG_scores& ecfg;
  const vector<Stockholm*>& stock_db;
  const vector<Aligned_score_profile>& asp_vec;
  ECFG_counts counts;
  Loge loglike;  // log-likelihood of last iteration
  Loge best_loglike;  // best log-likelihood during training
  int max_subseq_len;
  ostream* training_log;
  bool use_fast_prune;  // do pruning in probability space (with rescaling), rather than log space

  // EM control
  double em_min_inc;
  int em_max_iter;

  // pseudocounts
  double pseud_init;
  double pseud_mutate;
  double pseud_wait;

  // constructor
  ECFG_trainer (ECFG_scores& ecfg, const vector<Stockholm*>& stock_db, const vector<Aligned_score_profile>& asp_vec,
		int max_subseq_len, ostream* training_log = 0)
    : ecfg (ecfg), stock_db (stock_db), asp_vec (asp_vec), counts (ecfg), max_subseq_len (max_subseq_len), training_log (training_log),
      use_fast_prune (false),
      em_min_inc (.001), em_max_iter (-1),
      pseud_init(0.), pseud_mutate(0.), pseud_wait(0.)
  { }

  // virtual destructor
  virtual ~ECFG_trainer() { }

  // training methods
  void do_dp (bool do_outside);
  void iterate_quick_EM (int forgive);

  // virtual hook for saving grammars during training
  virtual void save_grammar() { }
};

// Inside matrix
// In this matrix, cell(SUBSEQ,STATE) is the sum-of-scores for all parse subtrees rooted in STATE and emitting SUBSEQ
struct ECFG_inside_matrix : ECFG_EM_matrix, ECFG_inside_calculator
{
  // constructor. `groups` and `pinned` are passed to ECFG_matrix; `block` and
  // `reach` turn on checkpointing, which needs a window.
  ECFG_inside_matrix (const ECFG_scores& ecfg, Stockholm& stock, const Aligned_score_profile& asp, const ECFG_envelope& env, bool use_fast_prune = false, int groups = 0, int block = 0, int reach = 0, int pinned = 0);
  // build method
  void fill();
  void fill_subseq_states (int subseq_idx);

  // virtual ECFG_inside_calculator method
  Loge state_inside_ll (int state, const Subseq_coords& subseq) const;

  // Inside log-likelihoods remembered from a checkpointed fill, for the same
  // reason as ECFG_inside_outside_matrix::remembered_post_state_ll: the cell is
  // gone by the time make_GFF() and the -confidence annotations ask for it, so
  // the consumers of the fill remember the ones they will be asked for.
  typedef map<pair<int,int>,Loge> State_inside_ll_map;  // keyed by (subseq_idx,state)
  State_inside_ll_map remembered_state_inside_ll;
  bool state_inside_ll_remembered;  // if true, state_inside_ll() reads the table
  void remember_state_inside_ll (int state, int subseq_idx);

private:
  void fill_whole();
};

// Something that wants the posterior probabilities of a subsequence.
// The streaming Outside algorithm keeps only a window of the matrix, so
// everything that reads posteriors must read them while the subsequence's row
// is still there: ECFG_outside_matrix::fill() calls subseq_complete() for each
// subsequence as soon as its row, and every row the posteriors of that
// subsequence depend on, have been filled. See doc/memory.md.
struct ECFG_posterior_consumer
{
  virtual ~ECFG_posterior_consumer() { }
  // the Outside row of this subsequence, and of every subsequence its
  // posteriors depend on, has been filled
  virtual void subseq_complete (int subseq_idx) = 0;
  // every subsequence whose end is `end` has been handed over
  virtual void end_position_complete (int end) { }
  // the fill is over
  virtual void fill_complete() { }
};

// Outside matrix
// In the Outside matrix, cell(STATE,SUBSEQ) is the sum-of-scores for all parse sub-trees ending in STATE,
// where the subtree from STATE upwards has emitted everything outside SUBSEQ
// (so the emission from STATE is also outside SUBSEQ).
struct ECFG_outside_matrix : ECFG_matrix
{
  // data
  ECFG_inside_matrix& inside;
  ECFG_counts* counts;
  vector<vector<Update_statistics*> > lineage_stats;
  bool want_substitution_counts;  // if false, EM down-fill won't be called

  // Streaming. If stream is true (and the envelope is banded), fill() visits
  // the subsequences one end position at a time, from the end of the alignment
  // backwards, keeping only the rows that the rest of the fill can still read,
  // and hands each subsequence to `consumer` as it is finished. The cell values
  // are the same either way: each cell's terms are summed in the same order,
  // only the order in which the cells are filled changes.
  bool stream;
  ECFG_posterior_consumer* consumer;

  // constructor
  ECFG_outside_matrix (ECFG_inside_matrix& inside, ECFG_counts* counts, bool stream = false);

  // build method
  void fill();

  // how many end positions beyond its own a subsequence's row can be read from
  int lookahead() const;

private:
  // fill orders: in order of the envelope's own indexing (every row held), and
  // one end position at a time (only a window of rows held)
  void fill_whole();
  void fill_streaming();
  // the body of both: fills cell(dest_subseq_idx,d) and, with counts, adds this
  // cell's contribution to them
  void fill_cell (int dest_subseq_idx, int d, Loge inside_final_ll,
		  vector<Subseq::Bifurc_out_l>& bif_outl, vector<Subseq::Bifurc_out_r>& bif_outr,
		  int& bif_outl_subseq_idx, int& bif_outr_subseq_idx);
};

// Inside-outside matrix
struct ECFG_inside_outside_matrix : Grammar_state_enum, ECFG_posterior_probability_calculator
{
  // data
  ECFG_inside_matrix inside;
  ECFG_outside_matrix outside;

  // constructor
  ECFG_inside_outside_matrix (const ECFG_scores& ecfg, Stockholm& stock, const Aligned_score_profile& asp, const ECFG_envelope& env, ECFG_counts* counts = 0, bool use_fast_prune = false, bool stream = false, bool checkpoint_inside = false);

  // fill method
  void fill();

  // Posterior log-probabilities remembered from a streaming fill. After a
  // streaming fill the Outside matrix is gone, so post_state_ll() answers from
  // this table instead of recomputing; remember() puts a value in it, which the
  // consumers of the fill do while the rows are still there. A (state,subseq)
  // pair that is not in the table has not been asked for before, which is a bug
  // in the caller, so looking one up throws.
  typedef map<pair<int,int>,Loge> Post_state_ll_map;  // keyed by (subseq_idx,state)
  Post_state_ll_map remembered_post_state_ll;
  bool post_state_ll_remembered;  // if true, post_state_ll() reads remembered_post_state_ll
  void remember_post_state_ll (int dest_state, int subseq_idx);

  // Posterior log-probability calculation methods.
  // These give the posterior log-probability that a parse tree contains a subtree whose root is labeled DEST,
  // where the subtree from DEST downwards has emitted SUBSEQ (including the emission from DEST).
  // (In other words, the subseq-indexing convention here follows Inside/CYK, not Outside/KYC.)
  // In the case of post_transition_sc(), it's also required that the parent of the node labeled DEST must be labeled SRC.
  Loge post_transition_ll (int src_state, int dest_state, int subseq_idx) const;
  Loge post_state_ll (int dest_state, int subseq_idx) const;
  Loge compute_post_state_ll (int dest_state, int subseq_idx) const;  // reads the Outside matrix, ignoring remembered_post_state_ll

  Loge post_transition_ll (int src_state, int dest_state, const Subseq_coords& subseq) const;
  Loge post_state_ll (int dest_state, const Subseq_coords& subseq) const;

  // Annotation methods
  void annotate (Stockholm& stock, GFF_list& gff_list, const sstring& seqname, const ECFG_cell_score_map& annot, const sstring& logpostprob_tag) const;
  void annotate_all_post_state_ll (GFF_list& gff_list, const sstring& seqname, const ECFG_cell_score_map& annot, const sstring& annot_tag, double min_postprob = 0.) const;
  void annotate_post_prob (GFF_list& gff_list, const sstring& seqname, int state, const Subseq_coords& subseq, const map<sstring,sstring>* extra_annotations = 0) const;
  // as annotate_post_prob, with the posterior log-probability and the Inside
  // log-likelihood given rather than looked up, for a streaming fill that read
  // them while the rows were still there
  void push_post_prob_gff (GFF_list& gff_list, const sstring& seqname, int state, const Subseq_coords& subseq, Loge inout_ll, Loge inside_ll, const map<sstring,sstring>* extra_annotations = 0) const;
  void annotate_hidden_classes (Stockholm& stock, const ECFG_cell_score_map& annot);
};

// Posterior consumers for the streaming Outside algorithm.
//
// Each of these does, one subsequence at a time, what a loop over the finished
// Outside matrix does after a non-streaming fill, and each is written to give
// bit-for-bit the same answer: floating-point sums are accumulated in the
// subsequence order the whole-matrix loop uses, and GFF records are numbered in
// the order the whole-matrix loop creates them. See doc/memory.md.

// Several consumers, called in the order they were added
struct ECFG_posterior_consumer_list : ECFG_posterior_consumer
{
  vector<ECFG_posterior_consumer*> consumer;
  void add (ECFG_posterior_consumer* c) { if (c) consumer.push_back (c); }
  void subseq_complete (int subseq_idx)
  {
    for_const_contents (vector<ECFG_posterior_consumer*>, consumer, c)
      (*c)->subseq_complete (subseq_idx);
  }
  void end_position_complete (int end)
  {
    for_const_contents (vector<ECFG_posterior_consumer*>, consumer, c)
      (*c)->end_position_complete (end);
  }
  void fill_complete()
  {
    for_const_contents (vector<ECFG_posterior_consumer*>, consumer, c)
      (*c)->fill_complete();
  }
};

// Remembers the posterior log-probabilities of the (subsequence,state) cells of
// a CYK parse, which are what the confidence (--confidence) and GFF annotations
// ask for once the fill is over.
struct ECFG_traced_posteriors : ECFG_posterior_consumer
{
  ECFG_inside_outside_matrix& inout;
  map<int,vector<int> > traced_states;  // traced_states[subseq_idx] = the states of the parse there
  ECFG_traced_posteriors (ECFG_inside_outside_matrix& inout, const ECFG_cell_score_map& annot);
  void subseq_complete (int subseq_idx);
};

// Adds up the wiggle track scores. A track's score for a column is a sum over
// (subsequence,component) pairs, which a whole-matrix pass adds up in order of
// ascending subsequence index; the streaming fill meets them in another order,
// so each column's terms are collected, with that index as their key, until no
// more can arrive, and then sorted and added up.
struct ECFG_wiggle_accumulator : ECFG_posterior_consumer
{
  const ECFG_scores& ecfg;
  const ECFG_envelope& env;
  const ECFG_posterior_probability_calculator& pp_calc;
  vector<vector<double> > component_weight;  // component_weight[track][component]
  vector<vector<double> > wig_score;  // wig_score[track][column], the finished track scores
  // a term of a column's score, with the key that orders it as a whole-matrix
  // pass would add it: (subsequence index, component)
  struct Keyed_term {
    long long key;
    double term;
    Keyed_term (long long key = 0, double term = 0.) : key (key), term (term) { }
    bool operator< (const Keyed_term& t) const { return key < t.key; }
  };
  vector<vector<vector<Keyed_term> > > pending;  // pending[track][column]
  int column_reach;     // a column can take no more terms once the fill is column_reach positions below it
  int flush_above;      // columns above this one have been added up
  vector<Prob> post_prob;  // scratch: post_prob[state] at the current subsequence
  vector<int> post_prob_subseq;  // the subsequence post_prob[state] was computed for

  ECFG_wiggle_accumulator (const ECFG_scores& ecfg, const ECFG_envelope& env,
			   const ECFG_posterior_probability_calculator& pp_calc);
  void subseq_complete (int subseq_idx);
  void end_position_complete (int end);
  void fill_complete();
private:
  void flush_column (int column);
};

// Writes the GFF records of --postprob. A whole-matrix pass creates them in
// order of ascending subsequence index, and each carries an ID that is its
// position in the GFF list, so the streaming fill collects them with that index
// as their key and flush() sorts them and numbers them.
struct ECFG_postprob_annotator : ECFG_posterior_consumer
{
  const ECFG_inside_outside_matrix& inout;
  sstring seqname, annot_tag;
  const ECFG_cell_score_map& annot;
  double min_postprob;
  // a record waiting to be written, with the key that orders it as a
  // whole-matrix pass would create it: (subsequence index, state)
  struct Keyed_record {
    long long key;
    int subseq_idx, state;
    bool in_parse;  // the CYK parse has this state at this subsequence
    Loge ll;        // the posterior log-probability, read while the row was there
    Loge inside_ll; // the Inside log-likelihood, likewise
    bool operator< (const Keyed_record& r) const { return key < r.key; }
  };
  vector<Keyed_record> pending;

  ECFG_postprob_annotator (const ECFG_inside_outside_matrix& inout, const sstring& seqname,
			   const ECFG_cell_score_map& annot, const sstring& annot_tag, double min_postprob);
  void subseq_complete (int subseq_idx);
  void flush (GFF_list& gff_list);  // call once the fill is over, before anything else adds to gff_list
};

// CYK matrix
// In this matrix, cell(SUBSEQ,STATE) is the max score for any parse subtree rooted in STATE and emitting SUBSEQ
struct ECFG_CYK_matrix : ECFG_EM_matrix
{
  // data
  int final_state;  // state of final cell, for traceback

  // constructor. `groups` and `pinned` are passed to ECFG_matrix; `block` and
  // `reach` turn on checkpointing, which needs a window.
  ECFG_CYK_matrix (const ECFG_scores& ecfg, Stockholm& stock, const Aligned_score_profile& asp, const ECFG_envelope& env, bool use_fast_prune = true, int groups = 0, int block = 0, int reach = 0, int pinned = 0);

  // build method
  void fill();
  void fill_subseq_states (int subseq_idx);

  // Traceback/annotation method. With a checkpointed matrix the traceback takes
  // the cells of the parse tree in order of descending end position -- a child
  // of a cell ends no later than the cell does, so that order still reaches a
  // parent before its children -- and walks the window back as it goes. The
  // parse tree, and so the result, is the same either way: only the order in
  // which its cells are visited changes.
  ECFG_cell_score_map traceback();  // automatically annotates Stockholm alignment

private:
  void fill_whole();
};



// inline method defs

bool ECFG_EM_matrix::calc_annot_emit_ll (int subseq_idx, int state_idx, Loge& annot_emit_ll)
{
  annot_emit_ll = 0;

  const ECFG_state_info& info = ecfg.state_info[state_idx];
  const Subseq_coords& subseq = env.subseq[subseq_idx];

  // if the alignment annotation is incompatible with this emit state, assign probability zero and bail
  const char *aa;
  sstring aa_str;
  bool aa_has_wildcards;
  for (int a = 0; a < (int) align_annot.size(); ++a)
    if ((aa = align_annot[a]) != 0)
      {
	const String_loglike_dist& sa = state_annot[state_idx][a];
	if (sa.size() > 0) {
	  get_annot_string (info, aa, subseq, aa_str, aa_has_wildcards);

	  if (aa_has_wildcards) {
	    Loge sa_ll = -InfinityLoge;
	    for_const_contents (String_loglike_dist, sa, sl) {
	      if (wildcard_match (aa_str, sl->first))
		NatsPSumAcc (sa_ll, sl->second);
	    }
	    NatsPMulAcc (annot_emit_ll, sa_ll);

	  } else {
	    String_loglike_dist::const_iterator sa_iter = sa.find (aa_str);
	    if (sa_iter == sa.end())
	      {
		annot_emit_ll = -InfinityLoge;
		return false;
	      }
	    NatsPMulAcc (annot_emit_ll, sa_iter->second);
	  }
	}
      }

  return annot_emit_ll > -InfinityLoge;
}

void ECFG_EM_matrix::fill_up (int subseq_idx, int state_idx)
{
  Loge* emit_ll = emit_loglike.entry_to_fill (subseq_idx, state_idx);
  if (emit_ll)
    compute_emit_ll (subseq_idx, state_idx, *emit_ll);
}

// tolerance for the positive emit log-likelihood warning (0.001 bits)
#define ECFG_POSITIVE_EMIT_TOLERANCE (.001 * Loge2)

bool ECFG_EM_matrix::compute_emit_ll (int subseq_idx, int state_idx, Loge& emit_ll, bool condition_on_context, bool fill_colmat)
{
  // make refs to key variables
  const ECFG_state_info& info = ecfg.state_info[state_idx];
  const Subseq_coords& subseq = env.subseq[subseq_idx];

  // if this is a bifurc or null state, assign probability one and bail
  if (info.bifurc || info.emit_size() == 0)  // bifurc or null?
    {
      emit_ll = 0.;  // assign probability one, so DP doesn't incur a penalty
      return false;  // return false, because this is not an emit state
    }

  // if the alignment annotation is incompatible with this emit state, assign probability zero and bail
  Loge annot_emit_ll;
  if (!calc_annot_emit_ll (subseq_idx, state_idx, annot_emit_ll))
    {
      emit_ll = -InfinityLoge;
      return false;
    }

  // print log message describing the subsequence co-ords & the state info
  if (CTAGGING(0,FILL_UP))
  {
    CL << "fill_up:\n";
    show_coords (CL, subseq_idx, state_idx);
  }

  // initialise the Column_matrix and call fill_up to do Felsenstein pruning
  Column_matrix& cm = colmat[state_idx];
  Fast_prune& fp = fast_prune[info.matrix];
  fp.colmat = &cm;

  // stuff for unattached rows...
  const int chain_states = ecfg.matrix_set.total_states(info.matrix);
  const vector<double>& pi = lineage_matrix[info.matrix][tree.root]->pi;
  vector<Loge>& ll_scratch = ll_row[state_idx];
  vector<Prob>& prob_scratch = prob_row[state_idx];
  int gapped = 0;

  // first, compute Felsenstein likelihood with emitted columns replaced with wildcards, in order to condition on the context
  Loge marginal_ll = 0.;
  const ECFG_chain& chain = ecfg.matrix_set.chain[info.matrix];
  const bool use_context = condition_on_context && info.has_context();
  if (use_context)
    {
      if (info.initialise (ecfg.alphabet, chain.classes, asp, subseq, stock, tree, cm, use_fast_prune ? &fp : (Fast_prune*) 0, true))
	{
	  if (use_fast_prune)
	    marginal_ll = fp.prune_ll();
	  else
	    {
	      cm.fill_up (lineage_matrix[info.matrix], tree);
	      marginal_ll = cm.total_log_likelihood();
	    }
	  // unattached rows
	  // (init_row only writes the entries for the row's symbols, so clear the scratch vectors first)
	  for_const_contents (vector<int>, tree.unattached_rows, row)
	    {
	      clear_unattached_row_scratch (state_idx);
	      if (info.init_row (ecfg.alphabet, chain.classes, asp, *row, subseq, ll_scratch, &prob_scratch, gapped, true))
		if (!gapped)
		  {
		    Prob row_prob = 0.;
		    for (int chain_state = 0; chain_state < chain_states; ++chain_state)
		      row_prob += prob_scratch[chain_state] * pi[chain_state];
		    NatsPMulAcc (marginal_ll, Prob2Nats (row_prob));
		  }
	    }
	  // log
	  if (CTAGGING(3,FILL_UP))
	    CL << "Marginal log likelihood (context): " << Nats2Bits(marginal_ll) << " bits\n";
	}
      else
	CTAG(3,FILL_UP) << "[context: initialise returned false]\n";
    }

  // now use the actual emitted columns
  if (info.initialise (ecfg.alphabet, chain.classes, asp, subseq, stock, tree, cm, use_fast_prune ? &fp : (Fast_prune*) 0, false))
    {
      Loge joint_ll = 0;
      if (use_fast_prune)
	joint_ll = fp.prune_ll (fill_colmat ? &cm : (Column_matrix*) 0);
      else
	{
	  cm.fill_up (lineage_matrix[info.matrix], tree);
	  joint_ll = cm.total_log_likelihood();
	}
      // unattached rows
      // (init_row only writes the entries for the row's symbols, so clear the scratch vectors first)
      for_const_contents (vector<int>, tree.unattached_rows, row)
	{
	  clear_unattached_row_scratch (state_idx);
	  if (info.init_row (ecfg.alphabet, chain.classes, asp, *row, subseq, ll_scratch, &prob_scratch, gapped, false))
	    if (!gapped)
	      {
		Prob row_prob = 0.;
		for (int chain_state = 0; chain_state < chain_states; ++chain_state)
		  row_prob += prob_scratch[chain_state] * pi[chain_state];
		NatsPMulAcc (joint_ll, Prob2Nats (row_prob));
	      }
	}
      // calculate emit_ll = annot_emit_ll + joint_ll - marginal_ll
      emit_ll = NatsPMul3 (annot_emit_ll, joint_ll, -marginal_ll);
      // log
      if (CTAGGING(3,FILL_UP))
	{
	  CL << "(Subseq " << subseq.start << "+" << subseq.len << ", state " << state_idx << ") ";
	  if (use_context)
	    {
	      CL << "Joint log likelihood (context,emit): " << Nats2Bits(joint_ll) << " bits\n";
	      CL << "Conditional log likelihood (emit|context): " << Nats2Bits(emit_ll) << " bits\n";
	    }
	  else
	    CL << "Emit log likelihood: " << Nats2Bits(emit_ll) << " bits\n";
	}
      // check that emit log-likelihood is negative; if not, something's pretty damn wrong.
      // Allow a small excess: exact (probability-space) pruning gives excesses of order 1e-14 from rounding,
      // and of order 1e-5 bits from probability parameters written to six digits, which are harmless.
      // Log-space pruning rounds to multiples of 0.001 bits, so it never reported excesses below that either.
      if (emit_ll > ECFG_POSITIVE_EMIT_TOLERANCE)
	CLOGERR << "Warning: positive emit log-likelihood (" << Nats2Bits(emit_ll)
		<< " bits at subseq [" << subseq.start << ".." << subseq.end() << "] state " << info.name
		<< ") - this is usually a sign that something has gone wrong (e.g. parameters are not normalized, there has been a rounding error, etc.)\n";
      // return
      return true;  // success
    }
  else
    CTAG(3,FILL_UP) << "[initialise returned false]\n";

  // initialise failed; assign probability zero
  emit_ll = -InfinityLoge;
  return false;
}

void ECFG_EM_matrix::fill_down (int subseq_idx, int state_idx, ECFG_counts* counts, vector<vector<Update_statistics*> >* lineage_stats, double weight)
{
  // check state info
  const ECFG_state_info& info = ecfg.state_info[state_idx];
  if (info.bifurc || info.total_size() == 0)
    return;
  // do the pruning (even if the emission log-likelihood is known, since colmat[state_idx] must be filled)
  Loge emit_ll;
  if (compute_emit_ll (subseq_idx, state_idx, emit_ll, true, true))   // only proceed if pruning succeeded
    {
      // print fill_down log message
      if (CTAGGING(0,FILL_DOWN))
	CL << "fill_down: weight=" << weight << "\n";
      // do peeling
      Column_matrix& cm = colmat[state_idx];
      // NB lineage-dependent models: the following two lines need to set up vector<EM_matrix_base*> and vector<Update_statistics*> and set *all* relevant filled_down[] flags
      cm.fill_down (lineage_matrix[info.matrix], tree, lineage_stats ? &(*lineage_stats)[info.matrix] : (vector<Update_statistics*>*) 0, -1, weight);
      if (counts)
	for (int n = 0; n < tree.nodes(); ++n)
	  counts->filled_down[lineage_chain_index[info.matrix][n]] = true;		// pk for EM - remember that this matrix has been filled down

      // unattached rows
      if (counts && tree.unattached_rows.size())
	{
	  const Subseq_coords& subseq = env.subseq[subseq_idx];
	  const ECFG_chain& chain = ecfg.matrix_set.chain[info.matrix];
	  const int chain_states = ecfg.matrix_set.total_states(info.matrix);
	  vector<double>& s = counts->stats[lineage_chain_index[info.matrix][tree.root]].s;
	  vector<Loge>& ll_scratch = ll_row[state_idx];
	  vector<Prob>& prob_scratch = prob_row[state_idx];
	  int gapped = 0;
	  for_const_contents (vector<int>, tree.unattached_rows, row)
	    {
	      clear_unattached_row_scratch (state_idx);  // init_row only writes the entries for the row's symbols
	      if (info.init_row (ecfg.alphabet, chain.classes, asp, *row, subseq, ll_scratch, &prob_scratch, gapped, false))
		if (!gapped)
		  for (int chain_state = 0; chain_state < chain_states; ++chain_state)
		    s[chain_state] += prob_scratch[chain_state] * weight;
	    }
	}
    }
}

void ECFG_EM_matrix::fill_sum_state (int source_subseq_idx, int source_state_idx)
{
  const Subseq_coords& subseq = env.subseq[source_subseq_idx];
  const ECFG_state_info& info = ecfg.state_info[source_state_idx];
  Loge ll = -InfinityLoge;

  // if subseq is out of range for this state, probability stays at zero
  if (!info.out_of_range (subseq))
    {
      // bifurcation or "regular" state?
      if (info.bifurc)
	{
	  const int l = info.ldest;
	  const int r = info.rdest;

	  for_const_contents (vector<Subseq::Bifurc_in>, bif_in, b)
	    NatsPSumAcc (ll, NatsPMul (cell_at (b->l, l), cell_at (b->r, r)));
	}
      else
	{
	  const int dest_subseq_idx = env.find_subseq_idx (subseq.start + info.l_emit, subseq.len - info.emit_size());
	  if (dest_subseq_idx >= 0)
	    {
	      const Subseq_coords& dest = env.subseq[dest_subseq_idx];

	      if (dest.len == 0)  // do end transitions
		NatsPSumAcc (ll, end_ll[source_state_idx]);
	      // loop over outgoing transitions
	      const vector<int>& outgoing_s = outgoing[source_state_idx];
	      const vector<Loge>& outgoing_ll_s = outgoing_ll[source_state_idx];
	      for (int outgoing_idx = 0; outgoing_idx < (int) outgoing_s.size(); ++outgoing_idx)
		{
		  const int d = outgoing_s[outgoing_idx];
		  NatsPSumAcc (ll, NatsPMul (cell_at (dest_subseq_idx, d), outgoing_ll_s[outgoing_idx]));
		}

	      // add emit score (even if fill_up fails, in which case emit score might be -inf)
	      if (fill_up_flag)
		fill_up (source_subseq_idx, source_state_idx);
	      NatsPMulAcc (ll, emit_loglike (source_subseq_idx, source_state_idx));
	    }
	}
    }

  // store
  cell_ref (source_subseq_idx, source_state_idx) = ll;
}

void ECFG_EM_matrix::fill_max_state (int source_subseq_idx, int source_state_idx)
{
  const Subseq_coords& subseq = env.subseq[source_subseq_idx];
  const ECFG_state_info& info = ecfg.state_info[source_state_idx];
  Loge ll = -InfinityLoge;

  // if subseq is out of range for this state, probability stays at zero
  if (!info.out_of_range (subseq))
    {
      // bifurcation or "regular" state?
      if (info.bifurc)
	{
	  const int l = info.ldest;
	  const int r = info.rdest;

	  for_const_contents (vector<Subseq::Bifurc_in>, bif_in, b)
	    ll = max (ll, NatsPMul (cell_at (b->l, l), cell_at (b->r, r)));
	}
      else
	{
	  const int dest_subseq_idx = env.find_subseq_idx (subseq.start + info.l_emit, subseq.len - info.emit_size());
	  if (dest_subseq_idx >= 0)
	    {
	      const Subseq_coords& dest = env.subseq[dest_subseq_idx];

	      if (dest.len == 0)  // do end transitions
		ll = max (ll, end_ll[source_state_idx]);
	      // loop over outgoing transitions
	      const vector<int>& outgoing_s = outgoing[source_state_idx];
	      const vector<Loge>& outgoing_ll_s = outgoing_ll[source_state_idx];
	      for (int outgoing_idx = 0; outgoing_idx < (int) outgoing_s.size(); ++outgoing_idx)
		{
		  const int d = outgoing_s[outgoing_idx];
		  ll = max (ll, NatsPMul (cell_at (dest_subseq_idx, d), outgoing_ll_s[outgoing_idx]));
		}

	      // add emit score (even if fill_up fails, in which case emit score might be -inf)
	      if (fill_up_flag)
		fill_up (source_subseq_idx, source_state_idx);
	      NatsPMulAcc (ll, emit_loglike (source_subseq_idx, source_state_idx));
	    }
	}
    }

  // store
  cell_ref (source_subseq_idx, source_state_idx) = ll;
}

Loge ECFG_matrix::trans_ll (int src_state, int dest_state) const
{
  return Score2Nats (ecfg.transition (src_state, dest_state));
}

void ECFG_EM_matrix::add_trans_counts (int src_state, int dest_state,
				       double weight, ECFG_counts& counts) const
{
  counts.transition (src_state, dest_state) += weight;
  return;
}

// helpers for fill_up
// tests if a==b, allowing both a & b to contain wildcards
bool ECFG_matrix::wildcard_match (const sstring& a, const sstring& b) {
  for (int pos = 0; pos < (int) a.size(); ++pos)
    if (a[pos] != b[pos] && a[pos] != ECFG_annotation_wildcard && b[pos] != ECFG_annotation_wildcard)
      return false;
  return true;
}

// get annotation string
void ECFG_matrix::get_annot_string (const ECFG_state_info& info, const char* aa, const Subseq_coords& subseq, sstring& aa_str, bool& has_wildcards) {
  aa_str.clear();
  has_wildcards = false;

  for (int pos = 0; pos < info.l_emit; ++pos) {
    const char aa_char = aa[pos + subseq.start];
    aa_str << aa_char;
    if (aa_char == ECFG_annotation_wildcard)
      has_wildcards = true;
  }

  for (int pos = 0; pos < info.r_emit; ++pos) {
    const char aa_char = aa[subseq.end() - info.r_emit + pos];
    aa_str << aa_char;
    if (aa_char == ECFG_annotation_wildcard)
      has_wildcards = true;
  }
}

#endif /* ECFGDP_INCLUDED */
