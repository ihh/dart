#ifndef ECFG_EMITJOB_INCLUDED
#define ECFG_EMITJOB_INCLUDED

#include "ecfg/ecfgdp.h"

// ECFG_emission_job: a self-contained description of the phylogenetic
// emission log-likelihoods that an ECFG_EM_matrix needs, for computing them
// outside xrate (for example with a WebGPU compute shader; see doc/WebGPU.md).
//
// The emission log-likelihood of an emit state depends on the state only
// through its "signature": its substitution chain, the numbers of context and
// emitted columns on each side, how the columns map onto the chain's states
// (mul, comp) and how gaps are treated. States with the same signature share
// their emission log-likelihoods, so they are computed once per signature.
//
// A signature is
//   Left  if it reads only columns at the start of the subsequence
//         (l_context + l_emit > 0, r_emit + r_context == 0): its emissions
//         depend on the subsequence's start only;
//   Right if it reads only columns at the end: they depend on the end only;
//   Pair  if it reads columns at both ends: they depend on (start, end).
//
// The job holds the alignment as per-row, per-column symbol probabilities;
// the tree as a postorder list of branches; and, for each chain, the
// transition probability matrix of each branch, exp(R t), and the prior used
// when a node is the root of the subtree of ungapped nodes. These are the
// matrices that xrate itself uses (EM_matrix_base::timepoint_data, whose
// branch lengths are rounded to the chain's time resolution), so an external
// engine need not exponentiate rate matrices, and reversible, irreversible,
// parametric and hybrid (lineage-dependent) chains are all handled alike.
//
// What the job does NOT include: the probabilistic annotation terms
// (ECFG_EM_matrix::calc_annot_emit_ll), which are cheap and are added by xrate
// afterwards, as for BEAGLE (ECFG_EM_matrix::use_precomputed_phyloemit).
struct ECFG_emission_job
{
  enum Kind { Left = 0, Right = 1, Pair = 2 };

  struct Signature
  {
    int chain;  // index into ECFG_emission_job::chains (NOT into the grammar's matrix_set)
    int l_context, l_emit, r_emit, r_context;
    vector<int> mul;    // multiplier of each position's symbol in the chain state index
    vector<int> comp;   // 1 if the position's symbol is complemented
    bool gaps_ok, wild_gaps;
    Kind kind;
    vector<int> states;  // grammar states with this signature
    inline int total_size() const { return l_context + l_emit + r_emit + r_context; }
    inline int emit_size() const { return l_emit + r_emit; }
  };

  struct Chain
  {
    int ecfg_chain;  // index of the chain in the grammar's matrix_set
    int states;      // total states, = classes * alphabet_size^word_len
    int classes;     // hidden classes
    int word_len;    // number of symbols per state
    vector<double> trans;  // trans[(node*states + i)*states + j] = P(node in state j | parent in state i); zero for the root
    vector<double> prior;  // prior[node*states + i] = P(node in state i | node is the root of the ungapped subtree)
  };

  // alphabet
  int alphabet_size;
  sstring alphabet_chars;
  vector<int> complement;  // complement[symbol], or empty if the alphabet has no complement

  // alignment
  int columns, rows;
  vector<double> leaf_prob;  // leaf_prob[(row*columns + col)*alphabet_size + symbol]; zero at gaps
  vector<int> gap;           // gap[row*columns + col] = 1 if the row has a gap in the column

  // tree
  int nodes, root;
  vector<int> branch_parent, branch_child;  // branches in postorder; the last is (-1, root)
  vector<double> branch_length;
  vector<int> node2row;        // alignment row of each node, or -1
  vector<int> unattached_rows; // alignment rows that are not in the tree

  // chains and signatures
  vector<Chain> chains;
  vector<Signature> signatures;
  vector<int> state_signature;  // signature of each grammar state, or -1 for states that don't emit

  // envelope
  int max_subseq_len;
  vector<Subseq_coords> subseqs;  // the envelope's subsequences, in xrate's order (ECFG_envelope::subseq)

  // constructor
  ECFG_emission_job (const ECFG_EM_matrix& matrix);

  // signature of a state's emissions; true if the two states share emissions
  static bool same_signature (const ECFG_state_info& a, const ECFG_state_info& b);

  // output as JSON (see webgpu/README.md for the format)
  void write_json (ostream& out) const;

  // Emission tables computed outside xrate: tables[sig] holds the signature's
  // log-likelihoods (with context conditioning and unattached rows, without
  // annotation terms), indexed by subsequence start (Left), end (Right), or
  // envelope subsequence index (Pair); table_length(sig) entries each.
  int table_length (int sig) const;

  // Reads tables in the text format "xrate-emission-tables" (see
  // webgpu/README.md). Returns false, with a message, if they don't fit the job.
  bool read_tables (istream& in, vector<vector<Loge> >& tables, sstring& error) const;

  // Fills the matrix's emission log-likelihoods from the tables instead of
  // pruning (ECFG_EM_matrix::fill_up), adding the annotation terms, as
  // compute_phylo_likelihoods_with_beagle() does: call it before fill().
  // The matrix must be the one the job was made from.
  void use_tables (ECFG_EM_matrix& matrix, const vector<vector<Loge> >& tables) const;
};

#endif /* ECFG_EMITJOB_INCLUDED */
