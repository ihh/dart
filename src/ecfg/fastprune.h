#ifndef FAST_PRUNE_INCLUDED
#define FAST_PRUNE_INCLUDED

#include "hsm/em_matrix_base.h"

// Felsenstein pruning in probability space.
//
// This is faster than the log-space pruning in EM_matrix_base::Column_matrix::fill_up, and more exact,
// because log-space sums go through a lookup table (see Score_fns::loge_pr_sum) and probability-space sums do not.
//
// To avoid underflow, each node's likelihood vector F[n] is rescaled by a power of two whenever its largest entry
// falls below 2^RESCALE_EXPONENT, and the power is recorded in scale_exp[n], so that the true likelihood vector is F[n] * 2^scale_exp[n].
// Multiplying by a power of two is exact, so until a rescale happens the computation is the same, bit for bit, as unscaled pruning.
struct Fast_prune
{
  typedef EM_matrix_base::Column_matrix Column_matrix;

  // rescale a node's likelihood vector when its largest entry falls below 2^RESCALE_EXPONENT
  // (the threshold leaves room for the product of several children, each as small as the threshold, without leaving the normal range of a double)
  enum { RESCALE_EXPONENT = -256 };

  // data
  // tree topology
  int root, nodes, alph_size;
  vector<pair<int,int> > branch;  // each entry is a (parent,child) node pair
  // root probabilities
  vector<vector<Prob> > pi;  // pi[n][i] = P(node n is in state i | node n is clique root)
  // edge transition probability matrices
  vector<array2d<Prob> > Q;  // Q[N](i,j) = P(node N is in state j | parent is in state i)
  // pointer to Column_matrix, for "signpost" arrays (gapped[], allowed[], and root[])
  const Column_matrix* colmat;
  // dynamic programming matrix
  vector<vector<Prob> > F;  // F[node N][state X] * 2^scale_exp[N] = P(observed seqs descended from node N | node N is in state X)
  vector<int> scale_exp;  // power-of-two scale factor for each row of F
  // workspace
  vector<Prob> branch_sum;

  // methods
  void prepare (const PHYLIP_tree& tree, const vector<const EM_matrix_base*>& submat, const Column_matrix& cm);
  void clear();  // zeroes the F matrix and the scale factors

  // prune_ll() does the pruning and returns the final log-likelihood.
  // If fill_colmat is non-null, it also fills that Column_matrix's U and L tables, and its total log-likelihood, from the results
  // (U only for nodes with ungapped children; leaf rows of U are left as initialised),
  // so that Column_matrix::fill_down can be called afterwards, as it could after Column_matrix::fill_up.
  // fill_colmat must be the Column_matrix that was initialised along with this object (usually *colmat).
  Loge prune_ll (Column_matrix* fill_colmat = 0);
};


#endif /* FAST_PRUNE_INCLUDED */
