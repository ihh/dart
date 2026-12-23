// Agglomerative distance-matrix tree estimation: a Phylogeny that builds
// itself from a matrix of pairwise distances.
//
// Two reductions are offered. Both choose the pair to join by the same
// criterion, and estimate the joined pair's branch lengths the same way; they
// differ in the distances they give the new node.
//
//   BioNJ    Gascuel O (1997), "BIONJ: an improved version of the NJ algorithm
//            based on a simple model of sequence data", Mol Biol Evol
//            14(7):685-695. The new node's distance to each remaining node is
//            a weighted average of its two children's, with the weight chosen
//            to minimise that distance's variance. Variances are carried in a
//            second matrix alongside the distances.
//
//   Vanilla  Saitou N, Nei M (1987), "The neighbor-joining method: a new
//            method for reconstructing phylogenetic trees", Mol Biol Evol
//            4(4):406-425, as described by Durbin et al, pp170-171. The
//            unweighted average, which is BioNJ with the weight held at 1/2.
//
// Both are consistent: given a distance matrix that fits some tree exactly,
// either recovers that tree.

#ifndef NJ_INCLUDED
#define NJ_INCLUDED

#include "tree/phylogeny.h"

// How close two join criteria have to be before the pair with the lower node
// indices is kept, as a fraction of the larger criterion (or absolutely, for
// criteria below 1). Without this, two criteria that are equal in exact
// arithmetic are ordered by the last bit of their rounding, which differs
// between compilers and C libraries, and the whole topology follows.
#define NJ_TIE_TOLERANCE 1e-9

class NJ_tree : public PHYLIP_tree {
public:
  // Which reduction build() uses.
  enum Method { BioNJ, Vanilla };

  explicit NJ_tree (Method method = BioNJ);

  // Build the tree. distance_matrix is symmetric, with zeroes on the diagonal,
  // and node_name names its rows; there must be at least two.
  void build (const Node_name_vec& node_name, const array2d<double>& distance_matrix);

private:
  Method method;
};

#endif
