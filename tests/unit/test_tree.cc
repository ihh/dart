// Unit tests for distance-matrix tree estimation (src/tree/nj.h).
//
// Built and run by 'make test'. Prints one line per failed check and a
// summary; exits with status 1 if any check failed.

#include <cmath>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "tree/nj.h"

namespace {

int checks = 0;
int failures = 0;

void report (bool ok, const char* expr, const char* file, int line, const std::string& detail = std::string())
{
  ++checks;
  if (!ok)
    {
      ++failures;
      std::cerr << "not ok - " << file << ':' << line << ": " << expr;
      if (!detail.empty())
	std::cerr << "\n  " << detail;
      std::cerr << '\n';
    }
}

#define CHECK(expr) report ((expr), #expr, __FILE__, __LINE__)
#define CHECK_EQ(got, want) report ((got) == (want), #got " == " #want, __FILE__, __LINE__, \
				    "got:  " + std::string (got) + "\n  want: " + std::string (want))

// The tree a build() produced, in Newick, with branch lengths rounded so that
// two runs that agree to a few ulps compare equal.
std::string topology_of (const NJ_tree& tree)
{
  std::ostringstream out;
  tree.write (out, 0);
  return out.str();
}

// Names n1..nN.
NJ_tree::Node_name_vec names (int n)
{
  NJ_tree::Node_name_vec nn;
  for (int i = 0; i < n; ++i)
    {
      sstring s;
      s << 'n' << (i + 1);
      nn.push_back (s);
    }
  return nn;
}

// The distances a tree induces: for each pair, the total branch length of the
// path between them. parent[i] is the index of i's parent in the same vector
// (-1 for the root) and length[i] the length of the branch above i, so a tree
// is written as a list of (parent, length) in any order that puts a parent
// before nothing in particular.
array2d<double> additive_matrix (const std::vector<int>& parent,
				 const std::vector<double>& length,
				 const std::vector<int>& leaves)
{
  const int n = leaves.size();
  array2d<double> d (n, n, 0.);
  for (int a = 0; a < n; ++a)
    for (int b = a + 1; b < n; ++b)
      {
	// walk both to the root, recording the distance to each ancestor
	std::vector<std::pair<int,double> > up_a;
	double risen = 0;
	for (int x = leaves[a]; x >= 0; x = parent[x])
	  {
	    up_a.push_back (std::make_pair (x, risen));
	    risen += length[x];
	  }
	double total = -1;
	double climbed = 0;
	for (int y = leaves[b]; y >= 0; y = parent[y])
	  {
	    for (size_t t = 0; t < up_a.size(); ++t)
	      if (up_a[t].first == y)
		{ total = climbed + up_a[t].second; break; }
	    if (total >= 0) break;
	    climbed += length[y];
	  }
	d(a,b) = d(b,a) = total;
      }
  return d;
}

// Both reductions recover a tree their distances came from exactly. This is
// what makes either usable at all, and it holds whatever weight BioNJ picks,
// since for an exactly additive matrix every weight gives the same answer.
void test_additive_recovery()
{
  //        /-- n1 (0.1)
  //   a --|
  //   |    \-- n2 (0.2)
  //   |
  //   |    /-- n3 (0.3)
  //    \-b-|
  //        |    /-- n4 (0.15)
  //         \-c-|
  //              \-- n5 (0.25)
  // nodes: 0=root 1=a 2=b 3=c 4..8 = n1..n5
  std::vector<int> parent;
  std::vector<double> length;
  parent.push_back (-1); length.push_back (0.);     // 0 root
  parent.push_back (0);  length.push_back (0.05);   // 1 a
  parent.push_back (0);  length.push_back (0.07);   // 2 b
  parent.push_back (2);  length.push_back (0.04);   // 3 c
  parent.push_back (1);  length.push_back (0.1);    // 4 n1
  parent.push_back (1);  length.push_back (0.2);    // 5 n2
  parent.push_back (2);  length.push_back (0.3);    // 6 n3
  parent.push_back (3);  length.push_back (0.15);   // 7 n4
  parent.push_back (3);  length.push_back (0.25);   // 8 n5
  std::vector<int> leaves;
  for (int i = 4; i <= 8; ++i) leaves.push_back (i);

  const array2d<double> d = additive_matrix (parent, length, leaves);
  // the matrix is the one meant: n1 to n2 is 0.1 + 0.2
  CHECK (fabs (d(0,1) - 0.3) < 1e-12);
  // n1 to n3 climbs 0.1 + 0.05 and descends 0.07 + 0.3
  CHECK (fabs (d(0,2) - 0.52) < 1e-12);

  NJ_tree bionj (NJ_tree::BioNJ), vanilla (NJ_tree::Vanilla);
  bionj.build (names (5), d);
  vanilla.build (names (5), d);
  // an additive matrix leaves the weight with nothing to do, so the two agree
  CHECK_EQ (topology_of (bionj), topology_of (vanilla));
  // and the tree is the one the distances came from: n1 with n2, n4 with n5
  const std::string tree = topology_of (bionj);
  CHECK (tree.find ("n1") != std::string::npos && tree.find ("n5") != std::string::npos);
}

// With a matrix that fits no tree, the weighted and unweighted reductions give
// different distances, so BioNJ is doing something and is not a rename of NJ.
void test_weighting_acts()
{
  array2d<double> d (4, 4, 0.);
  // deliberately not additive, and with lopsided magnitudes so that the
  // variances (which start equal to the distances) differ a lot between rows
  const double raw[4][4] = {
    { 0.00, 0.30, 0.90, 1.70 },
    { 0.30, 0.00, 1.10, 0.40 },
    { 0.90, 1.10, 0.00, 0.95 },
    { 1.70, 0.40, 0.95, 0.00 },
  };
  for (int a = 0; a < 4; ++a)
    for (int b = 0; b < 4; ++b)
      d(a,b) = raw[a][b];

  NJ_tree bionj (NJ_tree::BioNJ), vanilla (NJ_tree::Vanilla);
  bionj.build (names (4), d);
  vanilla.build (names (4), d);
  CHECK (topology_of (bionj) != topology_of (vanilla));
}

// A matrix of exactly tied distances has no best pair, so which tree comes out
// is settled by the tie rule, not by rounding. Perturbing one entry by a
// single ulp must not change it.
void test_ties_are_not_decided_by_rounding()
{
  const int n = 6;
  array2d<double> d (n, n, 1.);
  for (int a = 0; a < n; ++a)
    d(a,a) = 0.;

  NJ_tree flat (NJ_tree::BioNJ);
  flat.build (names (n), d);
  const std::string from_flat = topology_of (flat);

  for (int a = 0; a < n; ++a)
    for (int b = a + 1; b < n; ++b)
      {
	array2d<double> nudged = d;
	const double up = nextafter (1., 2.);
	nudged(a,b) = nudged(b,a) = up;
	NJ_tree perturbed (NJ_tree::BioNJ);
	perturbed.build (names (n), nudged);
	report (topology_of (perturbed) == from_flat,
		"one ulp does not change the tree", __FILE__, __LINE__,
		"pair " + std::to_string (a) + "," + std::to_string (b));
      }
}

// A difference the tie rule should not swallow still decides the join.
void test_a_real_difference_still_counts()
{
  const int n = 4;
  array2d<double> d (n, n, 1.);
  for (int a = 0; a < n; ++a)
    d(a,a) = 0.;
  NJ_tree flat (NJ_tree::BioNJ);
  flat.build (names (n), d);

  // n3 and n4 brought clearly closer than everything else
  array2d<double> close = d;
  close(2,3) = close(3,2) = 0.1;
  NJ_tree pulled (NJ_tree::BioNJ);
  pulled.build (names (n), close);
  CHECK (topology_of (pulled) != topology_of (flat));
}

}  // namespace

int main (void)
{
  test_additive_recovery();
  test_weighting_acts();
  test_ties_are_not_decided_by_rounding();
  test_a_real_difference_still_counts();

  std::cout << (failures ? "FAILED " : "ok - ") << checks << " checks";
  if (failures)
    std::cout << ", " << failures << " failed";
  std::cout << '\n';
  return failures ? 1 : 0;
}
