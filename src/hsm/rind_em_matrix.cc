#include "hsm/rind_em_matrix.h"

RIND_EM_matrix::RIND_EM_matrix (int C, int A, int max_fork,
  const Tree_alignment_database* align_db, double timepoint_res)
  : EM_matrix (C, A, max_fork, align_db, timepoint_res)
{ }

// The exact M-step for one block of states constrained to Q_ij = rho * p_j
// (the F81, or RIND, shape of Bruno 1996). The expected complete-data
// log-likelihood of such a block is
//
//   sum_i V_i log p_i + sum_{i != j} U_ij log (rho p_j)
//                     - rho sum_i W_i (1 - p_i)
//
// whose two stationary conditions are
//
//   rho  =  U_total / sum_i W_i (1 - p_i)
//   p_b  =  V'_b / (lambda + rho (W_total - W_b)),    V'_b = V_b + sum_a U_ab
//
// with lambda the Lagrange multiplier of the simplex constraint. Multiplying
// the second by p_b and summing shows lambda = V_total once rho is at its own
// optimum, so no bisection is needed: evaluate at lambda = V_total, rescale to
// the simplex, and alternate with the rho update. See section 4 of
// doc/EM-audit.md. (What this replaces was rho = (U_total + V_total)/W_total
// and p proportional to V' -- a rate divided by the total dwell time rather
// than by the opportunity for substitution, with the root draws counted as
// substitutions, and the naive equilibrium estimate. It lowered the objective
// by 191 nats on data from the model it is meant to fit.)
static void rind_block_M (const vector<double>& V,     // expected root counts
			  const vector<double>& W,     // expected dwell times
			  const vector<double>& Vprime,
			  double U_total,              // expected substitutions
			  vector<double>& p,           // in: current; out: maximizer
			  double& rho)
{
  const int n = p.size();
  const double V_total = accumulate (V.begin(), V.end(), 0.0);
  const double W_total = accumulate (W.begin(), W.end(), 0.0);
  const double Vp_total = accumulate (Vprime.begin(), Vprime.end(), 0.0);

  rho = 0.;
  if (Vp_total <= 0.)  // no data at all: leave p alone
    return;

  // normalize the incoming p, which is the starting point of the alternation
  double p_norm = accumulate (p.begin(), p.end(), 0.0);
  if (p_norm <= 0.)
    {
      for (int i = 0; i < n; ++i)
	p[i] = 1. / (double) n;
    }
  else
    for (int i = 0; i < n; ++i)
      p[i] /= p_norm;

  for (int round = 0; round < RIND_MAX_M_ROUNDS; ++round)
    {
      // rho: expected substitutions over the opportunity for substitution
      double opportunity = 0.;
      for (int i = 0; i < n; ++i)
	opportunity += W[i] * (1. - p[i]);
      rho = opportunity > 0. ? U_total / opportunity : 0.;

      // p: the simplex-constrained maximizer at this rho, with lambda = V_total
      double norm = 0., delta = 0.;
      vector<double> p_new (n);
      for (int i = 0; i < n; ++i)
	{
	  const double denom = V_total + rho * (W_total - W[i]);
	  p_new[i] = denom > 0. ? Vprime[i] / denom : Vprime[i] / Vp_total;
	  norm += p_new[i];
	}
      if (norm <= 0.)
	break;
      for (int i = 0; i < n; ++i)
	{
	  p_new[i] /= norm;
	  delta = max (delta, abs (p_new[i] - p[i]));
	}
      p.swap (p_new);
      if (delta < RIND_M_TOL)
	break;
    }
}

void RIND_EM_matrix::quick_M (const Update_statistics& stats, bool intra, bool inter)	// previously quick_M_rind()
{
  CTAG(5,RATE_EM RATE_EM_RIND) << "Calculating RIND matrix\n";
  const Loge ell_before = log_expected_log_likelihood_before_M (stats);
  // inter-class substitutions
  // (unreachable from a grammar: xrate folds hidden classes into the alphabet,
  // so ECFG_matrix_set always builds a RIND_EM_matrix with C = 1. Kept in the
  // same shape as the intra-class block below, and updated by the same code.)
  if (inter && C > 1)
    {
      // per-class root counts, dwell times and substitutions into each class
      vector<double> V (C, 0.0), W (C, 0.0), Vprime (C, 0.0), q (C, 0.0);
      vector<double> class_pi_total (C, 0.0);
      double U_total = 0.;
      for (int ci = 0; ci < C; ++ci)
	for (int a = 0; a < A; ++a)
	  {
	    const int i = ca (ci, a);
	    class_pi_total[ci] += pi[i];
	    V[ci] += stats.s[i];
	    W[ci] += stats.w[i];
	    Vprime[ci] += stats.s[i];
	    for (int cj = 0; cj < C; ++cj)
	      if (cj != ci)
		{
		  const int j = ca (cj, a);
		  Vprime[cj] += stats.u(i,j);
		  U_total += stats.u(i,j);
		}
	  }
      for (int ci = 0; ci < C; ++ci)
	q[ci] = class_pi_total[ci];

      double rho = 0.;
      rind_block_M (V, W, Vprime, U_total, q, rho);

      for (int ci = 0; ci < C; ++ci)
	for (int a = 0; a < A; ++a)
	  {
	    const int i = ca (ci, a);
	    // preserve the relative weights within each class
	    pi[i] = (class_pi_total[ci] > 0. ? pi[i] / class_pi_total[ci] : 1. / (double) A) * q[ci];
	    Y[a](ci,ci) = 0.;
	    for (int cj = 0; cj < C; ++cj)
	      if (cj != ci)
		{
		  Y[a](ci,cj) = rho * q[cj];
		  Y[a](ci,ci) -= Y[a](ci,cj);
		}
	  }
      // output RIND probabilities & rate
      if (CTAGGING(5,RATE_EM RATE_EM_RIND))
	{
	  CL << "Inter-rate= " << rho;
	  CL << " inter-counts:";
	  for (int ci = 0; ci < C; ++ci)
	    CL << '\t' << Vprime[ci];
	  CL << '\n';
	}
    }
  // intra-class substitutions
  if (intra)
    for (int ci = 0; ci < C; ++ci)
      {
	// root counts, dwell times and substitutions into each residue of this class
	vector<double> V (A, 0.0), W (A, 0.0), Vprime (A, 0.0), p (A, 0.0);
	double class_pi_total = 0.;
	double U_total = 0.;
	for (int ai = 0; ai < A; ++ai)
	  {
	    const int i = ca (ci, ai);
	    class_pi_total += pi[i];
	    p[ai] = pi[i];
	    V[ai] = stats.s[i];
	    W[ai] = stats.w[i];
	    Vprime[ai] += stats.s[i];
	    for (int aj = 0; aj < A; ++aj)
	      if (aj != ai)
		{
		  Vprime[aj] += stats.u(i,ca(ci,aj));
		  U_total += stats.u(i,ca(ci,aj));
		}
	  }

	double rho = 0.;
	rind_block_M (V, W, Vprime, U_total, p, rho);

	// set up RIND-type matrix
	for (int ai = 0; ai < A; ++ai)
	  {
	    pi[ca(ci,ai)] = class_pi_total * p[ai];  // preserve relative class weights
	    X[ci](ai,ai) = 0.;
	    for (int aj = 0; aj < A; ++aj)
	      if (aj != ai)
		{
		  X[ci](ai,aj) = rho * p[aj];
		  X[ci](ai,ai) -= X[ci](ai,aj);
		}
	  }
	// output RIND probabilities & rate
	if (CTAGGING(5,RATE_EM RATE_EM_RIND))
	  {
	    CL << "Class #" << ci+1;
	    CL << " intra-rate= " << rho;
	    CL << " intra-counts:";
	    for (int ai = 0; ai < A; ++ai)
	      CL << '\t' << Vprime[ai];
	    CL << '\n';
	  }
      }
  // let update_S() take care of symmetry hassles
  update();
  log_expected_log_likelihood_after_M (stats, ell_before);
}

/* void EM_matrix::set_rind_params (const vector<Prob>& rind_probs, double subst_rate)
{
  if ((int) rind_probs.size() != m()) THROWEXPR ("RIND vector size doesn't match matrix");
  pi = rind_probs;
  for (int ci = 0; ci < C; ++ci)
    for (int ai = 0; ai < A; ++ai)
      {
	X[ci](ai,ai) = Y[ai](ci,ci) = 0;
	for (int cj = 0; cj < C; ++cj)
	  if (cj != ci)
	    Y[ai](ci,ci) -= (Y[ai](ci,cj) = subst_rate * rind_probs[ca(cj,ai)]);
	for (int aj = 0; aj < A; ++aj)
	  if (aj != ai)
	    X[ci](ai,ai) -= (X[ci](ai,aj) = subst_rate * rind_probs[ca(ci,aj)]);
      }
  update();
} */

/* vector<Prob> EM_matrix::Update_statistics::get_rind_counts (const vector<Prob>& rind_probs, double subst_rate) const
{
  vector<Prob> counts (rind_probs.size(), 0.0);
  for (int i = 0; i < states; ++i)
    {
      counts[i] += w[i] * subst_rate * rind_probs[i];
      for (int j = 0; j < states; ++j)
	if (i != j)
	  counts[j] += u(i,j);
    }
  return counts;
} */
