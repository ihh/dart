#include <cfloat>
#include <cmath>
#include "fastprune.h"

// natural log of 2, to full double precision (Loge2 in util/score.h is truncated)
#define FAST_PRUNE_LN2 0.693147180559945309417232121458

// scale x[idx[0]], x[idx[1]], ... x[idx[n-1]] by a power of two so that the largest of them, xmax (which must be positive), lies in [1/2,1),
// and add the power of two that was divided out to scale_exp
static inline void fast_prune_rescale (Prob* x, const int* idx, int n, Prob xmax, int& scale_exp)
{
  int e;
  frexp (xmax, &e);  // xmax = f * 2^e, with 1/2 <= f < 1
  for (int k = 0; k < n; ++k)
    x[idx[k]] = ldexp (x[idx[k]], -e);
  scale_exp += e;
}

void Fast_prune::prepare (const PHYLIP_tree& tree, const vector<const EM_matrix_base*>& submat, const Column_matrix& cm)
{
  root = tree.root;
  nodes = tree.nodes();
  alph_size = nodes ? ((EM_matrix_base*) submat[0])->alphabet().size() : 0;
  branch.clear();
  Q.clear();
  pi.clear();
  for_rooted_nodes_post (tree, b)
    {
      branch.push_back (pair<int,int> ((*b).first, (*b).second));
      pi.push_back (((EM_matrix_base*) submat[(*b).second])->create_prior());  // cast away const
      if ((*b).first >= 0)  // don't do a substitution matrix for branch (-1,0) -- which must be the last one visited
	{
	  const array2d<Loge>& M = submat[(*b).second]->timepoint_data ((*b).length).M;
	  Q.push_back (Nats2ProbArray2d(M));
	}
    }
  F = vector<vector<Prob> > (nodes, vector<Prob> (alph_size));
  scale_exp = vector<int> (nodes, 0);
  colmat = &cm;
  if (CTAGGING(1,FAST_PRUNE))
    {
      CL << "Fast_prune branch data:\n";
      for (int i = 0; i < (int) branch.size(); ++i)
	{
	  CL << "Branch #" << i << " from " << branch[i].first << " to " << branch[i].second;
	  if (i < (int) branch.size() - 1)
	    CL << ":\nPi = (" << pi[i] << ")\n" << Q[i];
	  else
	    CL << " has no matrix\n";
	}
    }
}

void Fast_prune::clear()
{
  for (int n = 0; n < nodes; ++n)
    {
      for (int s = 0; s < alph_size; ++s)
	F[n][s] = 0.;
      scale_exp[n] = 0;
    }
}

Loge Fast_prune::prune_ll (Column_matrix* fill_colmat)
{
  const int B = branch.size();

  const vector<int>::const_iterator clique_root = colmat->root.begin();
  const vector<int>::const_iterator gapped = colmat->gapped.begin();
  const vector<vector<int> >::const_iterator allowed_vec = colmat->allowed.begin();

  const Prob rescale_threshold = ldexp (1., (int) RESCALE_EXPONENT);
  bool underflow = false;

  Prob final = 1.;
  int final_exp = 0;
  for (int b = 0; b < B; ++b)
    {
      const pair<int,int>& br = branch[b];
      const int p = br.first;
      const int c = br.second;

      if (!gapped[c])
	{
	  const vector<int>& allowed = allowed_vec[c];
	  const int n_allowed = allowed.size();
	  const int* const allowed_begin = allowed.data();

	  const Prob* const Fc = F[c].data();

	  if (c == clique_root[c])
	    {
	      double prob = 0.;
	      for (int n = 0; n < n_allowed; ++n)
		{
		  const int i = allowed_begin[n];
		  prob += pi[b][i] * Fc[i];
		}
	      if (fill_colmat)
		fill_colmat->L[c] = prob > 0. ? log (prob) + scale_exp[c] * FAST_PRUNE_LN2 : -InfinityLoge;
	      final *= prob;
	      final_exp += scale_exp[c];
	      if (final < rescale_threshold && final > 0.)
		{
		  int e;
		  final = frexp (final, &e);
		  final_exp += e;
		}
	    }
	  else
	    {
	      const vector<int>& allowed_p = allowed_vec[p];
	      const int n_allowed_p = allowed_p.size();
	      const int* const allowed_p_begin = allowed_p.data();

	      Prob* const Fp = F[p].data();
	      const array2d<Prob>& Qpc = Q[b];

	      // for each parent state i, sum_j Q(i,j) * Fc[j], with j taken in the order of allowed[c].
	      // The sums for the different parent states are independent, so accumulate them side by side
	      // (j in the outer loop), reading each column of Q contiguously; each sum still sees the same terms in the same order.
	      if ((int) branch_sum.size() < n_allowed_p)
		branch_sum.resize (n_allowed_p);
	      Prob* const sum = branch_sum.data();
	      for (int m = 0; m < n_allowed_p; ++m)
		sum[m] = 0.;
	      for (int n = 0; n < n_allowed; ++n)
		{
		  const int j = allowed_begin[n];
		  const Prob Fcj = Fc[j];
		  const Prob* const Qj = &Qpc (0, j);  // Qj[i] = Q(i,j)
		  for (int m = 0; m < n_allowed_p; ++m)
		    sum[m] += Qj[allowed_p_begin[m]] * Fcj;
		}

	      Prob Fp_max = 0.;
	      for (int m = 0; m < n_allowed_p; ++m)
		{
		  Prob& Fpi = Fp[allowed_p_begin[m]];
		  Fpi *= sum[m];
		  if (Fpi > Fp_max)
		    Fp_max = Fpi;
		}

	      // the true value of F[p] is the product of its children's, so it inherits their scale factors
	      scale_exp[p] += scale_exp[c];

	      // rescale F[p] if it has become small
	      if (Fp_max < rescale_threshold && Fp_max > 0.)
		{
		  if (Fp_max < DBL_MIN)
		    underflow = true;  // already denormal, so some precision has been lost
		  fast_prune_rescale (Fp, allowed_p_begin, n_allowed_p, Fp_max, scale_exp[p]);
		}
	    }
	}
    }

  if (underflow)
    CLOGERR << "Warning: loss of precision through underflow in Fast_prune\n";

  // fill the Column_matrix's U table and total log-likelihood, if asked
  // (L was filled for the clique roots in the loop above)
  if (fill_colmat)
    {
      Column_matrix& cm = *fill_colmat;
      for (int n = 0; n < nodes; ++n)
	if (!gapped[n] && !cm.leaf[n])
	  {
	    const Loge log_scale = scale_exp[n] * FAST_PRUNE_LN2;
	    const vector<Prob>& Fn = F[n];
	    vector<Loge>& Un = cm.U[n];
	    for_const_contents (vector<int>, allowed_vec[n], i)
	      Un[*i] = Fn[*i] > 0. ? log (Fn[*i]) + log_scale : -InfinityLoge;
	  }
      cm.calculate_total_log_likelihood();
      cm.exact_up = true;  // so that fill_down computes D exactly too
    }

  if (CTAGGING(1,FAST_PRUNE RATE_EM_UP_DOWN RATE_EM_UP_DOWN_MATRIX))
    {
      CL << "F table:\n";
      for (int n = 0; n < nodes; ++n) {
	CL << n << ": log F[" << n << "] =\t(";
	if (gapped[n])
	  CL << "GAPPED";
	else
	  {
	    set<int> allowed_set (allowed_vec[n].begin(), allowed_vec[n].end());
	    for (int s = 0; s < alph_size; ++s)
	      if (allowed_set.find (s) != allowed_set.end())
		CL << (F[n][s] > 0. ? Prob2Nats (F[n][s]) + scale_exp[n] * FAST_PRUNE_LN2 : -InfinityLoge) << ' ';
	      else
		CL << "DISALLOWED ";
	  }
	CL << ")\n";
      }
    }

  // final log-likelihood
  // (with no rescaling, final_exp is zero and this is exactly Prob2Nats(final), as returned by the earlier, unscaled, version of this code)
  const Loge final_ll = Prob2Nats (final);
  return final_exp == 0 || final_ll <= -InfinityLoge ? final_ll : final_ll + final_exp * FAST_PRUNE_LN2;
}
