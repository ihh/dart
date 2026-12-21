// xrate-emitjob: writes the emission job for an alignment and a grammar
// (see src/ecfg/emitjob.h), and xrate's own emission log-likelihoods for
// every signature and subsequence, computed with ECFG_EM_matrix::fill_up, as
// the reference against which an external engine is tested.
//
// It takes xrate's own options (-g, -l, -log, ...) plus
//   -job FILE   write the emission job as JSON
//   -ref FILE   write xrate's emission log-likelihoods as JSON
//   -timefp     also time (and check) the probability-space Fast_prune path
// and uses the first alignment and the first grammar.

#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include "ecfg/ecfgmain.h"
#include "ecfg/emitjob.h"

typedef std::chrono::steady_clock Clock;

static double seconds_since (Clock::time_point t0)
{
  return std::chrono::duration<double> (Clock::now() - t0).count();
}

static void write_value (ostream& out, bool known, Loge v)
{
  if (!known)
    out << "null";
  else if (v <= -InfinityLoge)
    out << "\"-inf\"";
  else
    out << v;
}

int main (int argc, char** argv)
{
  ECFG_main xrate (argc, argv);
  xrate.add_standard_grammars ("rev");
  xrate.init_opts ("write an emission job and xrate's reference emission log-likelihoods\n");

  sstring job_filename, ref_filename;
  bool time_fast_prune;
  xrate.opts.newline();
  xrate.opts.print_title ("Emission job options");
  xrate.opts.add ("job", job_filename = "", "file to write the emission job to (JSON)", false);
  xrate.opts.add ("ref", ref_filename = "", "file to write xrate's emission log-likelihoods to (JSON)", false);
  xrate.opts.add ("timefp", time_fast_prune = false, "also compute the emissions with Fast_prune (probability space)");

  try
    {
      xrate.parse_opts();
      xrate.read_alignments();
      xrate.estimate_trees();
      xrate.read_grammars();
      xrate.convert_sequences();

      if (xrate.align_db.size() < 1 || xrate.grammar.size() < 1)
	THROWEXPR ("Need an alignment and a grammar");

      // as ECFG_main::annotate_alignments does: put the (possibly estimated) tree in the alignment
      const Tree_alignment& tree_align = *xrate.align_db.tree_align[0];
      Stockholm* stock = xrate.stock_db.align_index[0];
      const sstring nh_tag (Stockholm_New_Hampshire_tag);
      stock->clear_gf_annot (nh_tag);
      ostringstream tree_stream;
      tree_align.tree.write (tree_stream, 0);
      sstring tree_string (tree_stream.str());
      tree_string.chomp();
      stock->add_gf_annot (nh_tag, tree_string);

      ECFG_scores& ecfg = *xrate.grammar[0];
      const Aligned_score_profile& asp = xrate.asp_vec[0];
      ECFG_auto_envelope env (*stock, ecfg, xrate.max_subseq_len);
      ECFG_inside_matrix mx (ecfg, *stock, asp, env, false);

      Clock::time_point t0 = Clock::now();
      ECFG_emission_job job (mx);
      const double job_time = seconds_since (t0);

      // summary
      int n_emit = 0;
      for (int s = 0; s < ecfg.states(); ++s)
	if (job.state_signature[s] >= 0)
	  ++n_emit;
      int n_kind[3] = { 0, 0, 0 };
      for (const auto& g : job.signatures)
	++n_kind[g.kind];
      cerr << "Alignment: " << job.rows << " rows, " << job.columns << " columns; tree: " << job.nodes << " nodes\n"
	   << "Grammar: " << ecfg.states() << " states, " << n_emit << " emit states, " << job.signatures.size()
	   << " emission signatures (" << n_kind[0] << " left, " << n_kind[1] << " right, " << n_kind[2] << " pair), "
	   << job.chains.size() << " chains\n"
	   << "Envelope: " << job.subseqs.size() << " subsequences, max length " << job.max_subseq_len << "\n"
	   << "Building the job took " << job_time << " s\n";

      if (job_filename.size())
	{
	  ofstream out (job_filename.c_str());
	  job.write_json (out);
	}

      if (ref_filename.size())
	{
	  // xrate's own emission log-likelihoods, minus the annotation terms,
	  // in log space (Column_matrix, as CYK uses by default) and, with -timefp,
	  // in probability space (Fast_prune, as the Inside algorithm uses)
	  static const char* kind_name[] = { "left", "right", "pair" };
	  const int n_sig = job.signatures.size();
	  const int n_modes = time_fast_prune ? 2 : 1;
	  vector<vector<vector<Loge> > > value (n_modes, vector<vector<Loge> > (n_sig));
	  vector<vector<int> > known (n_sig);
	  double kind_time[2][3] = { { 0., 0., 0. }, { 0., 0., 0. } };
	  long long kind_evals[2][3] = { { 0, 0, 0 }, { 0, 0, 0 } };
	  for (int mode = 0; mode < n_modes; ++mode)
	    {
	      ECFG_inside_matrix* fmx = mode == 0 ? 0 : new ECFG_inside_matrix (ecfg, *stock, asp, env, true);
	      ECFG_inside_matrix& m = mode == 0 ? mx : *fmx;
	      int inconsistent = 0;
	      for (int g = 0; g < n_sig; ++g)
		{
		  const ECFG_emission_job::Signature& sig = job.signatures[g];
		  const int state = sig.states[0];
		  const ECFG_state_info& info = ecfg.state_info[state];
		  const int n = sig.kind == ECFG_emission_job::Pair ? env.subseqs() : (job.columns + 1);
		  vector<Loge>& val = value[mode][g];
		  val = vector<Loge> (n, 0.);
		  vector<int> done (n, 0);
		  Clock::time_point t1 = Clock::now();
		  for (int idx = 0; idx < env.subseqs(); ++idx)
		    {
		      const Subseq_coords& subseq = env.subseq[idx];
		      if (info.out_of_range (subseq))
			continue;
		      Loge annot;
		      if (!m.calc_annot_emit_ll (idx, state, annot))
			continue;
		      const int key = sig.kind == ECFG_emission_job::Pair ? idx
			: (sig.kind == ECFG_emission_job::Left ? subseq.start : subseq.end());
		      if (done[key])
			{
			  // single-ended signatures: spot-check that the emission doesn't depend on the other end
			  if ((idx % 7) == 0)
			    {
			      m.fill_up (idx, state);
			      const Loge v = m.emit_loglike (idx, state);
			      const Loge w = v <= -InfinityLoge ? v : v - annot;
			      if (!(w == val[key] || fabs (w - val[key]) < 1e-9))
				++inconsistent;
			    }
			  continue;
			}
		      m.fill_up (idx, state);
		      ++kind_evals[mode][sig.kind];
		      const Loge v = m.emit_loglike (idx, state);
		      val[key] = v <= -InfinityLoge ? v : v - annot;
		      done[key] = 1;
		    }
		  kind_time[mode][sig.kind] += seconds_since (t1);
		  if (mode == 0)
		    known[g] = done;
		}
	      if (inconsistent)
		cerr << "Warning: " << inconsistent << " single-ended emissions depended on the other end of the subsequence\n";
	      for (int k = 0; k < 3; ++k)
		if (kind_evals[mode][k])
		  cerr << "xrate fill_up (" << (mode ? "Fast_prune" : "log space") << "), " << kind_name[k] << " signatures: "
		       << kind_evals[mode][k] << " emissions in " << kind_time[mode][k] << " s ("
		       << 1e6 * kind_time[mode][k] / kind_evals[mode][k] << " us each)\n";
	      delete fmx;
	    }
	  if (n_modes > 1)
	    {
	      double maxdiff = 0;
	      for (int g = 0; g < n_sig; ++g)
		for (int i = 0; i < (int) known[g].size(); ++i)
		  if (known[g][i] && value[0][g][i] > -InfinityLoge && value[1][g][i] > -InfinityLoge)
		    maxdiff = max (maxdiff, (double) fabs (value[0][g][i] - value[1][g][i]));
	      cerr << "Max |log space - Fast_prune| = " << maxdiff << " nats\n";
	    }

	  ofstream out (ref_filename.c_str());
	  out.precision (17);
	  out << "{\"format\":\"xrate-emission-reference\",\"version\":1,\n\"timing\":{";
	  for (int mode = 0; mode < n_modes; ++mode)
	    for (int k = 0; k < 3; ++k)
	      out << (mode + k ? "," : "") << '"' << kind_name[k] << (mode ? "_fast_prune" : "")
		  << "\":{\"emissions\":" << kind_evals[mode][k] << ",\"seconds\":" << kind_time[mode][k] << '}';
	  out << "},\n\"signatures\":[";
	  for (int g = 0; g < n_sig; ++g)
	    {
	      const ECFG_emission_job::Signature& sig = job.signatures[g];
	      out << (g ? ",\n" : "\n") << "{\"state\":" << sig.states[0] << ",\"name\":\"" << ecfg.state_info[sig.states[0]].name
		  << "\",\"kind\":\"" << kind_name[sig.kind] << '"';
	      for (int mode = 0; mode < n_modes; ++mode)
		{
		  out << (mode ? ",\"values_fast_prune\":[" : ",\"values\":[");
		  for (int i = 0; i < (int) known[g].size(); ++i)
		    {
		      if (i)
			out << ',';
		      write_value (out, known[g][i], value[mode][g][i]);
		    }
		  out << ']';
		}
	      out << '}';
	    }
	  out << "]}\n";
	}
    }
  catch (const Dart_exception& e)
    {
      CLOGERR << "ERROR: " << e.what();
      exit (1);
    }

  xrate.delete_grammars();
  return 0;
}
