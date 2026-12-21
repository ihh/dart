#include <cstdlib>
#include <iomanip>
#include "ecfg/emitjob.h"

bool ECFG_emission_job::same_signature (const ECFG_state_info& a, const ECFG_state_info& b)
{
  return a.matrix == b.matrix
    && a.l_context == b.l_context && a.l_emit == b.l_emit
    && a.r_emit == b.r_emit && a.r_context == b.r_context
    && a.mul == b.mul && a.comp == b.comp
    && a.gaps_ok == b.gaps_ok && a.wild_gaps == b.wild_gaps;
}

ECFG_emission_job::ECFG_emission_job (const ECFG_EM_matrix& mx)
{
  const ECFG_scores& ecfg = mx.ecfg;
  const Alphabet& alph = ecfg.alphabet;
  const Aligned_score_profile& asp = mx.asp;
  const Stockholm_tree& tree = mx.tree;

  // alphabet
  alphabet_size = alph.size();
  alphabet_chars = sstring (alph.nondegenerate_chars());
  if (alph.has_complement())
    for (int s = 0; s < alphabet_size; ++s)
      complement.push_back (alph.complement (s));

  // alignment
  rows = asp.rows();
  columns = asp.columns();
  leaf_prob = vector<double> (rows * columns * alphabet_size, 0.);
  gap = vector<int> (rows * columns, 0);
  for (int row = 0; row < rows; ++row)
    for (int col = 0; col < columns; ++col)
      {
	const Symbol_score_map* ssm = asp (row, col);
	if (ssm == 0)
	  gap[row*columns + col] = 1;
	else
	  for_const_contents (Symbol_score_map, *ssm, ss)
	    leaf_prob[(row*columns + col)*alphabet_size + ss->first] = Score2Prob (ss->second);
      }

  // tree
  nodes = tree.nodes();
  root = tree.root;
  for_rooted_nodes_post (tree, b)
    {
      branch_parent.push_back ((*b).first);
      branch_child.push_back ((*b).second);
      branch_length.push_back ((*b).first >= 0 ? (double) (*b).length : 0.);
    }
  node2row = tree.node2row;
  unattached_rows = tree.unattached_rows;

  // signatures
  state_signature = vector<int> (ecfg.states(), -1);
  map<int,int> chain_index;  // grammar chain -> index in chains
  for (int s = 0; s < ecfg.states(); ++s)
    {
      const ECFG_state_info& info = ecfg.state_info[s];
      if (info.bifurc || info.emit_size() == 0)
	continue;
      int sig = -1;
      for (int t = 0; t < s && sig < 0; ++t)
	if (state_signature[t] >= 0 && same_signature (info, ecfg.state_info[t]))
	  sig = state_signature[t];
      if (sig < 0)
	{
	  if (chain_index.find (info.matrix) == chain_index.end())
	    {
	      chain_index[info.matrix] = chains.size();
	      chains.push_back (Chain());
	      Chain& chain = chains.back();
	      const ECFG_chain& ecfg_chain = ecfg.matrix_set.chain[info.matrix];
	      chain.ecfg_chain = info.matrix;
	      chain.states = ecfg.matrix_set.total_states (info.matrix);
	      chain.classes = ecfg_chain.classes;
	      chain.word_len = ecfg_chain.word_len;
	      const int S = chain.states;
	      chain.trans = vector<double> (nodes * S * S, 0.);
	      chain.prior = vector<double> (nodes * S, 0.);
	      const vector<const EM_matrix_base*>& lineage = mx.lineage_matrix[info.matrix];
	      for (int b = 0; b < (int) branch_child.size(); ++b)
		{
		  const int n = branch_child[b];
		  const EM_matrix_base& hsm = *lineage[n];
		  for (int i = 0; i < S; ++i)
		    chain.prior[n*S + i] = Nats2Prob (hsm.log_pi[i]);
		  if (branch_parent[b] >= 0)
		    {
		      // the matrices that EM_matrix_base::Column_matrix::fill_up and Fast_prune use
		      const array2d<Loge>& M = hsm.timepoint_data (branch_length[b]).M;
		      for (int i = 0; i < S; ++i)
			for (int j = 0; j < S; ++j)
			  chain.trans[(n*S + i)*S + j] = Nats2Prob (M(i,j));
		    }
		}
	    }
	  sig = signatures.size();
	  signatures.push_back (Signature());
	  Signature& g = signatures.back();
	  g.chain = chain_index[info.matrix];
	  g.l_context = info.l_context;
	  g.l_emit = info.l_emit;
	  g.r_emit = info.r_emit;
	  g.r_context = info.r_context;
	  g.mul = info.mul;
	  for (int i = 0; i < (int) info.comp.size(); ++i)
	    g.comp.push_back (info.comp[i] ? 1 : 0);
	  g.gaps_ok = info.gaps_ok;
	  g.wild_gaps = info.wild_gaps;
	  const bool reads_start = info.l_context + info.l_emit > 0;
	  const bool reads_end = info.r_emit + info.r_context > 0;
	  g.kind = reads_start ? (reads_end ? Pair : Left) : Right;
	}
      state_signature[s] = sig;
      signatures[sig].states.push_back (s);
    }

  // envelope
  max_subseq_len = mx.env.max_subseq_len;
  subseqs = mx.env.subseq;
}

// JSON output helpers
static void write_json_string (ostream& out, const string& s)
{
  out << '"';
  for (char c : s)
    {
      if (c == '"' || c == '\\')
	out << '\\' << c;
      else if ((unsigned char) c < 0x20)
	out << ' ';
      else
	out << c;
    }
  out << '"';
}

template<class T>
static void write_json_array (ostream& out, const vector<T>& v)
{
  out << '[';
  for (int i = 0; i < (int) v.size(); ++i)
    out << (i ? "," : "") << v[i];
  out << ']';
}

static void write_json_double_array (ostream& out, const vector<double>& v)
{
  out << '[';
  for (int i = 0; i < (int) v.size(); ++i)
    {
      if (i)
	out << ',';
      if (v[i] == 0.)
	out << '0';
      else if (v[i] == 1.)
	out << '1';
      else
	out << v[i];
    }
  out << ']';
}

void ECFG_emission_job::write_json (ostream& out) const
{
  static const char* kind_name[] = { "left", "right", "pair" };
  const streamsize old_precision = out.precision (17);

  out << "{\n\"format\":\"xrate-emission-job\",\"version\":1,\n";

  out << "\"alphabet\":{\"size\":" << alphabet_size << ",\"chars\":";
  write_json_string (out, alphabet_chars);
  out << ",\"complement\":";
  write_json_array (out, complement);
  out << "},\n";

  out << "\"columns\":" << columns << ",\"rows\":" << rows << ",\n";
  out << "\"leaf_prob\":";
  write_json_double_array (out, leaf_prob);
  out << ",\n\"gap\":";
  write_json_array (out, gap);
  out << ",\n";

  out << "\"tree\":{\"nodes\":" << nodes << ",\"root\":" << root << ",\"branch_parent\":";
  write_json_array (out, branch_parent);
  out << ",\"branch_child\":";
  write_json_array (out, branch_child);
  out << ",\"branch_length\":";
  write_json_double_array (out, branch_length);
  out << ",\"node2row\":";
  write_json_array (out, node2row);
  out << ",\"unattached_rows\":";
  write_json_array (out, unattached_rows);
  out << "},\n";

  out << "\"chains\":[";
  for (int c = 0; c < (int) chains.size(); ++c)
    {
      const Chain& chain = chains[c];
      out << (c ? ",\n" : "\n") << "{\"ecfg_chain\":" << chain.ecfg_chain << ",\"states\":" << chain.states
	  << ",\"classes\":" << chain.classes << ",\"word_len\":" << chain.word_len << ",\"trans\":";
      write_json_double_array (out, chain.trans);
      out << ",\"prior\":";
      write_json_double_array (out, chain.prior);
      out << '}';
    }
  out << "],\n";

  out << "\"signatures\":[";
  for (int g = 0; g < (int) signatures.size(); ++g)
    {
      const Signature& sig = signatures[g];
      out << (g ? ",\n" : "\n") << "{\"chain\":" << sig.chain << ",\"kind\":\"" << kind_name[sig.kind] << '"'
	  << ",\"l_context\":" << sig.l_context << ",\"l_emit\":" << sig.l_emit
	  << ",\"r_emit\":" << sig.r_emit << ",\"r_context\":" << sig.r_context
	  << ",\"mul\":";
      write_json_array (out, sig.mul);
      out << ",\"comp\":";
      write_json_array (out, sig.comp);
      out << ",\"gaps_ok\":" << (sig.gaps_ok ? "true" : "false")
	  << ",\"wild_gaps\":" << (sig.wild_gaps ? "true" : "false")
	  << ",\"states\":";
      write_json_array (out, sig.states);
      out << '}';
    }
  out << "],\n";

  out << "\"state_signature\":";
  write_json_array (out, state_signature);
  out << ",\n";

  out << "\"envelope\":{\"max_subseq_len\":" << max_subseq_len << ",\"start\":[";
  for (int i = 0; i < (int) subseqs.size(); ++i)
    out << (i ? "," : "") << subseqs[i].start;
  out << "],\"len\":[";
  for (int i = 0; i < (int) subseqs.size(); ++i)
    out << (i ? "," : "") << subseqs[i].len;
  out << "]}\n}\n";

  out.precision (old_precision);
}

int ECFG_emission_job::table_length (int sig) const
{
  return signatures[sig].kind == Pair ? (int) subseqs.size() : columns + 1;
}

bool ECFG_emission_job::read_tables (istream& in, vector<vector<Loge> >& tables, sstring& error) const
{
  string word;
  int version = 0, n_sigs = -1;
  if (!(in >> word >> version) || word != "xrate-emission-tables" || version != 1)
    {
      error = "not an emission table file (expected 'xrate-emission-tables 1')";
      return false;
    }
  if (!(in >> word >> n_sigs) || word != "signatures" || n_sigs != (int) signatures.size())
    {
      error << "the file has " << n_sigs << " signatures; the job has " << (int) signatures.size();
      return false;
    }
  tables.assign (signatures.size(), vector<Loge>());
  for (int sig = 0; sig < n_sigs; ++sig)
    {
      int index = -1, len = -1;
      string kind;
      if (!(in >> word >> index >> kind >> len) || word != "signature" || index != sig || len != table_length (sig))
	{
	  error << "bad header for signature " << sig << " (expected 'signature " << sig << " KIND " << table_length (sig) << "')";
	  return false;
	}
      vector<Loge>& table = tables[sig];
      table.resize (len);
      for (int i = 0; i < len; ++i)
	{
	  if (!(in >> word))
	    {
	      error << "signature " << sig << " has " << i << " values; expected " << len;
	      return false;
	    }
	  if (word == "-inf")
	    table[i] = -InfinityLoge;
	  else
	    {
	      char* end = 0;
	      const double v = strtod (word.c_str(), &end);
	      if (end == word.c_str() || *end != '\0' || v != v)
		{
		  error << "signature " << sig << ", entry " << i << ": not a number: " << word;
		  return false;
		}
	      table[i] = v < -InfinityLoge ? -InfinityLoge : v;
	    }
	}
    }
  return true;
}

void ECFG_emission_job::use_tables (ECFG_EM_matrix& mx, const vector<vector<Loge> >& tables) const
{
  const int n_subseqs = mx.env.subseqs(), n_states = mx.ecfg.states();
  // one entry per (subseq,state) pair, with no sharing between states: the
  // emission table shares entries between states with the same signature, but
  // this job has already grouped the states by signature itself
  ECFG_EM_matrix::Emit_loglike_matrix phyloemit (n_subseqs, n_states);
  phyloemit.alloc();  // zeroes every entry, so null and bifurcation states read 0, as fill_up leaves them
  for (int state = 0; state < n_states; ++state)
    {
      const int sig = state_signature[state];
      if (sig < 0)
	continue;
      const Signature& signature = signatures[sig];
      const vector<Loge>& table = tables[sig];
      for (int i = 0; i < n_subseqs; ++i)
	{
	  const Subseq_coords& subseq = mx.env.subseq[i];
	  Loge& ll = phyloemit.entry (i, state);
	  if (subseq.len < signature.emit_size())
	    ll = -InfinityLoge;   // as fill_up: ECFG_state_info::initialise fails
	  else
	    ll = table[signature.kind == Left ? subseq.start : (signature.kind == Right ? subseq.end() : i)];
	}
    }
  mx.use_precomputed_phyloemit (phyloemit);  // adds the annotation terms
}
