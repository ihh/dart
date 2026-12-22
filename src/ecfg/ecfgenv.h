#ifndef ECFG_FOLD_ENVELOPE_INCLUDED
#define ECFG_FOLD_ENVELOPE_INCLUDED

#include "scfg/foldenv.h"

// Fold envelopes for ECFG's are, by default, less flexible than for Pair_CFG's
// For parameters (seqlen=S, max_subseq_len=L) the following (start,len) Subseq_coords are allowed:
//   (s,l)   where 0 <= s <= S-l and 0 <= l <= L
//   (s,S-s) where 0 <= s < S-L
// Alternatively the Pair_CFG Fold_envelope can be used (if use_foldenv is true) - in this case a quick lookup table is used to implement find_subseq_idx()
struct ECFG_envelope
{
  // data
  int seqlen, max_subseq_len;
  vector<Subseq_coords> subseq;

  // data for optional Fold_envelope
  bool use_foldenv;
  Fold_envelope foldenv;
  vector<map<int,int> > subseq_lookup;  // subseq_lookup[start][len] = index of subseq (start,len)

  // constructor
  ECFG_envelope (int seqlen = 0, int max_subseq_len = 0);

  // initialisers
  void init (int seqlen, int max_subseq_len);
  void init_from_fold_string (const sstring& fold_string, int max_subseq_len = -1);

  // accessors
  inline int subseqs() const { return subseq.size(); }

  // True if this is the default banded envelope (not a Pair_CFG Fold_envelope),
  // whose subsequences can be visited one end position at a time: see
  // get_subseqs_ending_at() and doc/memory.md.
  inline bool banded() const { return !use_foldenv; }

  // Is this subsequence longer than max_subseq_len? Those are the prefixes
  // (0,len) and the suffixes (seqlen-len,len), of which there are at most two
  // per length; all the others are the (max_subseq_len+1) * seqlen or so
  // subsequences of the band.
  inline bool is_long (int subseq_idx) const { return subseq[subseq_idx].len > max_subseq_len; }

  // The subsequences whose end is `end`, in order of ascending start, which is
  // the order of descending length. Only for a banded envelope. Every
  // subsequence appears in exactly one of these groups, so the groups partition
  // the envelope; a group holds at most max_subseq_len+2 subsequences, except
  // the group of end = seqlen, which holds the suffixes as well.
  inline void get_subseqs_ending_at (int end, vector<int>& idx) const
  {
    idx.clear();
    if (end < 0 || end > seqlen)
      return;
    // starts below first_band_start are only in the envelope as prefixes
    // (start 0) or, when end is seqlen, as suffixes (any start)
    const int first_band_start = end == seqlen ? 0 : max (0, end - max_subseq_len);
    if (first_band_start > 0)
      idx.push_back (find_subseq_idx (0, end));  // the prefix (0,end)
    for (int start = first_band_start; start <= end; ++start)
      idx.push_back (find_subseq_idx (start, end - start));
  }

  // How many subsequences of the band (length at most max_subseq_len) can share
  // an end position, and how many are longer than that
  inline int max_band_subseqs_per_end() const { return min (max_subseq_len, seqlen) + 1; }
  inline int long_subseqs() const
  {
    const int extra = seqlen - min (max_subseq_len, seqlen);  // lengths above max_subseq_len
    return extra <= 0 ? 0 : 2 * extra - 1;  // two per length, but only one of length seqlen
  }

  // Where a subsequence sits in its group. The ones of the band start at
  // band_start(end) and run up to the end position itself, so the one starting
  // at `start` is the (start - band_start(end))'th of at most
  // max_band_subseqs_per_end(). The ones that are longer than max_subseq_len
  // are numbered by long_row() instead, the prefixes first -- (0,seqlen) among
  // them -- and then the suffixes. A matrix that holds only a window of the
  // subsequences works out a cell's row from these: see ECFG_matrix::row_of.
  inline int band_start (int end) const { return max (0, end - max_subseq_len); }
  inline int band_index (int subseq_idx) const
  {
    const Subseq_coords& ss = subseq[subseq_idx];
    return ss.start - band_start (ss.start + ss.len);
  }
  inline int long_row (int subseq_idx) const
  {
    const Subseq_coords& ss = subseq[subseq_idx];
    const int prefixes = seqlen - min (max_subseq_len, seqlen);  // (0,len) for len > max_subseq_len
    return (ss.start == 0 ? 0 : prefixes) + ss.len - min (max_subseq_len, seqlen) - 1;
  }

  // method to get index of a subseq; returns -1 if outside envelope
  inline int find_subseq_idx (int start, int len) const
  {
    int idx = -1;
    if (start >= 0 && len >= 0 && start + len <= seqlen)
      {
	if (use_foldenv)
	  {
	    // Commented out the delegation to Fold_envelope::find_subseq_idx, replaced with subseq_lookup[start][len] for performance reasons
	    //	idx = foldenv.find_subseq_idx (start, len);
	    const map<int,int>& lookup = subseq_lookup[start];
	    const map<int,int>::const_iterator lookup_iter = lookup.find (len);
	    if (lookup_iter != lookup.end())
	      idx = lookup_iter->second;
	  }
	else
	  {
	    if (len <= max_subseq_len)
	      idx = len * (2*seqlen + 3 - len) / 2 + start;   // = start + sum_{k=0}^{len-1} (seqlen + 1 - k)
	    else if (start == 0)
	      idx = (max_subseq_len + 1) * (2*seqlen - max_subseq_len - 2) / 2 + len * 2;  // = 2*(len - max_subseq_len - 1) + sum_{k=0}^{max_subseq_len} (seqlen + 1 - k)
	    else if (start + len == seqlen)
	      idx = (max_subseq_len + 1) * (2*seqlen - max_subseq_len - 2) / 2 + len * 2 + 1;  // = 1 + 2*(len - max_subseq_len - 1) + sum_{k=0}^{max_subseq_len} (seqlen + 1 - k)
	  }
      }
#ifdef DART_DEBUG
    if (idx >= 0)
      if (subseq[idx].start != start || subseq[idx].len != len)
	THROWEXPR ("Incorrectly calculated subsequence (" << start << '+' << len << ')');
#endif
    return idx;
  }

  // methods to get indices of bifurcation connections
  inline void get_bif_in (const Subseq_coords& out, vector<Subseq::Bifurc_in>& bif_in) const
  {
    if (use_foldenv)
      bif_in = foldenv.subseq[foldenv.find_subseq_idx(out.start,out.len)].bif_in;
    else
      {
	bif_in.clear();
	const int start = out.start;
	const int end = out.end();
	const int min_r_start = end == seqlen ? start : (end - max_subseq_len);
	const int max_l_end = start == 0 ? end : (start + max_subseq_len);
	for (int mid = max_l_end; mid >= min_r_start; --mid)
	  {
	    const int l = find_subseq_idx (start, mid - start);
	    if (l >= 0)
	      {
		const int r = find_subseq_idx (mid, end - mid);
		if (r >= 0)
		  bif_in.push_back (Subseq::Bifurc_in (l, r));
	      }
	  }
      }
  }

  inline void get_bif_outl (const Subseq_coords& r, vector<Subseq::Bifurc_out_l>& bif_outl) const
  {
    if (use_foldenv)
      bif_outl = foldenv.subseq[foldenv.find_subseq_idx(r.start,r.len)].bif_out_l;
    else
      {
	bif_outl.clear();
	const int mid = r.start;
	const int end = r.end();
	// Subsequences (start,end-start) and (start,mid-start) are in the envelope
	// if start is 0, or if they are no longer than max_subseq_len, or if they are suffixes.
	// So, apart from start=0, only starts from min_start upwards can give bifurcations.
	int min_start = 1;
	if (end < seqlen)
	  min_start = max (min_start, end - max_subseq_len);
	if (mid < seqlen)
	  min_start = max (min_start, mid - max_subseq_len);
	for (int start = 0; start <= mid; start = (start == 0 ? min_start : start + 1))
	  {
	    const int out = find_subseq_idx (start, end - start);
	    if (out >= 0)
	      {
		const int l = find_subseq_idx (start, mid - start);
		if (l >= 0)
		  bif_outl.push_back (Subseq::Bifurc_out_l (out, l));
	      }
	  }
      }
  }

  inline void get_bif_outr (const Subseq_coords& l, vector<Subseq::Bifurc_out_r>& bif_outr) const
  {
    if (use_foldenv)
      bif_outr = foldenv.subseq[foldenv.find_subseq_idx(l.start,l.len)].bif_out_r;
    else
      {
	bif_outr.clear();
	const int start = l.start;
	const int mid = l.end();
	// Subsequences (start,end-start) and (mid,end-mid) are in the envelope
	// if end is seqlen, or if they are no longer than max_subseq_len, or if they are prefixes.
	// So, apart from end=seqlen, only ends from max_end downwards can give bifurcations.
	int max_end = seqlen - 1;
	if (start > 0)
	  max_end = min (max_end, start + max_subseq_len);
	if (mid > 0)
	  max_end = min (max_end, mid + max_subseq_len);
	for (int end = seqlen; end >= mid; end = (end == seqlen ? max_end : end - 1))
	  {
	    const int out = find_subseq_idx (start, end - start);
	    if (out >= 0)
	      {
		const int r = find_subseq_idx (mid, end - mid);
		if (r >= 0)
		  bif_outr.push_back (Subseq::Bifurc_out_r (out, r));
	      }
	  }
      }
  }

  // methods to count bifurcations
  inline double n_bif (int subseq_idx) const
  {
    if (use_foldenv)
      return foldenv.subseq[subseq_idx].bif_in.size();

    const int len = subseq[subseq_idx].len;
    return len > max_subseq_len ? (max_subseq_len + 2) : len + 1;
  }

  inline double n_bif() const
  {
    double b = 0.;
    for (int i = 0; i < subseqs(); ++i)
      b += n_bif (i);
    return b;
  }
};

#endif /* ECFG_FOLD_ENVELOPE_INCLUDED */
