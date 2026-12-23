//! Aligning a set of sequences to one reference, which is what both the
//! command-line driver and the WebAssembly binding do.

use crate::align::align::align_nuc;
use crate::align::gap_open::get_gap_open_close_scores_codon_aware;
use crate::align::insertions_strip::insertions_strip;
use crate::align::params::AlignPairwiseParams;
use crate::align::seed_match::CodonSpacedIndex;
use crate::alphabet::nuc::{Nuc, from_nuc_seq, to_nuc_seq};
use crate::fasta::Record;
use crate::gene::GeneMap;
use crate::utils::error::report_to_string;
use eyre::{Report, eyre};

/// A sequence the aligner would not align, and why.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Rejected {
  pub name: String,
  pub reason: String,
}

/// Queries aligned to a reference. Every row is as long as the reference, the
/// reference included, so this is a multiple alignment anchored on it.
/// `names[0]` and `rows[0]` are the reference.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct AlignedSet {
  pub names: Vec<String>,
  pub rows: Vec<String>,
  pub rejected: Vec<Rejected>,
  /// Warnings the aligner raised, one entry per sequence that raised any.
  pub warnings: Vec<Rejected>,
}

/// Align every query to the reference and return them in reference
/// coordinates, with insertions stripped. A query the aligner rejects is
/// recorded in `rejected` rather than aborting the run, because one
/// unalignable sequence in a set should not lose the rest.
pub fn align_set(
  reference: &Record,
  queries: &[Record],
  params: &AlignPairwiseParams,
  gene_map: &GeneMap,
) -> Result<AlignedSet, Report> {
  let ref_seq: Vec<Nuc> = to_nuc_seq(&reference.seq)?;
  if ref_seq.is_empty() {
    return Err(eyre!("The reference sequence is empty"));
  }

  let gap_open_close = get_gap_open_close_scores_codon_aware(&ref_seq, gene_map, params);
  let seed_index = CodonSpacedIndex::from_sequence(&ref_seq);

  let mut out = AlignedSet {
    names: vec![reference.name().to_owned()],
    rows: vec![reference.seq.to_uppercase()],
    ..AlignedSet::default()
  };

  for (index, query) in queries.iter().enumerate() {
    let name = query.name().to_owned();

    // A query that is the reference again aligns to itself; keep it once.
    let qry_seq = match to_nuc_seq(&query.seq) {
      Ok(seq) => seq,
      Err(report) => {
        out.rejected.push(Rejected {
          name,
          reason: report_to_string(&report),
        });
        continue;
      }
    };

    match align_nuc(
      index,
      &name,
      &qry_seq,
      &ref_seq,
      &seed_index,
      &gap_open_close,
      params,
    ) {
      Ok(output) => {
        if !output.warnings.is_empty() {
          out.warnings.push(Rejected {
            name: name.clone(),
            reason: output.warnings.join("; "),
          });
        }
        let stripped = insertions_strip(&output.qry_seq, &output.ref_seq);
        out.names.push(name);
        out.rows.push(from_nuc_seq(&stripped.qry_seq));
      }
      Err(report) => out.rejected.push(Rejected {
        name,
        reason: report_to_string(&report),
      }),
    }
  }

  Ok(out)
}

impl AlignedSet {
  /// The set as aligned FASTA.
  #[must_use]
  pub fn to_fasta(&self, width: usize) -> String {
    let mut out = String::new();
    for (name, row) in self.names.iter().zip(&self.rows) {
      crate::fasta::write_record(&mut out, name, row, width);
    }
    out
  }

  /// The set as Stockholm, which is xrate's own format.
  #[must_use]
  pub fn to_stockholm(&self) -> String {
    let width = self.names.iter().map(String::len).max().unwrap_or(1).max(12);
    let mut out = String::from("# STOCKHOLM 1.0\n");
    for (name, row) in self.names.iter().zip(&self.rows) {
      out.push_str(&format!("{name:<width$} {row}\n"));
    }
    out.push_str("//\n");
    out
  }
}
