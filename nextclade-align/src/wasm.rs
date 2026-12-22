//! The WebAssembly binding the JBrowse plugin calls.
//!
//! One entry point: hand it a reference FASTA, a query FASTA and options, and
//! it returns the queries in reference coordinates as JSON. The reference is
//! the first row, so the result is a multiple alignment ready for xrate.

use crate::align::params::AlignPairwiseParams;
use crate::fasta;
use crate::gene::GeneMap;
use crate::pipeline::align_set;
use crate::utils::error::report_to_string;
use eyre::{Report, eyre};
use serde::{Deserialize, Serialize};
use wasm_bindgen::prelude::*;

#[derive(Debug, Default, Deserialize)]
#[serde(rename_all = "camelCase", default)]
struct Options {
  /// Least fraction of a query that seed matches must cover before it is
  /// aligned. Nextclade's default of 0.33 suits variation within a lineage;
  /// across a genus seeds cover far less and this has to be lowered.
  min_seed_cover: Option<f64>,
  /// Genome annotation, GFF3. Its CDS rows make the gap penalties
  /// frame-aware; without it the alignment is codon-blind.
  gff3: Option<String>,
  /// Columns to wrap the FASTA form at. Only read when `fasta` is asked for.
  width: Option<usize>,
  /// Also return the alignment as aligned FASTA.
  fasta: bool,
  /// Also return the alignment as Stockholm, which is xrate's own format.
  stockholm: bool,
}

#[derive(Debug, Serialize)]
#[serde(rename_all = "camelCase")]
struct Note {
  name: String,
  reason: String,
}

#[derive(Debug, Serialize)]
#[serde(rename_all = "camelCase")]
struct Output {
  /// Row names, the reference first.
  names: Vec<String>,
  /// Aligned rows, all of the reference's length, in the order of `names`.
  rows: Vec<String>,
  /// Sequences the aligner would not align, and why.
  rejected: Vec<Note>,
  /// Warnings it raised about sequences it did align.
  warnings: Vec<Note>,
  #[serde(skip_serializing_if = "Option::is_none")]
  fasta: Option<String>,
  #[serde(skip_serializing_if = "Option::is_none")]
  stockholm: Option<String>,
}

fn run(ref_fasta: &str, query_fasta: &str, options_json: &str) -> Result<String, Report> {
  let options: Options = if options_json.trim().is_empty() {
    Options::default()
  } else {
    serde_json::from_str(options_json).map_err(|e| eyre!("When reading the options: {e}"))?
  };

  let mut params = AlignPairwiseParams::default();
  if let Some(cover) = options.min_seed_cover {
    params.min_seed_cover = cover.into();
  }

  let refs = fasta::parse(ref_fasta)?;
  let reference = refs.first().ok_or_else(|| eyre!("No reference sequence"))?;
  let queries = fasta::parse(query_fasta)?;

  let gene_map = match &options.gff3 {
    Some(text) => GeneMap::from_gff3_str(text)?,
    None => GeneMap::new(),
  };

  let aligned = align_set(reference, &queries, &params, &gene_map)?;

  let note = |n: &crate::pipeline::Rejected| Note {
    name: n.name.clone(),
    reason: n.reason.clone(),
  };
  let output = Output {
    fasta: options.fasta.then(|| aligned.to_fasta(options.width.unwrap_or(60))),
    stockholm: options.stockholm.then(|| aligned.to_stockholm()),
    rejected: aligned.rejected.iter().map(note).collect(),
    warnings: aligned.warnings.iter().map(note).collect(),
    names: aligned.names,
    rows: aligned.rows,
  };

  serde_json::to_string(&output).map_err(|e| eyre!("When writing the result: {e}"))
}

/// Align `query_fasta` to the first record of `ref_fasta`.
///
/// `options_json` is a JSON object; every field is optional. Returns a JSON
/// object with `names`, `rows`, `rejected` and `warnings`, and `fasta` or
/// `stockholm` when asked for. Throws with the error chain as its message.
#[wasm_bindgen]
pub fn align_fasta(ref_fasta: &str, query_fasta: &str, options_json: &str) -> Result<String, JsError> {
  run(ref_fasta, query_fasta, options_json).map_err(|report| JsError::new(&report_to_string(&report)))
}

/// The version of the aligner this module was built from.
#[wasm_bindgen]
#[must_use]
pub fn version() -> String {
  env!("CARGO_PKG_VERSION").to_owned()
}
