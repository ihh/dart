//! A thin driver over the extracted aligner, for checking it against Nextclade
//! itself. Reads a reference FASTA and a query FASTA and writes the queries
//! aligned to the reference, one record each, insertions stripped, which is
//! what `nextclade run --output-fasta` writes.
//!
//! Usage: align <reference.fasta> <queries.fasta> [min-seed-cover]

use eyre::{Report, WrapErr, eyre};
use nextclade_align::align::align::align_nuc;
use nextclade_align::align::gap_open::{GapScoreMap, get_gap_open_close_scores_codon_aware};
use nextclade_align::align::insertions_strip::insertions_strip;
use nextclade_align::align::params::AlignPairwiseParams;
use nextclade_align::align::seed_match::CodonSpacedIndex;
use nextclade_align::alphabet::nuc::{Nuc, from_nuc_seq, to_nuc_seq};
use nextclade_align::gene::GeneMap;
use std::env::args;
use std::fs::read_to_string;

fn read_fasta(path: &str) -> Result<Vec<(String, String)>, Report> {
  let text = read_to_string(path).wrap_err_with(|| format!("When reading '{path}'"))?;
  let mut out: Vec<(String, String)> = Vec::new();
  for line in text.lines() {
    let line = line.trim();
    if let Some(header) = line.strip_prefix('>') {
      out.push((header.to_owned(), String::new()));
    } else if !line.is_empty() {
      out
        .last_mut()
        .ok_or_else(|| eyre!("Sequence data before the first header in '{path}'"))?
        .1
        .push_str(line);
    }
  }
  Ok(out)
}

fn main() -> Result<(), Report> {
  let argv: Vec<String> = args().collect();
  if argv.len() < 3 {
    return Err(eyre!(
      "Usage: {} <reference.fasta> <queries.fasta> [min-seed-cover]",
      argv[0]
    ));
  }

  let mut params = AlignPairwiseParams::default();
  if let Some(cover) = argv.get(3) {
    params.min_seed_cover = cover.parse::<f64>()?.into();
  }

  let refs = read_fasta(&argv[1])?;
  let (_, ref_str) = refs.first().ok_or_else(|| eyre!("No reference sequence"))?;
  let ref_seq: Vec<Nuc> = to_nuc_seq(ref_str)?;

  // No gene map: alignment is codon-blind, as `nextclade run` is when given
  // only `--input-ref`. With CDS ranges the gap-open penalties become
  // frame-aware, which is what `GeneMap::from_cdses` is for.
  let gene_map = GeneMap::new();
  let gap_open_close: GapScoreMap = get_gap_open_close_scores_codon_aware(&ref_seq, &gene_map, &params);
  let seed_index = CodonSpacedIndex::from_sequence(&ref_seq);

  for (index, (header, qry_str)) in read_fasta(&argv[2])?.iter().enumerate() {
    let qry_seq = to_nuc_seq(qry_str)?;
    let name = header.split_whitespace().next().unwrap_or(header);
    match align_nuc(
      index,
      name,
      &qry_seq,
      &ref_seq,
      &seed_index,
      &gap_open_close,
      &params,
    ) {
      Ok(output) => {
        let stripped = insertions_strip(&output.qry_seq, &output.ref_seq);
        println!(">{header}");
        for chunk in from_nuc_seq(&stripped.qry_seq).as_bytes().chunks(60) {
          println!("{}", std::str::from_utf8(chunk)?);
        }
      }
      Err(report) => eprintln!("{name}: not aligned: {report}"),
    }
  }
  Ok(())
}
