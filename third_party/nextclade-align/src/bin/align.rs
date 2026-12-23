//! Align sequences to a reference with Nextclade's aligner.
//!
//! Writes the queries in reference coordinates, insertions stripped, with the
//! reference as the first row, as aligned FASTA or as Stockholm.

use clap::{Parser, ValueEnum};
use eyre::{Report, WrapErr, eyre};
use nextclade_align::align::params::AlignPairwiseParams;
use nextclade_align::fasta;
use nextclade_align::gene::GeneMap;
use nextclade_align::pipeline::align_set;
use std::fs::{read_to_string, write};
use std::path::PathBuf;

#[derive(Copy, Clone, Debug, PartialEq, Eq, ValueEnum)]
enum Format {
  Fasta,
  Stockholm,
}

#[derive(Parser, Debug)]
#[command(about, long_about = None)]
struct Args {
  /// Reference sequence, FASTA. Its first record is the reference.
  reference: PathBuf,

  /// Sequences to align to the reference, FASTA.
  queries: PathBuf,

  /// Genome annotation, GFF3. Its CDS rows make the gap penalties frame-aware.
  /// Without it the alignment is codon-blind.
  #[arg(long)]
  gff: Option<PathBuf>,

  /// Least fraction of a query that seed matches must cover before it is
  /// aligned. The default, 0.33, is set for variation within a lineage; across
  /// a genus seeds cover far less and it has to be lowered.
  #[arg(long)]
  min_seed_cover: Option<f64>,

  /// Output format.
  #[arg(long, value_enum, default_value_t = Format::Fasta)]
  format: Format,

  /// Where to write. Standard output if not given.
  #[arg(long, short)]
  out: Option<PathBuf>,

  /// Columns to wrap FASTA sequences at; 0 for one line each.
  #[arg(long, default_value_t = 60)]
  width: usize,
}

fn main() -> Result<(), Report> {
  let args = Args::parse();

  let mut params = AlignPairwiseParams::default();
  if let Some(cover) = args.min_seed_cover {
    params.min_seed_cover = cover.into();
  }

  let ref_text = read_to_string(&args.reference).wrap_err_with(|| format!("When reading {:?}", args.reference))?;
  let refs = fasta::parse(&ref_text)?;
  let reference = refs
    .first()
    .ok_or_else(|| eyre!("No sequence in {:?}", args.reference))?;

  let qry_text = read_to_string(&args.queries).wrap_err_with(|| format!("When reading {:?}", args.queries))?;
  let queries = fasta::parse(&qry_text)?;

  let gene_map = match &args.gff {
    Some(path) => {
      let text = read_to_string(path).wrap_err_with(|| format!("When reading {path:?}"))?;
      GeneMap::from_gff3_str(&text).wrap_err_with(|| format!("When reading the annotation {path:?}"))?
    }
    None => GeneMap::new(),
  };

  let aligned = align_set(reference, &queries, &params, &gene_map)?;

  for warning in &aligned.warnings {
    eprintln!("{}: {}", warning.name, warning.reason);
  }
  for rejected in &aligned.rejected {
    eprintln!("{}: not aligned: {}", rejected.name, rejected.reason);
  }
  eprintln!(
    "{} of {} aligned to {} ({} CDS{} in the annotation)",
    aligned.rows.len() - 1,
    queries.len(),
    reference.name(),
    gene_map.len(),
    if gene_map.len() == 1 { "" } else { "es" },
  );

  let text = match args.format {
    Format::Fasta => aligned.to_fasta(args.width),
    Format::Stockholm => aligned.to_stockholm(),
  };
  match &args.out {
    Some(path) => write(path, text).wrap_err_with(|| format!("When writing {path:?}"))?,
    None => print!("{text}"),
  }
  Ok(())
}
