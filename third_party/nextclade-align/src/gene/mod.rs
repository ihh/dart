//! A minimal CDS annotation, carrying what the aligner's codon-aware gap
//! penalties read: the nucleotide range of each coding segment and the strand
//! it is read on.
//!
//! Nextclade's own `gene` module builds this from GFF3 through a feature
//! graph, with mature proteins, circular-genome landmarks, splice wrapping and
//! GFF attributes. `get_gap_open_close_scores_codon_aware` uses none of that:
//! it walks `iter_cdses()`, and from each segment reads `range` and `strand`.
//! This module provides that and no more, so the crate does not carry the GFF
//! reader, the feature graph or the coordinate-space newtypes.

// Submodules re-export these types at the paths Nextclade's own tree uses, so
// the copied files under `align/` are unchanged from upstream and can be
// diffed against it.
pub mod gene;
pub mod gene_map;

use serde::{Deserialize, Serialize};

/// Which strand a coding segment is read on.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum GeneStrand {
  /// Forward (sense) strand, read 5' to 3'.
  #[serde(rename = "+")]
  #[default]
  Forward,
  /// Reverse (antisense) strand, read 3' to 5'.
  #[serde(rename = "-")]
  Reverse,
}

impl GeneStrand {
  #[must_use]
  pub const fn inverted(self) -> Self {
    match self {
      Self::Forward => Self::Reverse,
      Self::Reverse => Self::Forward,
    }
  }
}

/// A half-open nucleotide range in reference coordinates, 0-based.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct NucRange {
  pub begin: usize,
  pub end: usize,
}

impl NucRange {
  #[must_use]
  pub const fn new(begin: usize, end: usize) -> Self {
    Self { begin, end }
  }

  #[must_use]
  pub const fn to_std(self) -> std::ops::Range<usize> {
    self.begin..self.end
  }

  #[must_use]
  pub const fn len(self) -> usize {
    self.end.saturating_sub(self.begin)
  }

  #[must_use]
  pub const fn is_empty(self) -> bool {
    self.end <= self.begin
  }
}

/// One coding segment. A CDS has more than one when it is spliced, or when a
/// ribosomal slippage splits it.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct CdsSegment {
  pub range: NucRange,
  pub strand: GeneStrand,
}

impl CdsSegment {
  #[must_use]
  pub const fn new(begin: usize, end: usize, strand: GeneStrand) -> Self {
    Self {
      range: NucRange::new(begin, end),
      strand,
    }
  }
}

/// A coding sequence: its name, and the segments that compose it in order.
#[derive(Clone, Debug, PartialEq, Eq, Default, Serialize, Deserialize)]
pub struct Cds {
  pub name: String,
  pub segments: Vec<CdsSegment>,
}

impl Cds {
  #[must_use]
  pub fn new(name: impl Into<String>, segments: Vec<CdsSegment>) -> Self {
    Self {
      name: name.into(),
      segments,
    }
  }

  /// A single-segment CDS on the forward strand.
  #[must_use]
  pub fn forward(name: impl Into<String>, begin: usize, end: usize) -> Self {
    Self::new(name, vec![CdsSegment::new(begin, end, GeneStrand::Forward)])
  }

  /// A single-segment CDS on the reverse strand.
  #[must_use]
  pub fn reverse(name: impl Into<String>, begin: usize, end: usize) -> Self {
    Self::new(name, vec![CdsSegment::new(begin, end, GeneStrand::Reverse)])
  }
}

/// The coding sequences of a reference.
#[derive(Clone, Debug, PartialEq, Eq, Default, Serialize, Deserialize)]
pub struct GeneMap {
  pub cdses: Vec<Cds>,
}

impl GeneMap {
  /// An empty map. Alignment is then codon-blind, which is what
  /// `get_gap_open_close_scores_flat` gives directly.
  #[must_use]
  pub fn new() -> Self {
    Self::default()
  }

  #[must_use]
  pub fn from_cdses(cdses: Vec<Cds>) -> Self {
    Self { cdses }
  }

  pub fn iter_cdses(&self) -> impl Iterator<Item = &Cds> + '_ {
    self.cdses.iter()
  }

  #[must_use]
  pub fn is_empty(&self) -> bool {
    self.cdses.is_empty()
  }

  #[must_use]
  pub fn len(&self) -> usize {
    self.cdses.len()
  }
}

// ---------------------------------------------------------------------------
// GFF3

use eyre::{Report, eyre};
use std::str::FromStr;

impl GeneMap {
  /// Read coding sequences from GFF3 text.
  ///
  /// Rows whose type is `CDS` are taken; everything else, including comments
  /// and directives, is skipped. GFF3 coordinates are 1-based and inclusive
  /// and are converted to the 0-based half-open ranges the aligner uses.
  ///
  /// Rows that share an `ID` become segments of one CDS, in the order they
  /// appear, which is how GFF3 writes a feature with several locations: a
  /// spliced CDS, or a ribosomal slippage. `Parent`, then `Name`, stand in
  /// where there is no `ID`. `Name` comes last because GFF3 does not require
  /// it to be unique, and two CDSes of one gene -- the products of RNA
  /// editing, or an ORF1a inside an ORF1ab -- share it. Grouping those
  /// together would run one CDS's reading frame on into the next.
  ///
  /// This reads what the gap-penalty code needs. Nextclade's own reader builds
  /// a feature graph and carries phase, frame, mature proteins and
  /// circular-genome wrapping; none of that reaches the aligner.
  pub fn from_gff3_str(text: &str) -> Result<Self, Report> {
    // Keyed by the grouping key, which is not the display name: see below.
    let mut order: Vec<String> = Vec::new();
    let mut by_key: std::collections::HashMap<String, (String, Vec<CdsSegment>)> = std::collections::HashMap::new();

    for (lineno, line) in text.lines().enumerate() {
      let line = line.trim_end();
      if line.is_empty() || line.starts_with('#') {
        continue;
      }
      let cols: Vec<&str> = line.split('\t').collect();
      if cols.len() < 9 {
        continue;
      }
      if !cols[2].eq_ignore_ascii_case("CDS") {
        continue;
      }

      let start: usize = cols[3]
        .parse()
        .map_err(|_| eyre!("GFF3 line {}: cannot read start '{}'", lineno + 1, cols[3]))?;
      let end: usize = cols[4]
        .parse()
        .map_err(|_| eyre!("GFF3 line {}: cannot read end '{}'", lineno + 1, cols[4]))?;
      if start == 0 {
        return Err(eyre!("GFF3 line {}: start is 0, but GFF3 is 1-based", lineno + 1));
      }
      if end < start {
        return Err(eyre!("GFF3 line {}: end {end} is before start {start}", lineno + 1));
      }

      let strand = match cols[6] {
        "+" => GeneStrand::Forward,
        "-" => GeneStrand::Reverse,
        other => return Err(eyre!("GFF3 line {}: unknown strand '{other}'", lineno + 1)),
      };

      let attrs = cols[8];
      let attribute = |wanted: &str| {
        attrs.split(';').find_map(|kv| {
          let (k, v) = kv.split_once('=')?;
          (k.trim() == wanted).then(|| v.trim().to_owned())
        })
      };
      let key = ["ID", "Parent", "Name"]
        .iter()
        .find_map(|k| attribute(k))
        .unwrap_or_else(|| format!("CDS_{}", lineno + 1));
      // The CDS is named for display and for the aligner's messages; it is
      // grouped by `key`, which is not the same thing.
      let name = attribute("Name").unwrap_or_else(|| key.clone());

      if !by_key.contains_key(&key) {
        order.push(key.clone());
      }
      by_key
        .entry(key)
        .or_insert_with(|| (name, Vec::new()))
        .1
        // GFF3 is 1-based inclusive; the aligner wants 0-based half-open.
        .push(CdsSegment::new(start - 1, end, strand));
    }

    Ok(Self::from_cdses(
      order
        .into_iter()
        .filter_map(|key| {
          let (name, segments) = by_key.remove(&key)?;
          Some(Cds::new(name, segments))
        })
        .collect(),
    ))
  }
}

impl FromStr for GeneMap {
  type Err = Report;
  fn from_str(text: &str) -> Result<Self, Self::Err> {
    Self::from_gff3_str(text)
  }
}

#[cfg(test)]
mod tests {
  use super::*;

  fn spans(cds: &Cds) -> Vec<(usize, usize, GeneStrand)> {
    cds
      .segments
      .iter()
      .map(|s| (s.range.begin, s.range.end, s.strand))
      .collect()
  }

  #[test]
  fn reads_cds_rows_and_converts_to_zero_based_half_open() {
    let map = GeneMap::from_gff3_str(
      "##gff-version 3\n\
       chr\tsrc\tgene\t1\t99\t.\t+\t0\tID=gene-1\n\
       chr\tsrc\tCDS\t10\t21\t.\t+\t0\tID=cds-1;Name=A\n",
    )
    .unwrap();
    assert_eq!(map.len(), 1);
    let cds = map.iter_cdses().next().unwrap();
    assert_eq!(cds.name, "A");
    assert_eq!(spans(cds), vec![(9, 21, GeneStrand::Forward)]);
  }

  #[test]
  fn rows_sharing_an_id_become_segments_of_one_cds() {
    let map = GeneMap::from_gff3_str(
      "chr\tsrc\tCDS\t1\t9\t.\t+\t0\tID=cds-1;Name=ORF1ab\n\
       chr\tsrc\tCDS\t9\t18\t.\t+\t0\tID=cds-1;Name=ORF1ab\n",
    )
    .unwrap();
    assert_eq!(map.len(), 1);
    assert_eq!(
      spans(map.iter_cdses().next().unwrap()),
      vec![(0, 9, GeneStrand::Forward), (8, 18, GeneStrand::Forward)]
    );
  }

  #[test]
  fn a_shared_name_does_not_merge_cdses_that_have_their_own_ids() {
    // Ebolavirus writes GP, sGP and ssGP under one gene name; SARS-CoV-2
    // writes ORF1a inside ORF1ab. Merging them would carry one CDS's reading
    // frame on into the next.
    let map = GeneMap::from_gff3_str(
      "chr\tsrc\tCDS\t1\t9\t.\t+\t0\tID=cds-1;Name=GP\n\
       chr\tsrc\tCDS\t1\t21\t.\t+\t0\tID=cds-2;Name=GP\n",
    )
    .unwrap();
    assert_eq!(map.len(), 2);
    let names: Vec<&str> = map.iter_cdses().map(|c| c.name.as_str()).collect();
    assert_eq!(names, vec!["GP", "GP"]);
  }

  #[test]
  fn parent_then_name_stand_in_where_there_is_no_id() {
    let map = GeneMap::from_gff3_str(
      "chr\tsrc\tCDS\t1\t9\t.\t+\t0\tParent=gene-1;Name=A\n\
       chr\tsrc\tCDS\t12\t18\t.\t+\t0\tParent=gene-1;Name=A\n\
       chr\tsrc\tCDS\t21\t27\t.\t+\t0\tName=B\n",
    )
    .unwrap();
    assert_eq!(map.len(), 2);
    assert_eq!(map.iter_cdses().next().unwrap().segments.len(), 2);
  }

  #[test]
  fn reads_the_strand_and_rejects_one_it_does_not_know() {
    let map = GeneMap::from_gff3_str("chr\tsrc\tCDS\t1\t9\t.\t-\t0\tID=cds-1\n").unwrap();
    assert_eq!(
      spans(map.iter_cdses().next().unwrap()),
      vec![(0, 9, GeneStrand::Reverse)]
    );
    assert!(GeneMap::from_gff3_str("chr\tsrc\tCDS\t1\t9\t.\t?\t0\tID=cds-1\n").is_err());
  }

  #[test]
  fn rejects_coordinates_that_cannot_be_right() {
    assert!(GeneMap::from_gff3_str("chr\tsrc\tCDS\t0\t9\t.\t+\t0\tID=c\n").is_err());
    assert!(GeneMap::from_gff3_str("chr\tsrc\tCDS\t9\t1\t.\t+\t0\tID=c\n").is_err());
    assert!(GeneMap::from_gff3_str("chr\tsrc\tCDS\tx\t9\t.\t+\t0\tID=c\n").is_err());
  }

  #[test]
  fn an_annotation_with_no_cds_rows_is_an_empty_map_rather_than_an_error() {
    let map = GeneMap::from_gff3_str("##gff-version 3\nchr\tsrc\tgene\t1\t9\t.\t+\t0\tID=g\n").unwrap();
    assert!(map.is_empty());
  }

  #[test]
  fn keeps_the_order_the_rows_appear_in() {
    let map = GeneMap::from_gff3_str(
      "chr\tsrc\tCDS\t30\t39\t.\t+\t0\tID=c3;Name=C\n\
       chr\tsrc\tCDS\t1\t9\t.\t+\t0\tID=c1;Name=A\n\
       chr\tsrc\tCDS\t12\t18\t.\t+\t0\tID=c2;Name=B\n",
    )
    .unwrap();
    let names: Vec<&str> = map.iter_cdses().map(|c| c.name.as_str()).collect();
    assert_eq!(names, vec!["C", "A", "B"]);
  }
}
