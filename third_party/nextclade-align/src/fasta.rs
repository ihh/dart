//! Minimal FASTA reading and writing, enough to drive the aligner.

use eyre::{Report, eyre};

/// One FASTA record: its header line without the `>`, and its sequence with
/// whitespace removed.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Record {
  pub header: String,
  pub seq: String,
}

impl Record {
  /// The first whitespace-delimited word of the header, which is the name that
  /// Stockholm and Newick use.
  #[must_use]
  pub fn name(&self) -> &str {
    self.header.split_whitespace().next().unwrap_or(&self.header)
  }
}

/// Read FASTA records from text. Blank lines are skipped; sequence data before
/// the first header is an error.
pub fn parse(text: &str) -> Result<Vec<Record>, Report> {
  let mut out: Vec<Record> = Vec::new();
  for line in text.lines() {
    let line = line.trim();
    if let Some(header) = line.strip_prefix('>') {
      out.push(Record {
        header: header.to_owned(),
        seq: String::new(),
      });
    } else if !line.is_empty() {
      out
        .last_mut()
        .ok_or_else(|| eyre!("FASTA: sequence data before the first header"))?
        .seq
        .push_str(line);
    }
  }
  Ok(out)
}

/// Write one record, wrapping the sequence at `width` columns (0 for one line).
pub fn write_record(out: &mut String, header: &str, seq: &str, width: usize) {
  out.push('>');
  out.push_str(header);
  out.push('\n');
  if width == 0 || seq.len() <= width {
    out.push_str(seq);
    out.push('\n');
  } else {
    for chunk in seq.as_bytes().chunks(width) {
      out.push_str(std::str::from_utf8(chunk).unwrap_or(""));
      out.push('\n');
    }
  }
}
