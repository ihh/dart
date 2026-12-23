//! Nextclade's pairwise aligner, extracted.
//!
//! A banded seed-and-extend aligner for viral genomes: it anchors on exact
//! k-mer matches, chains them, and fills an affine-gap band around the chain,
//! with gap-open penalties that depend on whether a reference position is
//! inside a coding sequence and in frame. `align_nuc` aligns nucleotides and
//! `align_aa` aligns amino acids; both return a reference-anchored alignment
//! with insertions reported separately rather than placed in the reference.
//!
//! The code under `align/` and `alphabet/` is Nextclade's, unchanged. See
//! `README.md` for what was left out and why.

pub mod align;
pub mod fasta;
pub mod alphabet;
pub mod gene;
pub mod pipeline;
pub mod translate;
pub mod utils;

#[cfg(feature = "wasm")]
pub mod wasm;
