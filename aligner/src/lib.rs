//! A codon-aware pair HMM: a gene finder and a pairwise nucleotide aligner in
//! one pass over a pair of fully observed genomes.
//!
//! See `README.md` for the model, the emission factorisation and the measured
//! accuracy.

pub mod alphabet;
pub mod dp;
pub mod emit;
pub mod fasta;
pub mod genbank;
pub mod mea;
pub mod params;
pub mod reference;
pub mod sim;
pub mod states;
pub mod subst;
pub mod train;
