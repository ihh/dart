//! Just enough GenBank parsing to recover CDS coordinates.

/// Codon-position annotation of a genome: for each position, the set of codon
/// positions it occupies, as a bitmask over `{1, 2, 4}`. Zero means no CDS
/// covers it. Overlapping reading frames give a position more than one bit.
pub struct Annotation {
    pub accession: String,
    pub length: usize,
    pub frames: Vec<u8>,
    pub n_cds: usize,
}

fn parse_ranges(spec: &str) -> Option<(Vec<(usize, usize)>, bool)> {
    let complement = spec.contains("complement(");
    let mut cleaned = spec.to_string();
    for pat in ["join(", "complement(", "order("] {
        cleaned = cleaned.replace(pat, "");
    }
    cleaned = cleaned.replace(')', "");
    let mut out = Vec::new();
    for part in cleaned.split(',') {
        let part = part.trim().replace('<', "").replace('>', "");
        if part.is_empty() {
            continue;
        }
        let (a, b) = match part.split_once("..") {
            Some((a, b)) => (a, b),
            None => (part.as_str(), part.as_str()),
        };
        let a: usize = a.trim().parse().ok()?;
        let b: usize = b.trim().parse().ok()?;
        out.push((a, b));
    }
    if out.is_empty() {
        None
    } else {
        Some((out, complement))
    }
}

/// Parse a GenBank flat file, keeping forward-strand CDS features.
pub fn read(path: &str) -> std::io::Result<Annotation> {
    let text = std::fs::read_to_string(path)?;
    let lines: Vec<&str> = text.lines().collect();
    let mut accession = String::new();
    let mut length = 0usize;
    for l in &lines {
        if l.starts_with("LOCUS") {
            let f: Vec<&str> = l.split_whitespace().collect();
            if f.len() > 2 {
                accession = f[1].to_string();
                length = f[2].parse().unwrap_or(0);
            }
        }
    }
    let mut frames = vec![0u8; length];
    let mut n_cds = 0usize;
    let mut k = 0usize;
    while k < lines.len() {
        let l = lines[k];
        if l.len() > 21 && l.starts_with("     CDS ") {
            let mut spec = l[21..].trim().to_string();
            // Continuation lines of the location are indented further and carry
            // no qualifier.
            let mut m = k + 1;
            while m < lines.len() {
                let c = lines[m];
                if c.len() > 21 && c[..21].trim().is_empty() && !c[21..].trim_start().starts_with('/')
                {
                    spec.push_str(c[21..].trim());
                    m += 1;
                } else {
                    break;
                }
            }
            if let Some((ranges, complement)) = parse_ranges(&spec) {
                if !complement {
                    n_cds += 1;
                    let mut pos = 0usize;
                    for (a, b) in ranges {
                        for p in a..=b {
                            if p >= 1 && p <= length {
                                frames[p - 1] |= 1u8 << (pos % 3);
                            }
                            pos += 1;
                        }
                    }
                }
            }
            k = m;
        } else {
            k += 1;
        }
    }
    Ok(Annotation { accession, length, frames, n_cds })
}
