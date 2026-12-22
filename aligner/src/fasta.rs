//! Minimal multi-FASTA reading.

pub struct Record {
    pub name: String,
    pub seq: Vec<u8>,
}

pub fn read(path: &str) -> std::io::Result<Vec<Record>> {
    let text = std::fs::read_to_string(path)?;
    let mut out: Vec<Record> = Vec::new();
    for line in text.lines() {
        if let Some(h) = line.strip_prefix('>') {
            let name = h.split_whitespace().next().unwrap_or("").to_string();
            out.push(Record { name, seq: Vec::new() });
        } else if let Some(last) = out.last_mut() {
            last.seq.extend(line.trim().bytes());
        }
    }
    Ok(out)
}
