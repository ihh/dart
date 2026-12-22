//! Maximum expected accuracy decoding of a single pair.
//!
//! Maximises the sum of `P(i ~ j)` over aligned pairs, which is the pairwise
//! case of the decoder a progressive aligner would use. Gaps cost nothing, so
//! the only thing traded off is one match posterior against another.

/// Aligned pairs maximising the summed posterior, as zero-based `(i, j)`.
pub fn decode(match_post: &[Vec<(u32, f32)>], ly: usize) -> Vec<(u32, u32)> {
    let lx = match_post.len();
    let w = ly + 1;
    // 0: diagonal, 1: from above, 2: from the left.
    let mut tb = vec![0u8; (lx + 1) * w];
    let mut prev = vec![0.0f32; w];
    let mut cur = vec![0.0f32; w];
    let mut row = vec![0.0f32; w];
    for i in 1..=lx {
        for v in row.iter_mut() {
            *v = 0.0;
        }
        for &(j, p) in &match_post[i - 1] {
            row[j as usize + 1] = p;
        }
        cur[0] = 0.0;
        tb[i * w] = 1;
        for j in 1..=ly {
            let d = prev[j - 1] + row[j];
            let u = prev[j];
            let l = cur[j - 1];
            if d >= u && d >= l {
                cur[j] = d;
                tb[i * w + j] = 0;
            } else if u >= l {
                cur[j] = u;
                tb[i * w + j] = 1;
            } else {
                cur[j] = l;
                tb[i * w + j] = 2;
            }
        }
        std::mem::swap(&mut prev, &mut cur);
    }
    for j in 1..=ly {
        tb[j] = 2;
    }

    let mut out = Vec::new();
    let (mut i, mut j) = (lx, ly);
    while i > 0 || j > 0 {
        match tb[i * w + j] {
            0 => {
                out.push((i as u32 - 1, j as u32 - 1));
                i -= 1;
                j -= 1;
            }
            1 => i -= 1,
            _ => j -= 1,
        }
    }
    out.reverse();
    out
}

/// Pairs whose posterior exceeds `threshold`. With `threshold >= 0.5` this set
/// is automatically a partial matching, so it needs no decoder.
pub fn threshold(match_post: &[Vec<(u32, f32)>], threshold: f32) -> Vec<(u32, u32)> {
    let mut out = Vec::new();
    for (i, row) in match_post.iter().enumerate() {
        for &(j, p) in row {
            if p > threshold {
                out.push((i as u32, j));
            }
        }
    }
    out
}

/// Sensitivity and positive predictive value of `pred` against `truth`.
pub fn accuracy(pred: &[(u32, u32)], truth: &[(u32, u32)]) -> (f64, f64) {
    use std::collections::HashSet;
    let t: HashSet<(u32, u32)> = truth.iter().copied().collect();
    let hit = pred.iter().filter(|p| t.contains(p)).count();
    let sens = if truth.is_empty() { 0.0 } else { hit as f64 / truth.len() as f64 };
    let ppv = if pred.is_empty() { 0.0 } else { hit as f64 / pred.len() as f64 };
    (sens, ppv)
}
