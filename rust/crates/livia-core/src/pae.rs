//! Zero-DOM streaming byte-level PAE JSON parser for AlphaFold 3, ColabFold,
//! Boltz, Protenix-v2, AlphaFold DB, and generic PAE JSON files.
//!
//! Avoids UTF-16 string conversion, full JSON AST allocation, and parsing of
//! unused heavy fields (`contact_probs`, `token_pair_pde`, `atom_chain_ids`,
//! `token_res_ids`). On a 221 MB AF3 `full_data_0.json` (4,969 aa 9-mer),
//! this skips ~110 MB of `contact_probs` at memory bandwidth speed and writes
//! `pae` directly into a flat `Vec<f32>`.

use std::collections::HashMap;

#[derive(Clone, Debug)]
pub struct ParsedPaeJson {
    pub dim: usize,
    pub pae: Vec<f32>,
    pub chain_names: Vec<String>,
    pub chain_sizes: Vec<u32>,
    pub token_count: usize,
    pub slim_json: String,
}

const POW10_INV: [f64; 10] = [
    1.0,
    1e-1,
    1e-2,
    1e-3,
    1e-4,
    1e-5,
    1e-6,
    1e-7,
    1e-8,
    1e-9,
];

const POW10_INV_F32: [f32; 10] = [
    1.0,
    1e-1,
    1e-2,
    1e-3,
    1e-4,
    1e-5,
    1e-6,
    1e-7,
    1e-8,
    1e-9,
];

#[inline]
fn skip_ws(bytes: &[u8], mut i: usize) -> usize {
    let n = bytes.len();
    while i < n && matches!(bytes[i], b' ' | b'\t' | b'\n' | b'\r') {
        i += 1;
    }
    i
}

/// Parse a JSON string starting at opening `"` (`bytes[i] == b'"'`).
/// Returns `(raw_inner_slice, next_pos_after_closing_quote)`.
#[inline]
fn scan_json_string(bytes: &[u8], mut i: usize) -> Option<(&[u8], usize)> {
    let n = bytes.len();
    if i >= n || bytes[i] != b'"' {
        return None;
    }
    i += 1;
    let start = i;
    while i < n {
        let b = bytes[i];
        if b == b'"' {
            return Some((&bytes[start..i], i + 1));
        }
        if b == b'\\' {
            i += 2;
        } else {
            i += 1;
        }
    }
    None
}

/// Fast RFC-8259 JSON value skipper starting at `i` (after whitespace).
/// Returns the byte index immediately past the value.
fn skip_json_value(bytes: &[u8], i: usize) -> Option<usize> {
    let n = bytes.len();
    let i = skip_ws(bytes, i);
    if i >= n {
        return None;
    }
    match bytes[i] {
        b'"' => scan_json_string(bytes, i).map(|(_, next)| next),
        b'[' | b'{' => {
            let mut pos = i + 1;
            let mut depth: i32 = 1;
            while pos < n && depth > 0 {
                let b = bytes[pos];
                if b == b'"' {
                    pos += 1;
                    while pos < n {
                        let sb = bytes[pos];
                        if sb == b'"' {
                            pos += 1;
                            break;
                        }
                        if sb == b'\\' {
                            pos += 2;
                        } else {
                            pos += 1;
                        }
                    }
                    continue;
                }
                if b == b'[' || b == b'{' {
                    depth += 1;
                } else if b == b']' || b == b'}' {
                    depth -= 1;
                }
                pos += 1;
            }
            if depth == 0 {
                Some(pos)
            } else {
                None
            }
        }
        _ => {
            // Number, true, false, null
            let mut pos = i;
            while pos < n
                && !matches!(
                    bytes[pos],
                    b',' | b']' | b'}' | b' ' | b'\t' | b'\n' | b'\r'
                )
            {
                pos += 1;
            }
            if pos > i {
                Some(pos)
            } else {
                None
            }
        }
    }
}

/// Fast ASCII float parser specialized for PAE / pLDDT JSON arrays.
#[inline]
pub fn parse_fast_f64_at(bytes: &[u8], mut i: usize) -> Option<(f64, usize)> {
    let n = bytes.len();
    if i >= n {
        return None;
    }
    let neg = if bytes[i] == b'-' {
        i += 1;
        true
    } else if bytes[i] == b'+' {
        i += 1;
        false
    } else {
        false
    };

    let start_digits = i;
    let mut int_part: u64 = 0;
    let mut int_digits: u32 = 0;
    while i < n && bytes[i].is_ascii_digit() {
        if int_digits < 18 {
            int_part = int_part * 10 + (bytes[i] - b'0') as u64;
        }
        int_digits += 1;
        i += 1;
    }

    let mut frac_part: u64 = 0;
    let mut frac_digits: usize = 0;
    if i < n && bytes[i] == b'.' {
        i += 1;
        while i < n && bytes[i].is_ascii_digit() {
            if frac_digits < 9 {
                frac_part = frac_part * 10 + (bytes[i] - b'0') as u64;
                frac_digits += 1;
            }
            i += 1;
        }
    }

    if i == start_digits || (int_digits == 0 && frac_digits == 0) {
        return None;
    }

    let mut val = if int_digits <= 18 {
        (int_part as f64) + (frac_part as f64) * POW10_INV[frac_digits]
    } else {
        // Extremely rare overflow fallback
        let slice_start = if neg { start_digits - 1 } else { start_digits };
        let mut end = i;
        if end < n && (bytes[end] == b'e' || bytes[end] == b'E') {
            end += 1;
            if end < n && (bytes[end] == b'-' || bytes[end] == b'+') {
                end += 1;
            }
            while end < n && bytes[end].is_ascii_digit() {
                end += 1;
            }
        }
        let s = core::str::from_utf8(&bytes[slice_start..end]).ok()?;
        return s.parse::<f64>().ok().map(|v| (v, end));
    };

    if i < n && (bytes[i] == b'e' || bytes[i] == b'E') {
        i += 1;
        let exp_neg = if i < n && bytes[i] == b'-' {
            i += 1;
            true
        } else if i < n && bytes[i] == b'+' {
            i += 1;
            false
        } else {
            false
        };
        let mut exp: i32 = 0;
        while i < n && bytes[i].is_ascii_digit() {
            exp = exp.saturating_mul(10).saturating_add((bytes[i] - b'0') as i32);
            i += 1;
        }
        if exp_neg {
            exp = -exp;
        }
        val *= 10.0_f64.powi(exp);
    }

    if neg {
        val = -val;
    }
    Some((val, i))
}

/// Parse a 2D `[[...], ...]` or flat 1D `[...]` square PAE matrix starting at `[`.
/// Returns `(vals, dim, next_pos_after_closing_bracket)`.
fn parse_pae_array(bytes: &[u8], start: usize) -> Option<(Vec<f32>, usize, usize)> {
    let n = bytes.len();
    let mut i = skip_ws(bytes, start);
    if i >= n || bytes[i] != b'[' {
        return None;
    }

    let mut depth: i32 = 0;
    let mut first_row_len: usize = 0;
    let mut cur_row_len: usize = 0;
    let mut vals: Vec<f32> = Vec::with_capacity(4096);

    while i < n {
        let b = bytes[i];
        match b {
            b'0'..=b'9' => {
                // Fast inline path for common non-negative PAE values like `12.34` or `0.8`
                let mut int_part: u32 = (b - b'0') as u32;
                i += 1;
                while i < n && bytes[i].is_ascii_digit() {
                    int_part = int_part.wrapping_mul(10).wrapping_add((bytes[i] - b'0') as u32);
                    i += 1;
                }
                let mut v = int_part as f32;
                if i < n && bytes[i] == b'.' {
                    i += 1;
                    let mut frac: u32 = 0;
                    let mut fd: usize = 0;
                    while i < n && bytes[i].is_ascii_digit() {
                        if fd < 9 {
                            frac = frac * 10 + (bytes[i] - b'0') as u32;
                            fd += 1;
                        }
                        i += 1;
                    }
                    v += (frac as f32) * POW10_INV_F32[fd];
                }
                if i < n && (bytes[i] == b'e' || bytes[i] == b'E') {
                    i += 1;
                    let exp_neg = if i < n && bytes[i] == b'-' {
                        i += 1;
                        true
                    } else if i < n && bytes[i] == b'+' {
                        i += 1;
                        false
                    } else {
                        false
                    };
                    let mut exp: i32 = 0;
                    while i < n && bytes[i].is_ascii_digit() {
                        exp = exp.saturating_mul(10).saturating_add((bytes[i] - b'0') as i32);
                        i += 1;
                    }
                    if exp_neg {
                        exp = -exp;
                    }
                    v = ((v as f64) * 10.0_f64.powi(exp)) as f32;
                }
                vals.push(v);
                cur_row_len += 1;
            }
            b',' | b' ' | b'\n' | b'\r' | b'\t' => {
                i += 1;
            }
            b'[' => {
                depth += 1;
                if depth == 2 {
                    cur_row_len = 0;
                }
                i += 1;
            }
            b']' => {
                if depth == 2 && first_row_len == 0 && cur_row_len > 0 {
                    first_row_len = cur_row_len;
                    // Every JSON number occupies >= 2 bytes (digit + delimiter), so a valid matrix
                    // cannot contain more than bytes.len() / 2 elements. Cap pre-allocation to
                    // prevent small crafted JSONs from triggering multi-GB OOM aborts.
                    const MAX_PAE_ELEMENTS: usize = 400_000_000;
                    let max_possible = bytes.len() / 2;
                    let need = first_row_len
                        .checked_mul(first_row_len)
                        .unwrap_or(usize::MAX)
                        .min(max_possible)
                        .min(MAX_PAE_ELEMENTS);
                    if need > vals.capacity() {
                        if vals.try_reserve_exact(need - vals.len()).is_err() {
                            return None;
                        }
                    }
                }
                depth -= 1;
                i += 1;
                if depth == 0 {
                    break;
                }
            }
            b'-' | b'+' => {
                if let Some((v, next_i)) = parse_fast_f64_at(bytes, i) {
                    vals.push(v as f32);
                    cur_row_len += 1;
                    i = next_i;
                } else {
                    i += 1;
                }
            }
            _ => {
                if bytes[i..].starts_with(b"null") {
                    vals.push(31.0);
                    cur_row_len += 1;
                    i += 4;
                } else if bytes[i..].starts_with(b"NaN") {
                    vals.push(31.0);
                    cur_row_len += 1;
                    i += 3;
                } else {
                    // Unexpected token inside PAE array -> abort cleanly
                    let end = skip_json_value(bytes, start)?;
                    return Some((Vec::new(), 0, end));
                }
            }
        }
    }

    if depth != 0 {
        return None;
    }
    if vals.is_empty() {
        return Some((vals, 0, i));
    }
    let dim = if first_row_len > 0 {
        if first_row_len.checked_mul(first_row_len) == Some(vals.len()) {
            first_row_len
        } else {
            return Some((Vec::new(), 0, i));
        }
    } else {
        let r = (vals.len() as f64).sqrt().round() as usize;
        if r > 0 && r.checked_mul(r) == Some(vals.len()) {
            r
        } else {
            return Some((Vec::new(), 0, i));
        }
    };
    Some((vals, dim, i))
}

/// Stream-parse `"token_chain_ids": ["A","A",...]` into insertion-ordered `(names, sizes, total)`.
fn parse_token_chain_ids(
    bytes: &[u8],
    start: usize,
) -> Option<(Vec<String>, Vec<u32>, usize, usize)> {
    let n = bytes.len();
    let mut i = skip_ws(bytes, start);
    if i >= n || bytes[i] != b'[' {
        return None;
    }
    i += 1;
    let mut names: Vec<String> = Vec::new();
    let mut sizes: Vec<u32> = Vec::new();
    let mut idx_map: HashMap<String, usize> = HashMap::new();
    let mut total: usize = 0;

    // Fast cache for the common contiguous run case (`"A","A","A",...`)
    let mut last_idx: Option<usize> = None;

    while i < n {
        i = skip_ws(bytes, i);
        if i >= n {
            return None;
        }
        match bytes[i] {
            b']' => return Some((names, sizes, total, i + 1)),
            b',' => i += 1,
            b'"' => {
                let (raw, next_i) = scan_json_string(bytes, i)?;
                i = next_i;
                total += 1;
                if let Some(li) = last_idx {
                    if names[li].as_bytes() == raw {
                        sizes[li] += 1;
                        continue;
                    }
                }
                let s = core::str::from_utf8(raw).ok()?;
                if let Some(&idx) = idx_map.get(s) {
                    sizes[idx] += 1;
                    last_idx = Some(idx);
                } else {
                    let idx = names.len();
                    let owned = s.to_string();
                    names.push(owned.clone());
                    sizes.push(1);
                    idx_map.insert(owned, idx);
                    last_idx = Some(idx);
                }
            }
            _ => {
                // Non-string entry -> fall back by skipping remainder
                let end = skip_json_value(bytes, start)?;
                return Some((Vec::new(), Vec::new(), 0, end));
            }
        }
    }
    None
}

/// Stream-compute mean of a flat numeric JSON array (`"atom_plddts": [...]`) without allocating.
fn parse_float_array_mean(bytes: &[u8], start: usize) -> Option<(Option<f64>, usize)> {
    let n = bytes.len();
    let mut i = skip_ws(bytes, start);
    if i >= n || bytes[i] != b'[' {
        return None;
    }
    i += 1;
    let mut sum: f64 = 0.0;
    let mut count: usize = 0;
    while i < n {
        let b = bytes[i];
        match b {
            b'0'..=b'9' | b'-' | b'+' => {
                let (v, next_i) = parse_fast_f64_at(bytes, i)?;
                sum += v;
                count += 1;
                i = next_i;
            }
            b',' | b' ' | b'\n' | b'\r' | b'\t' => i += 1,
            b']' => {
                let mean = if count > 0 { Some(sum / count as f64) } else { None };
                return Some((mean, i + 1));
            }
            _ => {
                let end = skip_json_value(bytes, start)?;
                return Some((None, end));
            }
        }
    }
    None
}

#[inline]
fn pae_key_priority(key: &[u8]) -> Option<u8> {
    match key {
        b"pae" => Some(0),
        b"predicted_aligned_error" => Some(1),
        b"pae_matrix" => Some(2),
        b"predicted_aligned_error_matrix" => Some(3),
        b"token_pair_pae" => Some(4),
        b"pde" => Some(5),
        _ => None,
    }
}

#[inline]
fn is_discard_heavy_key(key: &[u8]) -> bool {
    matches!(
        key,
        b"contact_probs" | b"token_pair_pde" | b"token_res_ids" | b"atom_chain_ids"
    )
}

/// Parse a raw UTF-8 PAE JSON buffer directly into a flat `f32` PAE matrix + slim metadata JSON.
/// Returns `None` if no valid square PAE matrix is found.
pub fn parse_pae_json_bytes(mut bytes: &[u8]) -> Option<ParsedPaeJson> {
    if bytes.starts_with(&[0xEF, 0xBB, 0xBF]) {
        bytes = &bytes[3..];
    }
    let n = bytes.len();
    let mut i = skip_ws(bytes, 0);
    if i >= n {
        return None;
    }

    // Case 1: Top-level array `[{ "predicted_aligned_error": [[...]] }]` (AlphaFold DB)
    if bytes[i] == b'[' {
        i = skip_ws(bytes, i + 1);
        if i >= n || bytes[i] != b'{' {
            return None;
        }
        let mut inner = parse_object_bytes(bytes, i)?;
        inner.slim_json = "[]".to_string();
        return Some(inner);
    }

    // Case 2: Top-level object `{ ... }`
    if bytes[i] == b'{' {
        return parse_object_bytes(bytes, i);
    }

    None
}

fn parse_object_bytes(bytes: &[u8], start: usize) -> Option<ParsedPaeJson> {
    let n = bytes.len();
    let mut i = start + 1;

    let mut best_pae: Option<(Vec<f32>, usize)> = None;
    let mut best_prio: u8 = u8::MAX;
    let mut chain_names: Vec<String> = Vec::new();
    let mut chain_sizes: Vec<u32> = Vec::new();
    let mut token_count: usize = 0;
    let mut atom_plddt_mean: Option<f64> = None;
    let mut has_explicit_avg_plddt = false;

    let mut slim = Vec::<u8>::with_capacity(1024);
    slim.push(b'{');
    let mut slim_has_field = false;

    loop {
        i = skip_ws(bytes, i);
        if i >= n {
            break;
        }
        if bytes[i] == b'}' {
            break;
        }
        if bytes[i] == b',' {
            i += 1;
            continue;
        }
        if bytes[i] != b'"' {
            return None;
        }
        let key_start = i;
        let (key, after_key) = scan_json_string(bytes, i)?;
        let key_end = after_key;
        i = skip_ws(bytes, after_key);
        if i >= n || bytes[i] != b':' {
            return None;
        }
        i = skip_ws(bytes, i + 1);
        if i >= n {
            return None;
        }

        if let Some(prio) = pae_key_priority(key) {
            if prio < best_prio && bytes[i] == b'[' {
                let (vals, dim, next_i) = parse_pae_array(bytes, i)?;
                if dim > 0 && vals.len() == dim * dim {
                    best_pae = Some((vals, dim));
                    best_prio = prio;
                }
                i = next_i;
            } else {
                i = skip_json_value(bytes, i)?;
            }
            continue;
        }

        if is_discard_heavy_key(key) {
            i = skip_json_value(bytes, i)?;
            continue;
        }

        if key == b"token_chain_ids" && bytes[i] == b'[' {
            let (cn, cs, tc, next_i) = parse_token_chain_ids(bytes, i)?;
            if tc > 0 {
                chain_names = cn;
                chain_sizes = cs;
                token_count = tc;
            }
            i = next_i;
            continue;
        }

        if key == b"atom_plddts" && bytes[i] == b'[' {
            let (mean, next_i) = parse_float_array_mean(bytes, i)?;
            if mean.is_some() {
                atom_plddt_mean = mean;
            }
            i = next_i;
            continue;
        }

        if key == b"avg_plddt" {
            has_explicit_avg_plddt = true;
        }

        let val_start = i;
        let val_end = skip_json_value(bytes, i)?;
        if slim_has_field {
            slim.push(b',');
        }
        slim.extend_from_slice(&bytes[key_start..key_end]);
        slim.push(b':');
        slim.extend_from_slice(&bytes[val_start..val_end]);
        slim_has_field = true;
        i = val_end;
    }

    let (pae, dim) = best_pae?;
    if !has_explicit_avg_plddt {
        if let Some(m) = atom_plddt_mean {
            if slim_has_field {
                slim.push(b',');
            }
            let s = format!("\"avg_plddt\":{m}");
            slim.extend_from_slice(s.as_bytes());
        }
    }
    slim.push(b'}');
    let slim_json = String::from_utf8(slim).unwrap_or_else(|_| "{}".to_string());

    Some(ParsedPaeJson {
        dim,
        pae,
        chain_names,
        chain_sizes,
        token_count,
        slim_json,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_af3_object_skips_contact_probs_and_extracts_meta() {
        let json = br#"{
            "atom_chain_ids": ["A", "A", "B"],
            "atom_plddts": [80.0, 90.0, 100.0],
            "contact_probs": [[1.0, 0.2, 0.0], [0.2, 1.0, 0.1], [0.0, 0.1, 1.0]],
            "pae": [[0.5, 1.25, 25.0], [1.5, 0.5, 24.5], [26.0, 23.0, 0.25]],
            "token_chain_ids": ["A", "A", "B"],
            "token_res_ids": [1, 2, 1],
            "iptm": 0.72,
            "ptm": 0.81
        }"#;
        let r = parse_pae_json_bytes(json).expect("should parse");
        assert_eq!(r.dim, 3);
        assert_eq!(r.pae.len(), 9);
        assert!((r.pae[1] - 1.25).abs() < 1e-6);
        assert!((r.pae[8] - 0.25).abs() < 1e-6);
        assert_eq!(r.chain_names, vec!["A", "B"]);
        assert_eq!(r.chain_sizes, vec![2, 1]);
        assert_eq!(r.token_count, 3);
        assert!(r.slim_json.contains("\"iptm\":0.72"));
        assert!(r.slim_json.contains("\"avg_plddt\":90"));
        assert!(!r.slim_json.contains("contact_probs"));
    }

    #[test]
    fn test_afdb_top_level_array_and_flat_pae() {
        let afdb = br#"[{"predicted_aligned_error": [[0, 2.5], [3.5, 0]], "max_predicted_aligned_error": 31.75}]"#;
        let r = parse_pae_json_bytes(afdb).expect("afdb");
        assert_eq!(r.dim, 2);
        assert_eq!(r.pae, vec![0.0, 2.5, 3.5, 0.0]);
        assert_eq!(r.slim_json, "[]");

        let flat = br#"{"pde": [9,9,9,9], "pae": [0.1, 2.0, 3.0, 0.2], "ptm": 0.5}"#;
        let rf = parse_pae_json_bytes(flat).expect("flat priority");
        assert_eq!(rf.dim, 2);
        assert!((rf.pae[0] - 0.1).abs() < 1e-6);
        assert!(rf.slim_json.contains("\"ptm\":0.5"));
    }

    #[test]
    fn test_malformed_wide_single_row_does_not_oom() {
        // 50,000-element single row (~100 KB): naive first_row_len^2 prealloc would request 10 GB.
        let mut payload = Vec::with_capacity(110_000);
        payload.extend_from_slice(br#"{"pae":[["#);
        for i in 0..50_000 {
            if i > 0 {
                payload.push(b',');
            }
            payload.push(b'0');
        }
        payload.extend_from_slice(br#"]]}"#);
        let parsed = parse_pae_json_bytes(&payload);
        assert!(parsed.is_none());
    }
}
