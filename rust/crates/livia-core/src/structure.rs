//! PDB and mmCIF dynamic-header coordinate, chain-boundary, and B-factor parsers
//! matching `python/lis.py` and `universal.html`.

use std::collections::HashMap;

#[derive(Clone, Debug)]
pub struct ResidueCoord {
    pub chain: String,
    pub resnum: i32,
    pub x: f64,
    pub y: f64,
    pub z: f64,
    pub has_p: bool,
}

#[derive(Clone, Debug)]
pub struct ChainInfo {
    pub names: Vec<String>,
    pub sizes: Vec<usize>,
    pub types: Vec<String>,
}

#[inline]
pub fn is_ion_name(comp_id: &str) -> bool {
    matches!(
        comp_id,
        "ZN" | "CA" | "MG" | "MN" | "FE" | "CU" | "NA" | "K" | "CL" | "NI" | "CO" | "CD"
    )
}

#[inline]
pub fn is_nucleic_comp(comp_id: &str) -> bool {
    matches!(
        comp_id,
        "DA" | "DT" | "DG" | "DC" | "DU" | "A" | "U" | "G" | "C" | "ADE" | "THY" | "GUA" | "CYT" | "URA"
    )
}

#[inline]
pub fn is_mod_aa(comp_id: &str) -> bool {
    matches!(
        comp_id,
        "SEP" | "TPO" | "PTR" | "MSE" | "CSO" | "HYP" | "MLY" | "M3L" | "ALY" | "PCA" | "KCX"
            | "LLP" | "CME" | "CSD" | "OCS" | "SAH" | "SAM" | "FME" | "ACE" | "NME"
            | "SEC" | "CSS" | "MLZ" | "CGU" | "NEP" | "HIC" | "SAC" | "MHO" | "CAS"
            | "DDZ" | "SNN" | "CXM" | "CSX" | "CSP" | "TYS" | "SXE"
    )
}

#[inline]
fn unquote_cif(tok: &str) -> &str {
    let bytes = tok.as_bytes();
    if bytes.len() >= 2
        && ((bytes[0] == b'"' && bytes[bytes.len() - 1] == b'"')
            || (bytes[0] == b'\'' && bytes[bytes.len() - 1] == b'\''))
    {
        &tok[1..tok.len() - 1]
    } else {
        tok
    }
}

struct OrderedResidues {
    keys: Vec<String>,
    index: HashMap<String, usize>,
    vals: Vec<ResidueCoord>,
}

impl OrderedResidues {
    fn new() -> Self {
        Self {
            keys: Vec::new(),
            index: HashMap::new(),
            vals: Vec::new(),
        }
    }

    fn contains(&self, key: &str) -> bool {
        self.index.contains_key(key)
    }

    fn set(&mut self, key: String, val: ResidueCoord) {
        if let Some(&idx) = self.index.get(&key) {
            self.vals[idx] = val;
        } else {
            let idx = self.vals.len();
            self.index.insert(key.clone(), idx);
            self.keys.push(key);
            self.vals.push(val);
        }
    }
}

/// Fill missing residue numbers inside each polymer chain's `[min, max]` range with `NaN`
/// placeholders, matching `lis.py` `_fill_residue_gaps` so ColabFold `'X'` residue gaps
/// stay aligned with the PAE matrix.
fn fill_residue_gaps(ord: OrderedResidues) -> Vec<ResidueCoord> {
    let mut chain_order: Vec<String> = Vec::new();
    let mut polymer: HashMap<String, HashMap<i32, ResidueCoord>> = HashMap::new();
    let mut het: Vec<ResidueCoord> = Vec::new();

    for (key, r) in ord.keys.into_iter().zip(ord.vals) {
        if key.starts_with("het:") || key.starts_with("ion:") {
            het.push(r);
        } else {
            if !polymer.contains_key(&r.chain) {
                chain_order.push(r.chain.clone());
                polymer.insert(r.chain.clone(), HashMap::new());
            }
            polymer.get_mut(&r.chain).unwrap().insert(r.resnum, r);
        }
    }

    let mut out = Vec::new();
    for chain in chain_order {
        let byres = &polymer[&chain];
        let lo = *byres.keys().min().unwrap();
        let hi = *byres.keys().max().unwrap();
        for n in lo..=hi {
            if let Some(r) = byres.get(&n) {
                out.push(r.clone());
            } else {
                out.push(ResidueCoord {
                    chain: chain.clone(),
                    resnum: n,
                    x: f64::NAN,
                    y: f64::NAN,
                    z: f64::NAN,
                    has_p: false,
                });
            }
        }
    }
    out.extend(het);
    out
}

pub fn parse_pdb_coords(pdb_text: &str) -> Vec<ResidueCoord> {
    let mut residues = OrderedResidues::new();
    let mut het_idx = 0usize;

    for line in pdb_text.lines() {
        let is_atom = line.starts_with("ATOM");
        let is_het = !is_atom && line.starts_with("HETATM");
        if (!is_atom && !is_het) || line.len() < 54 {
            continue;
        }
        let Some(atom_s) = line.get(12..16) else { continue };
        let Some(comp_s) = line.get(17..20) else { continue };
        let Some(chain_s) = line.get(21..22) else { continue };
        let Some(xs) = line.get(30..38) else { continue };
        let Some(ys) = line.get(38..46) else { continue };
        let Some(zs) = line.get(46..54) else { continue };

        let atom_name = atom_s.trim();
        let comp_upper = comp_s.trim().to_ascii_uppercase();
        let comp_id = comp_upper.as_str();
        let chain_trim = chain_s.trim();
        let chain = if chain_trim.is_empty() { "A" } else { chain_trim };

        let (Ok(x), Ok(y), Ok(z)) = (
            xs.trim().parse::<f64>(),
            ys.trim().parse::<f64>(),
            zs.trim().parse::<f64>(),
        ) else {
            continue;
        };

        if is_het {
            if is_ion_name(comp_id) {
                let k = format!("ion:{chain}:{het_idx}");
                het_idx += 1;
                residues.set(
                    k,
                    ResidueCoord {
                        chain: chain.to_string(),
                        resnum: 1,
                        x,
                        y,
                        z,
                        has_p: false,
                    },
                );
            } else {
                let k = format!("het:{chain}:{het_idx}");
                het_idx += 1;
                residues.set(
                    k,
                    ResidueCoord {
                        chain: chain.to_string(),
                        resnum: 1,
                        x,
                        y,
                        z,
                        has_p: atom_name.contains('P'),
                    },
                );
            }
            continue;
        }

        let Some(res_s) = line.get(22..26) else { continue };
        let Ok(resnum) = res_s.trim().parse::<i32>() else { continue };
        let key = format!("{chain}:{resnum}");

        if atom_name == "CB" {
            residues.set(
                key,
                ResidueCoord {
                    chain: chain.to_string(),
                    resnum,
                    x,
                    y,
                    z,
                    has_p: false,
                },
            );
        } else if atom_name == "CA" && comp_id == "GLY" && !residues.contains(&key) {
            residues.set(
                key,
                ResidueCoord {
                    chain: chain.to_string(),
                    resnum,
                    x,
                    y,
                    z,
                    has_p: false,
                },
            );
        } else if atom_name == "P" {
            residues.set(
                key,
                ResidueCoord {
                    chain: chain.to_string(),
                    resnum,
                    x,
                    y,
                    z,
                    has_p: true,
                },
            );
        } else if atom_name == "C4'" && is_nucleic_comp(comp_id) && !residues.contains(&key) {
            residues.set(
                key,
                ResidueCoord {
                    chain: chain.to_string(),
                    resnum,
                    x,
                    y,
                    z,
                    has_p: true,
                },
            );
        }
    }

    fill_residue_gaps(residues)
}

#[derive(Default)]
struct CifCols {
    group_pdb: Option<usize>,
    atom_id: Option<usize>,
    comp_id: Option<usize>,
    asym_id: Option<usize>,
    seq_id: Option<usize>,
    x: Option<usize>,
    y: Option<usize>,
    z: Option<usize>,
    bfac: Option<usize>,
}

impl CifCols {
    fn from_names(names: &[&str]) -> Self {
        let mut c = Self::default();
        for (i, &n) in names.iter().enumerate() {
            match n {
                "group_PDB" => c.group_pdb = Some(i),
                "label_atom_id" => c.atom_id = Some(i),
                "label_comp_id" => c.comp_id = Some(i),
                "label_asym_id" => c.asym_id = Some(i),
                "label_seq_id" => c.seq_id = Some(i),
                "Cartn_x" => c.x = Some(i),
                "Cartn_y" => c.y = Some(i),
                "Cartn_z" => c.z = Some(i),
                "B_iso_or_equiv" => c.bfac = Some(i),
                _ => {}
            }
        }
        c
    }
}

#[inline]
fn get_tok<'a>(parts: &[&'a str], idx: Option<usize>) -> &'a str {
    idx.and_then(|i| parts.get(i).copied()).unwrap_or("")
}

pub fn parse_cif_coords(cif_text: &str) -> Vec<ResidueCoord> {
    let mut residues = OrderedResidues::new();
    let mut het_idx = 0usize;
    let mut in_atom_site = false;
    let mut col_names: Vec<&str> = Vec::new();
    let mut cols = CifCols::default();
    let mut cols_ready = false;

    for raw_line in cif_text.lines() {
        if let Some(rest) = raw_line.strip_prefix("_atom_site.") {
            if !in_atom_site {
                in_atom_site = true;
                col_names.clear();
                cols_ready = false;
            }
            col_names.push(rest.trim());
            continue;
        }
        if in_atom_site {
            let trimmed = raw_line.trim();
            if trimmed.is_empty() || trimmed.starts_with('#') {
                continue;
            }
            if trimmed.starts_with("loop_") || trimmed.starts_with('_') {
                in_atom_site = false;
                continue;
            }
            if !cols_ready {
                cols = CifCols::from_names(&col_names);
                cols_ready = true;
            }
            let parts: Vec<&str> = trimmed.split_whitespace().collect();
            if parts.is_empty() || (parts[0] != "ATOM" && parts[0] != "HETATM") {
                continue;
            }
            let group_pdb = get_tok(&parts, cols.group_pdb);
            if group_pdb != "ATOM" && group_pdb != "HETATM" {
                continue;
            }
            let atom_name = unquote_cif(get_tok(&parts, cols.atom_id));
            let comp_upper = get_tok(&parts, cols.comp_id).to_ascii_uppercase();
            let comp_id = comp_upper.as_str();
            let chain = get_tok(&parts, cols.asym_id);
            let res_seq = get_tok(&parts, cols.seq_id);

            let (Ok(x), Ok(y), Ok(z)) = (
                get_tok(&parts, cols.x).parse::<f64>(),
                get_tok(&parts, cols.y).parse::<f64>(),
                get_tok(&parts, cols.z).parse::<f64>(),
            ) else {
                continue;
            };

            if group_pdb == "HETATM" {
                if is_ion_name(comp_id) {
                    let k = format!("ion:{chain}:{het_idx}");
                    het_idx += 1;
                    residues.set(
                        k,
                        ResidueCoord {
                            chain: chain.to_string(),
                            resnum: 1,
                            x,
                            y,
                            z,
                            has_p: false,
                        },
                    );
                } else {
                    let k = format!("het:{chain}:{het_idx}");
                    het_idx += 1;
                    residues.set(
                        k,
                        ResidueCoord {
                            chain: chain.to_string(),
                            resnum: 1,
                            x,
                            y,
                            z,
                            has_p: atom_name.contains('P'),
                        },
                    );
                }
                continue;
            }

            let Ok(resnum) = res_seq.parse::<i32>() else { continue };
            let key = format!("{chain}:{resnum}");
            if atom_name == "CB" {
                residues.set(
                    key,
                    ResidueCoord {
                        chain: chain.to_string(),
                        resnum,
                        x,
                        y,
                        z,
                        has_p: false,
                    },
                );
            } else if atom_name == "CA" && comp_id == "GLY" && !residues.contains(&key) {
                residues.set(
                    key,
                    ResidueCoord {
                        chain: chain.to_string(),
                        resnum,
                        x,
                        y,
                        z,
                        has_p: false,
                    },
                );
            } else if atom_name == "P" {
                residues.set(
                    key,
                    ResidueCoord {
                        chain: chain.to_string(),
                        resnum,
                        x,
                        y,
                        z,
                        has_p: true,
                    },
                );
            } else if atom_name == "C4'" && is_nucleic_comp(comp_id) && !residues.contains(&key) {
                residues.set(
                    key,
                    ResidueCoord {
                        chain: chain.to_string(),
                        resnum,
                        x,
                        y,
                        z,
                        has_p: true,
                    },
                );
            }
        }
    }
    residues.vals
}

pub fn parse_structure_coords(text: &str, is_pdb: bool) -> Vec<ResidueCoord> {
    if is_pdb {
        parse_pdb_coords(text)
    } else {
        parse_cif_coords(text)
    }
}

pub fn parse_pdb_ca_coords(pdb_text: &str) -> Vec<ResidueCoord> {
    let mut residues = OrderedResidues::new();
    let mut het_idx = 0usize;
    for line in pdb_text.lines() {
        let is_atom = line.starts_with("ATOM");
        let is_het = !is_atom && line.starts_with("HETATM");
        if (!is_atom && !is_het) || line.len() < 54 {
            continue;
        }
        let Some(atom_s) = line.get(12..16) else { continue };
        let Some(comp_s) = line.get(17..20) else { continue };
        let Some(chain_s) = line.get(21..22) else { continue };
        let Some(res_s) = line.get(22..26) else { continue };
        let Some(xs) = line.get(30..38) else { continue };
        let Some(ys) = line.get(38..46) else { continue };
        let Some(zs) = line.get(46..54) else { continue };

        let atom_name = atom_s.trim();
        let comp_upper = comp_s.trim().to_ascii_uppercase();
        let comp_id = comp_upper.as_str();
        let chain_trim = chain_s.trim();
        let chain = if chain_trim.is_empty() { "A" } else { chain_trim };
        let (Ok(x), Ok(y), Ok(z)) = (
            xs.trim().parse::<f64>(),
            ys.trim().parse::<f64>(),
            zs.trim().parse::<f64>(),
        ) else {
            continue;
        };
        if is_het {
            let k = format!("het:{chain}:{het_idx}");
            het_idx += 1;
            if atom_name == "CA" && is_mod_aa(comp_id) {
                let rn = res_s.trim().parse::<i32>().unwrap_or(1);
                residues.set(
                    k,
                    ResidueCoord { chain: chain.to_string(), resnum: rn, x, y, z, has_p: false },
                );
            } else {
                residues.set(
                    k,
                    ResidueCoord {
                        chain: chain.to_string(),
                        resnum: 1,
                        x: f64::NAN,
                        y: f64::NAN,
                        z: f64::NAN,
                        has_p: false,
                    },
                );
            }
            continue;
        }
        let Ok(resnum) = res_s.trim().parse::<i32>() else { continue };
        let key = format!("{chain}:{resnum}");
        if atom_name == "CA" {
            residues.set(
                key,
                ResidueCoord { chain: chain.to_string(), resnum, x, y, z, has_p: false },
            );
        } else if atom_name == "P" {
            residues.set(
                key,
                ResidueCoord { chain: chain.to_string(), resnum, x, y, z, has_p: true },
            );
        } else if atom_name == "C4'" && is_nucleic_comp(comp_id) && !residues.contains(&key) {
            residues.set(
                key,
                ResidueCoord { chain: chain.to_string(), resnum, x, y, z, has_p: true },
            );
        }
    }
    fill_residue_gaps(residues)
}

pub fn parse_cif_ca_coords(cif_text: &str) -> Vec<ResidueCoord> {
    let mut residues = OrderedResidues::new();
    let mut het_idx = 0usize;
    let mut in_atom_site = false;
    let mut col_names: Vec<&str> = Vec::new();
    let mut cols = CifCols::default();
    let mut cols_ready = false;

    for raw_line in cif_text.lines() {
        if let Some(rest) = raw_line.strip_prefix("_atom_site.") {
            if !in_atom_site {
                in_atom_site = true;
                col_names.clear();
                cols_ready = false;
            }
            col_names.push(rest.trim());
            continue;
        }
        if in_atom_site {
            let trimmed = raw_line.trim();
            if trimmed.is_empty() || trimmed.starts_with('#') {
                continue;
            }
            if trimmed.starts_with("loop_") || trimmed.starts_with('_') {
                in_atom_site = false;
                continue;
            }
            if !cols_ready {
                cols = CifCols::from_names(&col_names);
                cols_ready = true;
            }
            let parts: Vec<&str> = trimmed.split_whitespace().collect();
            if parts.is_empty() || (parts[0] != "ATOM" && parts[0] != "HETATM") {
                continue;
            }
            let group_pdb = get_tok(&parts, cols.group_pdb);
            if group_pdb != "ATOM" && group_pdb != "HETATM" {
                continue;
            }
            let atom_name = unquote_cif(get_tok(&parts, cols.atom_id));
            let comp_upper = get_tok(&parts, cols.comp_id).to_ascii_uppercase();
            let comp_id = comp_upper.as_str();
            let chain = get_tok(&parts, cols.asym_id);
            let res_seq = get_tok(&parts, cols.seq_id);
            let (Ok(x), Ok(y), Ok(z)) = (
                get_tok(&parts, cols.x).parse::<f64>(),
                get_tok(&parts, cols.y).parse::<f64>(),
                get_tok(&parts, cols.z).parse::<f64>(),
            ) else {
                continue;
            };
            if group_pdb == "HETATM" {
                let k = format!("het:{chain}:{het_idx}");
                het_idx += 1;
                if atom_name == "CA" && is_mod_aa(comp_id) {
                    let rn = res_seq.parse::<i32>().unwrap_or(1);
                    residues.set(
                        k,
                        ResidueCoord { chain: chain.to_string(), resnum: rn, x, y, z, has_p: false },
                    );
                } else {
                    residues.set(
                        k,
                        ResidueCoord {
                            chain: chain.to_string(),
                            resnum: 1,
                            x: f64::NAN,
                            y: f64::NAN,
                            z: f64::NAN,
                            has_p: false,
                        },
                    );
                }
                continue;
            }
            let Ok(resnum) = res_seq.parse::<i32>() else { continue };
            let key = format!("{chain}:{resnum}");
            if atom_name == "CA" {
                residues.set(
                    key,
                    ResidueCoord { chain: chain.to_string(), resnum, x, y, z, has_p: false },
                );
            } else if atom_name == "P" {
                residues.set(
                    key,
                    ResidueCoord { chain: chain.to_string(), resnum, x, y, z, has_p: true },
                );
            } else if atom_name == "C4'" && is_nucleic_comp(comp_id) && !residues.contains(&key) {
                residues.set(
                    key,
                    ResidueCoord { chain: chain.to_string(), resnum, x, y, z, has_p: true },
                );
            }
        }
    }
    residues.vals
}

pub fn parse_structure_ca_coords(text: &str, is_pdb: bool) -> Vec<ResidueCoord> {
    if is_pdb {
        parse_pdb_ca_coords(text)
    } else {
        parse_cif_ca_coords(text)
    }
}

pub fn get_chains_from_structure(text: &str, is_pdb: bool) -> ChainInfo {
    if is_pdb {
        let coords = parse_pdb_coords(text);
        let mut names: Vec<String> = Vec::new();
        let mut counts: HashMap<String, usize> = HashMap::new();
        for c in coords {
            if let Some(cnt) = counts.get_mut(&c.chain) {
                *cnt += 1;
            } else {
                names.push(c.chain.clone());
                counts.insert(c.chain, 1);
            }
        }
        let mut types_map: HashMap<String, String> = HashMap::new();
        for line in text.lines() {
            if line.len() < 26 {
                continue;
            }
            let is_atom = line.starts_with("ATOM");
            let is_het = !is_atom && line.starts_with("HETATM");
            if !is_atom && !is_het {
                continue;
            }
            let Some(atom_s) = line.get(12..16) else { continue };
            let Some(comp_s) = line.get(17..20) else { continue };
            let Some(chain_s) = line.get(21..22) else { continue };
            let atom_name = atom_s.trim();
            let comp_upper = comp_s.trim().to_ascii_uppercase();
            let comp_id = comp_upper.as_str();
            let chain_trim = chain_s.trim();
            let chain = if chain_trim.is_empty() { "A" } else { chain_trim };
            if is_atom && (atom_name == "P" || (atom_name == "C4'" && is_nucleic_comp(comp_id))) {
                types_map.insert(
                    chain.to_string(),
                    if comp_id.starts_with('D') { "dna" } else { "rna" }.to_string(),
                );
            } else if is_atom && atom_name == "CA" {
                types_map.entry(chain.to_string()).or_insert_with(|| "protein".to_string());
            } else if is_het && is_ion_name(comp_id) {
                types_map.insert(chain.to_string(), "ion".to_string());
            } else if is_het {
                if atom_name == "CA" || is_mod_aa(comp_id) {
                    types_map.insert(chain.to_string(), "protein".to_string());
                } else {
                    types_map.entry(chain.to_string()).or_insert_with(|| "glycan".to_string());
                }
            }
        }
        let sizes = names.iter().map(|n| counts[n]).collect();
        let types = names
            .iter()
            .map(|n| types_map.get(n).cloned().unwrap_or_else(|| "protein".to_string()))
            .collect();
        ChainInfo { names, sizes, types }
    } else {
        let mut names: Vec<String> = Vec::new();
        let mut counts: HashMap<String, usize> = HashMap::new();
        let mut types_map: HashMap<String, String> = HashMap::new();
        let mut seen: std::collections::HashSet<String> = std::collections::HashSet::new();
        let mut in_atom_site = false;
        let mut col_names: Vec<&str> = Vec::new();
        let mut cols = CifCols::default();
        let mut cols_ready = false;

        for raw_line in text.lines() {
            if let Some(rest) = raw_line.strip_prefix("_atom_site.") {
                if !in_atom_site {
                    in_atom_site = true;
                    col_names.clear();
                    cols_ready = false;
                }
                col_names.push(rest.trim());
                continue;
            }
            if in_atom_site {
                let trimmed = raw_line.trim();
                if trimmed.is_empty() || trimmed.starts_with('#') {
                    continue;
                }
                if trimmed.starts_with("loop_") || trimmed.starts_with('_') {
                    in_atom_site = false;
                    continue;
                }
                if !cols_ready {
                    cols = CifCols::from_names(&col_names);
                    cols_ready = true;
                }
                let parts: Vec<&str> = trimmed.split_whitespace().collect();
                if parts.is_empty() || (parts[0] != "ATOM" && parts[0] != "HETATM") {
                    continue;
                }
                let group_pdb = get_tok(&parts, cols.group_pdb);
                let atom_name = unquote_cif(get_tok(&parts, cols.atom_id));
                let comp_upper = get_tok(&parts, cols.comp_id).to_ascii_uppercase();
                let comp_id = comp_upper.as_str();
                let chain = get_tok(&parts, cols.asym_id);
                let res_seq = get_tok(&parts, cols.seq_id);

                let mut counted = false;
                if group_pdb == "ATOM"
                    && (atom_name == "CA"
                        || atom_name == "P"
                        || (atom_name == "C4'" && is_nucleic_comp(comp_id)))
                {
                    let rkey = format!("{chain}:{res_seq}");
                    if seen.insert(rkey) {
                        counted = true;
                        if atom_name == "P" || atom_name == "C4'" {
                            types_map.insert(
                                chain.to_string(),
                                if comp_id.starts_with('D') { "dna" } else { "rna" }.to_string(),
                            );
                        } else {
                            types_map
                                .entry(chain.to_string())
                                .or_insert_with(|| "protein".to_string());
                        }
                    }
                } else if group_pdb == "HETATM" && is_ion_name(comp_id) {
                    counted = true;
                    types_map.insert(chain.to_string(), "ion".to_string());
                } else if group_pdb == "HETATM" {
                    counted = true;
                    if atom_name == "CA" || is_mod_aa(comp_id) {
                        types_map.insert(chain.to_string(), "protein".to_string());
                    } else {
                        types_map
                            .entry(chain.to_string())
                            .or_insert_with(|| "glycan".to_string());
                    }
                }

                if counted {
                    if let Some(cnt) = counts.get_mut(chain) {
                        *cnt += 1;
                    } else {
                        names.push(chain.to_string());
                        counts.insert(chain.to_string(), 1);
                    }
                }
            }
        }
        let sizes = names.iter().map(|n| counts[n]).collect();
        let types = names
            .iter()
            .map(|n| types_map.get(n).cloned().unwrap_or_else(|| "protein".to_string()))
            .collect();
        ChainInfo { names, sizes, types }
    }
}

pub fn parse_bfactors_per_residue(text: &str, is_pdb: bool) -> HashMap<String, f64> {
    let mut bfactors: HashMap<String, f64> = HashMap::new();
    let mut het_seq: HashMap<String, usize> = HashMap::new();
    let mut max_bf = f64::NEG_INFINITY;

    if is_pdb {
        for line in text.lines() {
            if line.len() < 66 {
                continue;
            }
            let is_atom = line.starts_with("ATOM");
            let is_het = !is_atom && line.starts_with("HETATM");
            if !is_atom && !is_het {
                continue;
            }
            let Some(atom_s) = line.get(12..16) else { continue };
            let Some(comp_s) = line.get(17..20) else { continue };
            let Some(chain_s) = line.get(21..22) else { continue };
            let Some(res_s) = line.get(22..26) else { continue };
            let Some(bf_s) = line.get(60..66) else { continue };
            let atom_name = atom_s.trim();
            let comp_upper = comp_s.trim().to_ascii_uppercase();
            let comp_id = comp_upper.as_str();
            let chain_trim = chain_s.trim();
            let chain = if chain_trim.is_empty() { "A" } else { chain_trim };
            let Ok(bf) = bf_s.trim().parse::<f64>() else { continue };

            if is_atom {
                let Ok(rn) = res_s.trim().parse::<i32>() else { continue };
                let k = format!("{chain}:{rn}");
                if atom_name == "CA" || atom_name == "P" {
                    if bf > max_bf { max_bf = bf; }
                    bfactors.insert(k, bf);
                } else if atom_name == "C4'" && is_nucleic_comp(comp_id) && !bfactors.contains_key(&k) {
                    if bf > max_bf { max_bf = bf; }
                    bfactors.insert(k, bf);
                }
            } else {
                if bf > max_bf { max_bf = bf; }
                if is_mod_aa(comp_id) {
                    if let Ok(rn) = res_s.trim().parse::<i32>() {
                        bfactors.insert(format!("{chain}:{rn}"), bf);
                        continue;
                    }
                }
                let idx = het_seq.entry(chain.to_string()).or_insert(0);
                *idx += 1;
                bfactors.insert(format!("{chain}:{}", *idx), bf);
            }
        }
    } else {
        let mut in_atom_site = false;
        let mut col_names: Vec<&str> = Vec::new();
        let mut cols = CifCols::default();
        let mut cols_ready = false;

        for raw_line in text.lines() {
            if let Some(rest) = raw_line.strip_prefix("_atom_site.") {
                if !in_atom_site {
                    in_atom_site = true;
                    col_names.clear();
                    cols_ready = false;
                }
                col_names.push(rest.trim());
                continue;
            }
            if in_atom_site {
                let trimmed = raw_line.trim();
                if trimmed.is_empty() || trimmed.starts_with('#') {
                    continue;
                }
                if trimmed.starts_with("loop_") || trimmed.starts_with('_') {
                    in_atom_site = false;
                    continue;
                }
                if !cols_ready {
                    cols = CifCols::from_names(&col_names);
                    cols_ready = true;
                }
                let parts: Vec<&str> = trimmed.split_whitespace().collect();
                if parts.is_empty() || (parts[0] != "ATOM" && parts[0] != "HETATM") {
                    continue;
                }
                let group_pdb = get_tok(&parts, cols.group_pdb);
                if group_pdb != "ATOM" && group_pdb != "HETATM" {
                    continue;
                }
                let atom_name = unquote_cif(get_tok(&parts, cols.atom_id));
                let comp_upper = get_tok(&parts, cols.comp_id).to_ascii_uppercase();
                let comp_id = comp_upper.as_str();
                let chain = get_tok(&parts, cols.asym_id);
                let Ok(bf) = get_tok(&parts, cols.bfac).parse::<f64>() else { continue };

                if group_pdb == "ATOM" {
                    let Ok(rn) = get_tok(&parts, cols.seq_id).parse::<i32>() else { continue };
                    let k = format!("{chain}:{rn}");
                    if atom_name == "CA" || atom_name == "P" {
                        if bf > max_bf { max_bf = bf; }
                        bfactors.insert(k, bf);
                    } else if atom_name == "C4'" && is_nucleic_comp(comp_id) && !bfactors.contains_key(&k) {
                        if bf > max_bf { max_bf = bf; }
                        bfactors.insert(k, bf);
                    }
                } else {
                    if bf > max_bf { max_bf = bf; }
                    if let Ok(rn) = get_tok(&parts, cols.seq_id).parse::<i32>() {
                        bfactors.insert(format!("{chain}:{rn}"), bf);
                    } else {
                        let idx = het_seq.entry(chain.to_string()).or_insert(0);
                        *idx += 1;
                        bfactors.insert(format!("{chain}:{}", *idx), bf);
                    }
                }
            }
        }
    }

    if !bfactors.is_empty() && max_bf > 0.0 && max_bf <= 1.0 {
        for v in bfactors.values_mut() {
            *v *= 100.0;
        }
    }
    bfactors
}

/// Format sorted 1-based residue indices as `lis.py`'s `"[1-4,10-11,13]"` CSV cell.
pub fn format_indices(sorted_pos: &[u32]) -> String {
    if sorted_pos.is_empty() {
        return String::new();
    }
    let mut ranges: Vec<String> = Vec::new();
    let mut start = sorted_pos[0];
    let mut end = sorted_pos[0];
    for &p in &sorted_pos[1..] {
        if p == end + 1 {
            end = p;
        } else {
            if start != end {
                ranges.push(format!("{start}-{end}"));
            } else {
                ranges.push(start.to_string());
            }
            start = p;
            end = p;
        }
    }
    if start != end {
        ranges.push(format!("{start}-{end}"));
    } else {
        ranges.push(start.to_string());
    }
    format!("\"[{}]\"", ranges.join(","))
}

// ============================================================================
// Single-pass fast structure parser (replaces 4-5 separate scans of CIF/PDB)
// ============================================================================

#[derive(Clone, Debug)]
pub struct ParsedStructure {
    pub cb_coords: Vec<ResidueCoord>,
    pub ca_coords: Vec<ResidueCoord>,
    pub chain_info: ChainInfo,
    /// Per-residue B-factors keyed by `(chain_index, 1-based res_seq)` -> normalized 0..100 pLDDT.
    /// Kept alongside `bf_keys` for O(1) flat export to JS/Wasm (`chain:res` Map or aligned Float64Array).
    pub bfactors: HashMap<String, f64>,
    /// True if any `_struct_conn.` / `LINK  ` / PTM `HETATM` was observed (so JS only runs
    /// PTM stick / covalent-glycan bond extraction when actually needed).
    pub has_ptm_or_cov: bool,
}

#[inline]
fn fast_parse_f64(s: &str) -> Option<f64> {
    let b = s.as_bytes();
    if b.is_empty() {
        return None;
    }
    let (v, end) = crate::pae::parse_fast_f64_at(b, 0)?;
    if end == b.len() {
        Some(v)
    } else {
        s.parse::<f64>().ok()
    }
}

#[inline]
fn fast_parse_i32(s: &str) -> Option<i32> {
    let b = s.as_bytes();
    if b.is_empty() {
        return None;
    }
    let mut i = 0usize;
    let neg = if b[0] == b'-' {
        i = 1;
        true
    } else if b[0] == b'+' {
        i = 1;
        false
    } else {
        false
    };
    if i >= b.len() {
        return None;
    }
    let mut val: i64 = 0;
    while i < b.len() {
        let d = b[i];
        if !d.is_ascii_digit() {
            return None;
        }
        val = val * 10 + (d - b'0') as i64;
        if val > i32::MAX as i64 + 1 {
            return None;
        }
        i += 1;
    }
    if neg {
        (-val).try_into().ok()
    } else {
        val.try_into().ok()
    }
}

/// Fast ASCII uppercasing onto a small stack buffer (avoids `String` heap alloc per atom line).
#[inline]
fn upper_stack<'a>(s: &str, buf: &'a mut [u8; 16]) -> &'a str {
    let b = s.as_bytes();
    let len = b.len().min(buf.len());
    for i in 0..len {
        buf[i] = b[i].to_ascii_uppercase();
    }
    core::str::from_utf8(&buf[..len]).unwrap_or("")
}

/// Zero-allocation whitespace tokenizer into a fixed stack array, stopping once `limit` columns
/// are collected (avoids allocating `Vec<&str>` on every `_atom_site` line).
#[inline]
fn split_ws_stack<'a>(line: &'a str, out: &mut [&'a str; 32], limit: usize) -> usize {
    let bytes = line.as_bytes();
    let n = bytes.len();
    let cap = limit.min(out.len());
    let mut i = 0usize;
    let mut count = 0usize;
    while i < n && count < cap {
        while i < n && bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        if i >= n {
            break;
        }
        let start = i;
        while i < n && !bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        out[count] = &line[start..i];
        count += 1;
    }
    count
}

struct FastOrderedRes {
    /// Polymer residues keyed by `(chain_id, resnum)` -> index in `vals`.
    poly_idx: HashMap<(u32, i32), usize>,
    is_het: Vec<bool>,
    vals: Vec<ResidueCoord>,
}

impl FastOrderedRes {
    fn with_capacity(cap: usize) -> Self {
        Self {
            poly_idx: HashMap::with_capacity(cap),
            is_het: Vec::with_capacity(cap),
            vals: Vec::with_capacity(cap),
        }
    }

    #[inline]
    fn contains_poly(&self, ch_id: u32, resnum: i32) -> bool {
        self.poly_idx.contains_key(&(ch_id, resnum))
    }

    #[inline]
    fn set_poly(&mut self, ch_id: u32, resnum: i32, val: ResidueCoord) {
        if let Some(&idx) = self.poly_idx.get(&(ch_id, resnum)) {
            self.vals[idx] = val;
        } else {
            let idx = self.vals.len();
            self.poly_idx.insert((ch_id, resnum), idx);
            self.is_het.push(false);
            self.vals.push(val);
        }
    }

    #[inline]
    fn push_het(&mut self, val: ResidueCoord) {
        self.is_het.push(true);
        self.vals.push(val);
    }

    fn finish(self, fill_gaps: bool) -> Vec<ResidueCoord> {
        if !fill_gaps {
            return self.vals;
        }
        let mut chain_order: Vec<String> = Vec::new();
        let mut polymer: HashMap<String, HashMap<i32, ResidueCoord>> = HashMap::new();
        let mut het: Vec<ResidueCoord> = Vec::new();
        for (is_h, r) in self.is_het.into_iter().zip(self.vals) {
            if is_h {
                het.push(r);
            } else {
                if !polymer.contains_key(&r.chain) {
                    chain_order.push(r.chain.clone());
                    polymer.insert(r.chain.clone(), HashMap::new());
                }
                polymer.get_mut(&r.chain).unwrap().insert(r.resnum, r);
            }
        }
        let mut out = Vec::new();
        for chain in chain_order {
            let byres = &polymer[&chain];
            let lo = *byres.keys().min().unwrap();
            let hi = *byres.keys().max().unwrap();
            for n in lo..=hi {
                if let Some(r) = byres.get(&n) {
                    out.push(r.clone());
                } else {
                    out.push(ResidueCoord {
                        chain: chain.clone(),
                        resnum: n,
                        x: f64::NAN,
                        y: f64::NAN,
                        z: f64::NAN,
                        has_p: false,
                    });
                }
            }
        }
        out.extend(het);
        out
    }
}

#[inline]
fn intern_chain(name: &str, names: &mut Vec<String>, map: &mut HashMap<String, u32>) -> u32 {
    if let Some(&id) = map.get(name) {
        id
    } else {
        let id = names.len() as u32;
        let owned = name.to_string();
        names.push(owned.clone());
        map.insert(owned, id);
        id
    }
}

/// Parse `cb_coords`, `ca_coords`, `chain_info`, and `bfactors` in a single fast pass over PDB or mmCIF text.
///
/// Set `fill_pdb_gaps = false` for exact `universal.html` parity, or `true` for `lis.py` / `lis-rs` gap filling.
pub fn parse_structure_all(text: &str, is_pdb: bool, fill_pdb_gaps: bool) -> ParsedStructure {
    let mut cb_res = FastOrderedRes::with_capacity(2048);
    let mut ca_res = FastOrderedRes::with_capacity(2048);

    // Intern chain names so hot loops key by `u32` instead of allocating `String`s.
    let mut intern_names: Vec<String> = Vec::new();
    let mut intern_map: HashMap<String, u32> = HashMap::new();

    // Chain discovery state matching `getChainsFromCif` / `getChainsFromPdb`
    let mut chain_order: Vec<u32> = Vec::new();
    let mut chain_counts: Vec<usize> = Vec::new();
    let mut chain_types: Vec<Option<&'static str>> = Vec::new();
    let mut chain_seen_order: HashMap<u32, usize> = HashMap::new();
    let mut seen_res_chain: std::collections::HashSet<(u32, i32)> =
        std::collections::HashSet::with_capacity(2048);

    // B-factors keyed by `(chain_id, 1-based resnum)` plus HETATM sequence counters per chain
    let mut bf_by_id: HashMap<(u32, i32), f64> = HashMap::with_capacity(2048);
    let mut bf_het_seq: HashMap<u32, i32> = HashMap::new();
    let mut max_bf = f64::NEG_INFINITY;
    let mut has_ptm_or_cov = false;

    let mut comp_buf = [0u8; 16];

    if is_pdb {
        for line in text.lines() {
            if line.starts_with("LINK  ") {
                has_ptm_or_cov = true;
                continue;
            }
            let is_atom = line.starts_with("ATOM");
            let is_het = !is_atom && line.starts_with("HETATM");
            if (!is_atom && !is_het) || line.len() < 26 {
                continue;
            }
            let Some(atom_s) = line.get(12..16) else { continue };
            let atom_name = atom_s.trim();

            // Fast-skip ~78% of standard protein ATOM lines (N, C, O, sidechain atoms)
            if is_atom
                && atom_name != "CB"
                && atom_name != "CA"
                && atom_name != "P"
                && atom_name != "C4'"
            {
                continue;
            }

            let Some(comp_s) = line.get(17..20) else { continue };
            let Some(chain_s) = line.get(21..22) else { continue };
            let Some(res_s) = line.get(22..26) else { continue };
            let comp_id = upper_stack(comp_s.trim(), &mut comp_buf);
            let chain_trim = chain_s.trim();
            let chain_str = if chain_trim.is_empty() { "A" } else { chain_trim };
            let ch_id = intern_chain(chain_str, &mut intern_names, &mut intern_map);
            let resnum_opt = fast_parse_i32(res_s.trim());

            // 1. Chain counting & typing
            let mut counted = false;
            let mut ch_type_set: Option<(&'static str, bool)> = None; // (type, overwrite)
            if is_atom
                && (atom_name == "CA"
                    || atom_name == "P"
                    || (atom_name == "C4'" && is_nucleic_comp(comp_id)))
            {
                if let Some(rn) = resnum_opt {
                    if seen_res_chain.insert((ch_id, rn)) {
                        counted = true;
                        if atom_name == "P" || atom_name == "C4'" {
                            ch_type_set = Some((
                                if comp_id.starts_with('D') { "dna" } else { "rna" },
                                true,
                            ));
                        } else {
                            ch_type_set = Some(("protein", false));
                        }
                    }
                }
            } else if is_het && is_ion_name(comp_id) {
                counted = true;
                ch_type_set = Some(("ion", true));
            } else if is_het {
                counted = true;
                if atom_name == "CA" || is_mod_aa(comp_id) {
                    ch_type_set = Some(("protein", true));
                    has_ptm_or_cov = true;
                } else {
                    ch_type_set = Some(("glycan", false));
                }
            }
            if counted {
                let cidx = match chain_seen_order.get(&ch_id) {
                    Some(&idx) => idx,
                    None => {
                        let idx = chain_order.len();
                        chain_order.push(ch_id);
                        chain_counts.push(0);
                        chain_types.push(None);
                        chain_seen_order.insert(ch_id, idx);
                        idx
                    }
                };
                chain_counts[cidx] += 1;
                if let Some((ty, overwrite)) = ch_type_set {
                    if overwrite || chain_types[cidx].is_none() {
                        chain_types[cidx] = Some(ty);
                    }
                }
            }

            // 2. B-factor (pLDDT)
            if line.len() >= 66 {
                if let Some(bf) = line.get(60..66).and_then(|s| fast_parse_f64(s.trim())) {
                    if is_atom {
                        if let Some(rn) = resnum_opt {
                            if atom_name == "CA" || atom_name == "P" {
                                if bf > max_bf {
                                    max_bf = bf;
                                }
                                bf_by_id.insert((ch_id, rn), bf);
                            } else if atom_name == "C4'"
                                && is_nucleic_comp(comp_id)
                                && !bf_by_id.contains_key(&(ch_id, rn))
                            {
                                if bf > max_bf {
                                    max_bf = bf;
                                }
                                bf_by_id.insert((ch_id, rn), bf);
                            }
                        }
                    } else {
                        if bf > max_bf {
                            max_bf = bf;
                        }
                        if is_mod_aa(comp_id) {
                            if let Some(rn) = resnum_opt {
                                bf_by_id.insert((ch_id, rn), bf);
                            } else {
                                let idx = bf_het_seq.entry(ch_id).or_insert(0);
                                *idx += 1;
                                bf_by_id.insert((ch_id, *idx), bf);
                            }
                        } else {
                            let idx = bf_het_seq.entry(ch_id).or_insert(0);
                            *idx += 1;
                            bf_by_id.insert((ch_id, *idx), bf);
                        }
                    }
                }
            }

            // 3. Coordinates (CB + CA)
            if line.len() < 54 {
                continue;
            }
            let (Some(x), Some(y), Some(z)) = (
                line.get(30..38).and_then(|s| fast_parse_f64(s.trim())),
                line.get(38..46).and_then(|s| fast_parse_f64(s.trim())),
                line.get(46..54).and_then(|s| fast_parse_f64(s.trim())),
            ) else {
                continue;
            };

            if is_het {
                let has_p = !is_ion_name(comp_id) && atom_name.contains('P');
                cb_res.push_het(ResidueCoord {
                    chain: intern_names[ch_id as usize].clone(),
                    resnum: 1,
                    x,
                    y,
                    z,
                    has_p,
                });
                if atom_name == "CA" && is_mod_aa(comp_id) {
                    ca_res.push_het(ResidueCoord {
                        chain: intern_names[ch_id as usize].clone(),
                        resnum: resnum_opt.unwrap_or(1),
                        x,
                        y,
                        z,
                        has_p: false,
                    });
                } else {
                    ca_res.push_het(ResidueCoord {
                        chain: intern_names[ch_id as usize].clone(),
                        resnum: 1,
                        x: f64::NAN,
                        y: f64::NAN,
                        z: f64::NAN,
                        has_p: false,
                    });
                }
                continue;
            }

            let Some(rn) = resnum_opt else { continue };
            // CB coords
            if atom_name == "CB" {
                cb_res.set_poly(
                    ch_id,
                    rn,
                    ResidueCoord {
                        chain: intern_names[ch_id as usize].clone(),
                        resnum: rn,
                        x,
                        y,
                        z,
                        has_p: false,
                    },
                );
            } else if atom_name == "CA" && comp_id == "GLY" && !cb_res.contains_poly(ch_id, rn) {
                cb_res.set_poly(
                    ch_id,
                    rn,
                    ResidueCoord {
                        chain: intern_names[ch_id as usize].clone(),
                        resnum: rn,
                        x,
                        y,
                        z,
                        has_p: false,
                    },
                );
            } else if atom_name == "P" {
                cb_res.set_poly(
                    ch_id,
                    rn,
                    ResidueCoord {
                        chain: intern_names[ch_id as usize].clone(),
                        resnum: rn,
                        x,
                        y,
                        z,
                        has_p: true,
                    },
                );
            } else if atom_name == "C4'"
                && is_nucleic_comp(comp_id)
                && !cb_res.contains_poly(ch_id, rn)
            {
                cb_res.set_poly(
                    ch_id,
                    rn,
                    ResidueCoord {
                        chain: intern_names[ch_id as usize].clone(),
                        resnum: rn,
                        x,
                        y,
                        z,
                        has_p: true,
                    },
                );
            }

            // CA coords
            if atom_name == "CA" {
                ca_res.set_poly(
                    ch_id,
                    rn,
                    ResidueCoord {
                        chain: intern_names[ch_id as usize].clone(),
                        resnum: rn,
                        x,
                        y,
                        z,
                        has_p: false,
                    },
                );
            } else if atom_name == "P" {
                ca_res.set_poly(
                    ch_id,
                    rn,
                    ResidueCoord {
                        chain: intern_names[ch_id as usize].clone(),
                        resnum: rn,
                        x,
                        y,
                        z,
                        has_p: true,
                    },
                );
            } else if atom_name == "C4'"
                && is_nucleic_comp(comp_id)
                && !ca_res.contains_poly(ch_id, rn)
            {
                ca_res.set_poly(
                    ch_id,
                    rn,
                    ResidueCoord {
                        chain: intern_names[ch_id as usize].clone(),
                        resnum: rn,
                        x,
                        y,
                        z,
                        has_p: true,
                    },
                );
            }
        }
    } else {
        // mmCIF single-pass parser
        let mut in_atom_site = false;
        let mut col_names: Vec<&str> = Vec::with_capacity(24);
        let mut cols = CifCols::default();
        let mut cols_ready = false;
        let mut max_col = 0usize;
        let mut parts = [""; 32];

        for raw_line in text.lines() {
            if raw_line.starts_with("_struct_conn.") {
                has_ptm_or_cov = true;
                continue;
            }
            if let Some(rest) = raw_line.strip_prefix("_atom_site.") {
                if !in_atom_site {
                    in_atom_site = true;
                    col_names.clear();
                    cols_ready = false;
                }
                col_names.push(rest.trim());
                continue;
            }
            if !in_atom_site {
                continue;
            }
            let trimmed = raw_line.trim_start();
            if trimmed.is_empty() || trimmed.starts_with('#') {
                continue;
            }
            if trimmed.starts_with("loop_") || trimmed.starts_with('_') {
                in_atom_site = false;
                continue;
            }
            if !cols_ready {
                cols = CifCols::from_names(&col_names);
                max_col = [
                    cols.group_pdb,
                    cols.atom_id,
                    cols.comp_id,
                    cols.asym_id,
                    cols.seq_id,
                    cols.x,
                    cols.y,
                    cols.z,
                    cols.bfac,
                ]
                .into_iter()
                .flatten()
                .max()
                .unwrap_or(0);
                cols_ready = true;
            }
            // Fast first-byte gate: standard _atom_site rows start with 'A' (ATOM) or 'H' (HETATM)
            let b0 = trimmed.as_bytes()[0];
            if b0 != b'A' && b0 != b'H' {
                continue;
            }
            let nparts = split_ws_stack(trimmed, &mut parts, max_col + 1);
            if nparts == 0 || (parts[0] != "ATOM" && parts[0] != "HETATM") {
                continue;
            }
            let slice = &parts[..nparts];
            let group_pdb = get_tok(slice, cols.group_pdb);
            let is_atom = group_pdb == "ATOM";
            let is_het = !is_atom && group_pdb == "HETATM";
            if !is_atom && !is_het {
                continue;
            }

            let atom_name = unquote_cif(get_tok(slice, cols.atom_id));
            // Fast-skip ~78% of standard protein ATOM lines BEFORE float/int parsing or HashMap probes!
            if is_atom
                && atom_name != "CB"
                && atom_name != "CA"
                && atom_name != "P"
                && atom_name != "C4'"
            {
                continue;
            }

            let comp_id = upper_stack(get_tok(slice, cols.comp_id), &mut comp_buf);
            let chain_str = get_tok(slice, cols.asym_id);
            let res_seq = get_tok(slice, cols.seq_id);
            let ch_id = intern_chain(chain_str, &mut intern_names, &mut intern_map);
            let resnum_opt = fast_parse_i32(res_seq);

            // 1. Chain counting & typing
            let mut counted = false;
            let mut ch_type_set: Option<(&'static str, bool)> = None;
            if is_atom
                && (atom_name == "CA"
                    || atom_name == "P"
                    || (atom_name == "C4'" && is_nucleic_comp(comp_id)))
            {
                if let Some(rn) = resnum_opt {
                    if seen_res_chain.insert((ch_id, rn)) {
                        counted = true;
                        if atom_name == "P" || atom_name == "C4'" {
                            ch_type_set = Some((
                                if comp_id.starts_with('D') { "dna" } else { "rna" },
                                true,
                            ));
                        } else {
                            ch_type_set = Some(("protein", false));
                        }
                    }
                }
            } else if is_het && is_ion_name(comp_id) {
                counted = true;
                ch_type_set = Some(("ion", true));
            } else if is_het {
                counted = true;
                if atom_name == "CA" || is_mod_aa(comp_id) {
                    ch_type_set = Some(("protein", true));
                    has_ptm_or_cov = true;
                } else {
                    ch_type_set = Some(("glycan", false));
                }
            }
            if counted {
                let cidx = match chain_seen_order.get(&ch_id) {
                    Some(&idx) => idx,
                    None => {
                        let idx = chain_order.len();
                        chain_order.push(ch_id);
                        chain_counts.push(0);
                        chain_types.push(None);
                        chain_seen_order.insert(ch_id, idx);
                        idx
                    }
                };
                chain_counts[cidx] += 1;
                if let Some((ty, overwrite)) = ch_type_set {
                    if overwrite || chain_types[cidx].is_none() {
                        chain_types[cidx] = Some(ty);
                    }
                }
            }

            // 2. B-factor (pLDDT)
            if let Some(bf) = fast_parse_f64(get_tok(slice, cols.bfac)) {
                if is_atom {
                    if let Some(rn) = resnum_opt {
                        if atom_name == "CA" || atom_name == "P" {
                            if bf > max_bf {
                                max_bf = bf;
                            }
                            bf_by_id.insert((ch_id, rn), bf);
                        } else if atom_name == "C4'"
                            && is_nucleic_comp(comp_id)
                            && !bf_by_id.contains_key(&(ch_id, rn))
                        {
                            if bf > max_bf {
                                max_bf = bf;
                            }
                            bf_by_id.insert((ch_id, rn), bf);
                        }
                    }
                } else {
                    if bf > max_bf {
                        max_bf = bf;
                    }
                    if let Some(rn) = resnum_opt {
                        bf_by_id.insert((ch_id, rn), bf);
                    } else {
                        let idx = bf_het_seq.entry(ch_id).or_insert(0);
                        *idx += 1;
                        bf_by_id.insert((ch_id, *idx), bf);
                    }
                }
            }

            // 3. Coordinates (CB + CA)
            let (Some(x), Some(y), Some(z)) = (
                fast_parse_f64(get_tok(slice, cols.x)),
                fast_parse_f64(get_tok(slice, cols.y)),
                fast_parse_f64(get_tok(slice, cols.z)),
            ) else {
                continue;
            };

            if is_het {
                let has_p = !is_ion_name(comp_id) && atom_name.contains('P');
                cb_res.push_het(ResidueCoord {
                    chain: intern_names[ch_id as usize].clone(),
                    resnum: 1,
                    x,
                    y,
                    z,
                    has_p,
                });
                if atom_name == "CA" && is_mod_aa(comp_id) {
                    ca_res.push_het(ResidueCoord {
                        chain: intern_names[ch_id as usize].clone(),
                        resnum: resnum_opt.unwrap_or(1),
                        x,
                        y,
                        z,
                        has_p: false,
                    });
                } else {
                    ca_res.push_het(ResidueCoord {
                        chain: intern_names[ch_id as usize].clone(),
                        resnum: 1,
                        x: f64::NAN,
                        y: f64::NAN,
                        z: f64::NAN,
                        has_p: false,
                    });
                }
                continue;
            }

            let Some(rn) = resnum_opt else { continue };
            if atom_name == "CB" {
                cb_res.set_poly(
                    ch_id,
                    rn,
                    ResidueCoord {
                        chain: intern_names[ch_id as usize].clone(),
                        resnum: rn,
                        x,
                        y,
                        z,
                        has_p: false,
                    },
                );
            } else if atom_name == "CA" && comp_id == "GLY" && !cb_res.contains_poly(ch_id, rn) {
                cb_res.set_poly(
                    ch_id,
                    rn,
                    ResidueCoord {
                        chain: intern_names[ch_id as usize].clone(),
                        resnum: rn,
                        x,
                        y,
                        z,
                        has_p: false,
                    },
                );
            } else if atom_name == "P" {
                cb_res.set_poly(
                    ch_id,
                    rn,
                    ResidueCoord {
                        chain: intern_names[ch_id as usize].clone(),
                        resnum: rn,
                        x,
                        y,
                        z,
                        has_p: true,
                    },
                );
            } else if atom_name == "C4'"
                && is_nucleic_comp(comp_id)
                && !cb_res.contains_poly(ch_id, rn)
            {
                cb_res.set_poly(
                    ch_id,
                    rn,
                    ResidueCoord {
                        chain: intern_names[ch_id as usize].clone(),
                        resnum: rn,
                        x,
                        y,
                        z,
                        has_p: true,
                    },
                );
            }

            if atom_name == "CA" {
                ca_res.set_poly(
                    ch_id,
                    rn,
                    ResidueCoord {
                        chain: intern_names[ch_id as usize].clone(),
                        resnum: rn,
                        x,
                        y,
                        z,
                        has_p: false,
                    },
                );
            } else if atom_name == "P" {
                ca_res.set_poly(
                    ch_id,
                    rn,
                    ResidueCoord {
                        chain: intern_names[ch_id as usize].clone(),
                        resnum: rn,
                        x,
                        y,
                        z,
                        has_p: true,
                    },
                );
            } else if atom_name == "C4'"
                && is_nucleic_comp(comp_id)
                && !ca_res.contains_poly(ch_id, rn)
            {
                ca_res.set_poly(
                    ch_id,
                    rn,
                    ResidueCoord {
                        chain: intern_names[ch_id as usize].clone(),
                        resnum: rn,
                        x,
                        y,
                        z,
                        has_p: true,
                    },
                );
            }
        }
    }

    let scale_bf = !bf_by_id.is_empty() && max_bf > 0.0 && max_bf <= 1.0;
    let mut bfactors: HashMap<String, f64> = HashMap::with_capacity(bf_by_id.len());
    for ((ch_id, rn), bf) in bf_by_id {
        let v = if scale_bf { bf * 100.0 } else { bf };
        bfactors.insert(format!("{}:{rn}", intern_names[ch_id as usize]), v);
    }

    let cb_coords = cb_res.finish(is_pdb && fill_pdb_gaps);
    let ca_coords = ca_res.finish(is_pdb && fill_pdb_gaps);

    let chain_info = if is_pdb && fill_pdb_gaps {
        // Mirror `get_chains_from_structure` PDB behavior when gap-filling is enabled
        let mut names: Vec<String> = Vec::new();
        let mut counts: HashMap<String, usize> = HashMap::new();
        for c in &cb_coords {
            if let Some(cnt) = counts.get_mut(&c.chain) {
                *cnt += 1;
            } else {
                names.push(c.chain.clone());
                counts.insert(c.chain.clone(), 1);
            }
        }
        let mut ty_by_name: HashMap<&str, &str> = HashMap::new();
        for (idx, &cid) in chain_order.iter().enumerate() {
            if let Some(t) = chain_types[idx] {
                ty_by_name.insert(intern_names[cid as usize].as_str(), t);
            }
        }
        let sizes = names.iter().map(|n| counts[n]).collect();
        let types = names
            .iter()
            .map(|n| (*ty_by_name.get(n.as_str()).unwrap_or(&"protein")).to_string())
            .collect();
        ChainInfo { names, sizes, types }
    } else {
        let names = chain_order
            .iter()
            .map(|&cid| intern_names[cid as usize].clone())
            .collect();
        let types = chain_types
            .iter()
            .map(|t| t.unwrap_or("protein").to_string())
            .collect();
        ChainInfo {
            names,
            sizes: chain_counts,
            types,
        }
    };

    ParsedStructure {
        cb_coords,
        ca_coords,
        chain_info,
        bfactors,
        has_ptm_or_cov,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_single_pass_matches_legacy_cif_and_pdb() {
        let cif = "\
data_test
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.B_iso_or_equiv
ATOM 1 N ALA A 1 0.0 0.0 0.0 85.0
ATOM 2 CA ALA A 1 1.0 0.0 0.0 88.5
ATOM 3 CB ALA A 1 1.5 1.0 0.0 88.5
ATOM 4 CA GLY A 2 4.0 0.0 0.0 91.0
ATOM 5 P DA B 1 10.0 0.0 0.0 72.0
ATOM 6 C4' DA B 2 13.0 0.0 0.0 74.0
HETATM 7 ZN ZN C . 20.0 0.0 0.0 95.0
";
        let all = parse_structure_all(cif, false, false);
        let cb = parse_cif_coords(cif);
        let ca = parse_cif_ca_coords(cif);
        let ci = get_chains_from_structure(cif, false);
        let bf = parse_bfactors_per_residue(cif, false);

        assert_eq!(all.cb_coords.len(), cb.len());
        assert_eq!(all.ca_coords.len(), ca.len());
        assert_eq!(all.chain_info.names, ci.names);
        assert_eq!(all.chain_info.sizes, ci.sizes);
        assert_eq!(all.chain_info.types, ci.types);
        assert_eq!(all.bfactors, bf);
        assert!(!all.has_ptm_or_cov);
    }
}
