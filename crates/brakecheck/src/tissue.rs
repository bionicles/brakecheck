//! Tissue-expression sidecar: gene -> tissues where the gene is
//! expressed, from Open Targets `baseline_expression`, filed as
//! `opentargets_tissue_expression.json` in the data directory (next
//! to the edge file). Shape: a JSON object mapping each gene symbol
//! to a list of tissue names.
//!
//! Protein complexes from OmniPath (underscore-joined symbols such as
//! `PIK3CA_PIK3R1` or `NFKB1_RELA`) have no standalone row in GTEx
//! bulk RNA-seq. When a complex key has an empty tissue list in the
//! sidecar, `TissueMap` automatically derives its expressed tissues
//! as the intersection of all its subunits' expressed tissues.
//!
//! The sidecar is optional. When it is absent the tool runs without
//! tissue data and the provenance stamp says so; when a `--tissue`
//! filter is requested but the sidecar is missing, that is an error.

use std::collections::{BTreeMap, BTreeSet, HashSet};
use std::path::{Path, PathBuf};

use crate::Result;

/// File name of the sidecar inside the data directory.
pub const SIDECAR_FILENAME: &str = "opentargets_tissue_expression.json";

/// Where the sidecar lives for a given edge file: the same
/// directory (the data directory).
pub fn sidecar_path(edges_path: &Path) -> PathBuf {
    let dir = edges_path.parent().filter(|p| !p.as_os_str().is_empty());
    match dir {
        Some(d) => d.join(SIDECAR_FILENAME),
        None => PathBuf::from(SIDECAR_FILENAME),
    }
}

/// Gene -> tissues map, loaded from the sidecar.
#[derive(Debug, Clone, Default)]
pub struct TissueMap {
    by_gene: BTreeMap<String, Vec<String>>,
}

impl TissueMap {
    /// Parse the sidecar's JSON bytes (an object mapping gene
    /// symbol to a list of tissue names).
    pub fn from_json(bytes: &[u8]) -> Result<TissueMap> {
        let by_gene: BTreeMap<String, Vec<String>> = serde_json::from_slice(bytes)?;
        Ok(Self::from_map(by_gene))
    }

    /// Build a map directly (tests, small fixtures). Also derives
    /// expressed tissues for OmniPath protein complexes (`A_B`, etc.)
    /// whose own list is empty, by intersecting the tissues of every
    /// subunit present in the map.
    pub fn from_map(mut by_gene: BTreeMap<String, Vec<String>>) -> TissueMap {
        let complex_keys: Vec<String> = by_gene
            .iter()
            .filter(|(k, v)| v.is_empty() && k.contains('_'))
            .map(|(k, _)| k.clone())
            .collect();

        let mut derived: Vec<(String, Vec<String>)> = Vec::new();
        for key in complex_keys {
            let subunits: Vec<&str> = key.split('_').filter(|s| !s.is_empty()).collect();
            if subunits.len() < 2 {
                continue;
            }
            let Some(first_tissues) = by_gene.get(subunits[0]).filter(|v| !v.is_empty()) else {
                continue;
            };
            let mut acc: BTreeSet<&str> = first_tissues.iter().map(String::as_str).collect();
            let mut all_present = true;
            for sub in &subunits[1..] {
                let Some(sub_tissues) = by_gene.get(*sub).filter(|v| !v.is_empty()) else {
                    all_present = false;
                    break;
                };
                let sub_set: HashSet<&str> = sub_tissues.iter().map(String::as_str).collect();
                acc.retain(|t| sub_set.contains(t));
                if acc.is_empty() {
                    break;
                }
            }
            if all_present && !acc.is_empty() {
                derived.push((key, acc.into_iter().map(str::to_string).collect()));
            }
        }
        for (key, tissues) in derived {
            by_gene.insert(key, tissues);
        }
        TissueMap { by_gene }
    }

    /// Tissues where `gene` is expressed; empty when the gene is
    /// not in the sidecar at all (or has no expressed tissues).
    pub fn tissues_of(&self, gene: &str) -> &[String] {
        self.by_gene.get(gene).map(Vec::as_slice).unwrap_or(&[])
    }

    /// Total keys present in the map (including unexpressed / unmapped genes).
    pub fn gene_count(&self) -> usize {
        self.by_gene.len()
    }

    /// Number of genes / complexes with at least one expressed tissue
    /// (excluding unmapped / unexpressed entries).
    pub fn expressed_gene_count(&self) -> usize {
        self.by_gene.values().filter(|v| !v.is_empty()).count()
    }

    /// Iterator over `(gene_symbol, expressed_tissues)` pairs.
    pub fn iter(&self) -> impl Iterator<Item = (&String, &Vec<String>)> {
        self.by_gene.iter()
    }

    /// Every tissue name in the sidecar, sorted.
    pub fn all_tissues(&self) -> Vec<String> {
        let set: BTreeSet<&String> = self.by_gene.values().flatten().collect();
        set.into_iter().cloned().collect()
    }

    pub fn tissue_count(&self) -> usize {
        self.all_tissues().len()
    }

    /// The sidecar's own spelling of a tissue name, matched
    /// case-insensitively; None when the tissue is unknown.
    pub fn canonical_tissue(&self, name: &str) -> Option<String> {
        self.all_tissues()
            .into_iter()
            .find(|t| t.eq_ignore_ascii_case(name))
    }

    pub fn expressed_in(&self, gene: &str, tissue: &str) -> bool {
        self.tissues_of(gene).iter().any(|t| t == tissue)
    }

    /// Genes expressed in `tissue` (the canonical spelling).
    pub fn genes_in_tissue(&self, tissue: &str) -> HashSet<String> {
        self.by_gene
            .iter()
            .filter(|(_, tissues)| tissues.iter().any(|t| t == tissue))
            .map(|(gene, _)| gene.clone())
            .collect()
    }

    /// The tissues where EVERY gene in `genes` is expressed
    /// (the intersection over the path), sorted. A path is
    /// tissue-complete in exactly these tissues.
    pub fn complete_tissues(&self, genes: &[String]) -> Vec<String> {
        let mut iter = genes.iter();
        let Some(first) = iter.next() else {
            return Vec::new();
        };
        let first_slice = self.tissues_of(first);
        if first_slice.is_empty() {
            return Vec::new();
        }
        let mut acc: Vec<&str> = first_slice.iter().map(String::as_str).collect();
        for gene in iter {
            let slice = self.tissues_of(gene);
            if slice.is_empty() {
                return Vec::new();
            }
            let set: HashSet<&str> = slice.iter().map(String::as_str).collect();
            acc.retain(|t| set.contains(t));
            if acc.is_empty() {
                return Vec::new();
            }
        }
        acc.sort_unstable();
        acc.dedup();
        acc.into_iter().map(str::to_string).collect()
    }
}

/// Load the sidecar sitting next to the edge file: (path, the
/// exact bytes read, the parsed map). Ok(None) when the file is
/// simply not there (graceful degradation); an error only when
/// the file exists but does not parse. The bytes ride along so
/// the caller can hash exactly what was consumed.
pub fn load_sidecar(edges_path: &Path) -> Result<Option<(PathBuf, Vec<u8>, TissueMap)>> {
    let path = sidecar_path(edges_path);
    if !path.is_file() {
        return Ok(None);
    }
    let bytes = std::fs::read(&path)?;
    let map = TissueMap::from_json(&bytes)?;
    Ok(Some((path, bytes, map)))
}

/// File name of the drug warnings sidecar (`opentargets_drug_warnings.json`).
/// For full warning lookup and severity badges, see [`crate::warnings::WarningsMap`].
pub const WARNINGS_FILENAME: &str = "opentargets_drug_warnings.json";

/// `(drugs with warnings, total warning entries)` in the warnings
/// sidecar bytes.
pub fn warnings_counts(bytes: &[u8]) -> Result<(usize, usize)> {
    let value: serde_json::Value = serde_json::from_slice(bytes)?;
    let obj = value
        .as_object()
        .ok_or("warnings sidecar is not a JSON object")?;
    let mut entries = 0usize;
    for v in obj.values() {
        entries += v.as_array().map_or(0, Vec::len);
    }
    Ok((obj.len(), entries))
}

/// The warnings sidecar as read from disk: where it lives, the
/// exact bytes read (the caller hashes them for the manifest),
/// and its headline counts.
pub struct WarningsSidecar {
    pub path: PathBuf,
    pub bytes: Vec<u8>,
    pub drugs_with_warnings: usize,
    pub warnings: usize,
}

/// Load the warnings sidecar next to the edge file, if present.
pub fn load_warnings(edges_path: &Path) -> Result<Option<WarningsSidecar>> {
    let dir = edges_path.parent().filter(|p| !p.as_os_str().is_empty());
    let path = match dir {
        Some(d) => d.join(WARNINGS_FILENAME),
        None => PathBuf::from(WARNINGS_FILENAME),
    };
    if !path.is_file() {
        return Ok(None);
    }
    let bytes = std::fs::read(&path)?;
    let (drugs_with_warnings, warnings) = warnings_counts(&bytes)?;
    Ok(Some(WarningsSidecar {
        path,
        bytes,
        drugs_with_warnings,
        warnings,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn derives_protein_complex_tissues_from_subunit_intersection() {
        let mut raw = BTreeMap::new();
        raw.insert(
            "PIK3CA".into(),
            vec!["Liver".into(), "Lung".into(), "Skin".into()],
        );
        raw.insert("PIK3R1".into(), vec!["Liver".into(), "Skin".into()]);
        raw.insert("PIK3CA_PIK3R1".into(), vec![]);
        raw.insert("PIK3CA_MISSING".into(), vec![]);
        let map = TissueMap::from_map(raw);
        assert_eq!(map.tissues_of("PIK3CA_PIK3R1"), &["Liver", "Skin"]);
        assert!(map.tissues_of("PIK3CA_MISSING").is_empty());
        assert_eq!(
            map.complete_tissues(&["PIK3CA_PIK3R1".into(), "PIK3CA".into()]),
            vec!["Liver".to_string(), "Skin".to_string()]
        );
    }
}
