//! Tissue-expression sidecar: gene -> tissues where the gene is
//! expressed, from Open Targets baseline_expression, filed by a
//! separate build as `opentargets_tissue_expression.json` in the
//! data directory (next to the edge file). Shape: a JSON object
//! mapping each gene symbol to a list of tissue names.
//!
//! The sidecar is optional. When it is absent the tool runs
//! without tissue data and the provenance stamp says so; when a
//! `--tissue` filter is requested but the sidecar is missing,
//! that is an error (the caller asked for data that is not
//! there).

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
        Ok(TissueMap { by_gene })
    }

    /// Build a map directly (tests, small fixtures).
    pub fn from_map(by_gene: BTreeMap<String, Vec<String>>) -> TissueMap {
        TissueMap { by_gene }
    }

    /// Tissues where `gene` is expressed; empty when the gene is
    /// not in the sidecar at all.
    pub fn tissues_of(&self, gene: &str) -> &[String] {
        self.by_gene.get(gene).map(Vec::as_slice).unwrap_or(&[])
    }

    pub fn gene_count(&self) -> usize {
        self.by_gene.len()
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
        let Some(first) = iter.next() else { return Vec::new() };
        let mut acc: BTreeSet<String> = self.tissues_of(first).iter().cloned().collect();
        for gene in iter {
            let tissues: BTreeSet<String> = self.tissues_of(gene).iter().cloned().collect();
            acc = acc.intersection(&tissues).cloned().collect();
            if acc.is_empty() {
                break;
            }
        }
        acc.into_iter().collect()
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

/// A second sidecar filed by the same family of builds: drug
/// warnings keyed by ChEMBL id (`opentargets_drug_warnings.json`,
/// each value a list of warning objects). The influence run does
/// not reason over warnings; it reads the file when present so
/// the run manifest can hash and count what was on disk.
pub const WARNINGS_FILENAME: &str = "opentargets_drug_warnings.json";

/// (drugs with warnings, total warning entries) in the warnings
/// sidecar bytes.
pub fn warnings_counts(bytes: &[u8]) -> Result<(usize, usize)> {
    let value: serde_json::Value = serde_json::from_slice(bytes)?;
    let obj = value.as_object().ok_or("warnings sidecar is not a JSON object")?;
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
    Ok(Some(WarningsSidecar { path, bytes, drugs_with_warnings, warnings }))
}
