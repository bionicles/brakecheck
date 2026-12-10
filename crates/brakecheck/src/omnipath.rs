//! OmniPath ingest (port of ingest.py, following INGEST.md exactly).
//!
//! Filing rules:
//! - ACTIVATES iff is_stimulation True and is_inhibition False
//! - INHIBITS  iff is_stimulation False and is_inhibition True
//! - drop rows where both/neither, is_directed False, either gene
//!   symbol missing, no PMID in references, or source == target
//! - dedup on (source, target, sign): one edge, union of sources and
//!   PMIDs in encounter order, printed paper = first PMID

use std::collections::HashMap;

use serde::{Deserialize, Serialize};

use crate::Result;

/// The exact download recipe from INGEST.md: full signed directed
/// human set, curated `omnipath` dataset only (no pathwayextra /
/// kinaseextra — those carry no literature reference).
pub const OMNIPATH_URL: &str = "https://omnipathdb.org/interactions?datasets=omnipath&organisms=9606&format=tsv&genesymbols=1&fields=sources,references";

/// One deduped signed edge, the shape of `data/edges.json`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Edge {
    pub source: String,
    pub target: String,
    pub sign: String, // "ACTIVATES" or "INHIBITS"
    pub sources: Vec<String>,
    pub pmids: Vec<String>,
    pub paper: String, // "PMID:<first pmid>"
}

/// Row counts at each ingest step, filed so the load is reproducible.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct Counts {
    pub rows_raw: usize,
    pub rows_after_filter: usize,
    pub edges_after_dedup: usize,
    pub genes: usize,
    pub activates: usize,
    pub inhibits: usize,
}

/// The filed edge list file: counts plus edges.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct EdgeFile {
    pub counts: Counts,
    pub edges: Vec<Edge>,
}

impl EdgeFile {
    pub fn from_json(text: &str) -> Result<EdgeFile> {
        Ok(serde_json::from_str(text)?)
    }

    pub fn load(path: &std::path::Path) -> Result<EdgeFile> {
        let text = std::fs::read_to_string(path)?;
        Self::from_json(&text)
    }

    pub fn to_json(&self) -> Result<String> {
        Ok(serde_json::to_string(self)?)
    }
}

/// Download the OmniPath TSV per the INGEST.md recipe.
pub fn download_tsv() -> Result<String> {
    let agent = crate::http_agent();
    let mut resp = agent.get(OMNIPATH_URL).call()?;
    Ok(resp.body_mut().read_to_string()?)
}

/// Extract PMIDs from an OmniPath `references` field: a semicolon list
/// of `SOURCE:PMID` pairs; the PMID is the run of digits after the
/// last colon of each entry (the Python used the regex `:(\d+)$`).
pub fn parse_pmids(references: &str) -> Vec<String> {
    let mut pmids = Vec::new();
    for entry in references.split(';') {
        let entry = entry.trim();
        if entry.is_empty() {
            continue;
        }
        if let Some((_, tail)) = entry.rsplit_once(':') {
            if !tail.is_empty() && tail.bytes().all(|b| b.is_ascii_digit()) {
                pmids.push(tail.to_string());
            }
        }
    }
    pmids
}

fn split_list(field: &str) -> Vec<String> {
    field
        .split(';')
        .map(|s| s.trim().to_string())
        .filter(|s| !s.is_empty())
        .collect()
}

/// Run the ingest over raw OmniPath TSV text: filter, then dedup.
/// Mirrors ingest.py line for line, including encounter-order unions.
pub fn ingest_tsv(tsv: &str) -> Result<EdgeFile> {
    let mut lines = tsv.lines();
    let header_line = lines.next().ok_or("empty TSV: no header row")?;
    let header: Vec<&str> = header_line.split('\t').collect();
    let col = |name: &str| -> Result<usize> {
        header
            .iter()
            .position(|h| *h == name)
            .ok_or_else(|| format!("TSV is missing column {name}").into())
    };
    let (c_directed, c_stim, c_inhib, c_src, c_tgt, c_sources, c_refs) = (
        col("is_directed")?,
        col("is_stimulation")?,
        col("is_inhibition")?,
        col("source_genesymbol")?,
        col("target_genesymbol")?,
        col("sources")?,
        col("references")?,
    );
    fn get<'a>(fields: &[&'a str], idx: usize) -> &'a str {
        fields.get(idx).copied().unwrap_or("")
    }

    let mut counts = Counts::default();
    // Kept rows, in encounter order: (src, tgt, sign, sources, pmids).
    type KeptRow = (String, String, String, Vec<String>, Vec<String>);
    let mut kept: Vec<KeptRow> = Vec::new();
    for line in lines {
        if line.is_empty() {
            continue;
        }
        counts.rows_raw += 1;
        let fields: Vec<&str> = line.split('\t').collect();
        if get(&fields, c_directed) != "True" {
            continue;
        }
        let stim = get(&fields, c_stim) == "True";
        let inhib = get(&fields, c_inhib) == "True";
        let sign = match (stim, inhib) {
            (true, false) => "ACTIVATES",
            (false, true) => "INHIBITS",
            _ => continue,
        };
        let src = get(&fields, c_src).trim();
        let tgt = get(&fields, c_tgt).trim();
        if src.is_empty() || tgt.is_empty() || src == tgt {
            continue;
        }
        let pmids = parse_pmids(get(&fields, c_refs));
        if pmids.is_empty() {
            continue;
        }
        let sources = split_list(get(&fields, c_sources));
        kept.push((src.to_string(), tgt.to_string(), sign.to_string(), sources, pmids));
    }
    counts.rows_after_filter = kept.len();

    // Dedup on (source, target, sign), unioning sources and PMIDs in
    // encounter order — the Python used an insertion-ordered dict.
    let mut index: HashMap<(String, String, String), usize> = HashMap::new();
    let mut edges: Vec<Edge> = Vec::new();
    for (src, tgt, sign, sources, pmids) in kept {
        let key = (src.clone(), tgt.clone(), sign.clone());
        let slot = match index.get(&key) {
            Some(&i) => i,
            None => {
                let i = edges.len();
                index.insert(key, i);
                edges.push(Edge {
                    source: src,
                    target: tgt,
                    sign,
                    sources: Vec::new(),
                    pmids: Vec::new(),
                    paper: String::new(),
                });
                i
            }
        };
        let e = &mut edges[slot];
        for s in sources {
            if !e.sources.contains(&s) {
                e.sources.push(s);
            }
        }
        for p in pmids {
            if !e.pmids.contains(&p) {
                e.pmids.push(p);
            }
        }
    }
    for e in &mut edges {
        e.paper = format!("PMID:{}", e.pmids[0]);
    }

    counts.edges_after_dedup = edges.len();
    let mut genes = std::collections::HashSet::new();
    for e in &edges {
        genes.insert(&e.source);
        genes.insert(&e.target);
    }
    counts.genes = genes.len();
    counts.activates = edges.iter().filter(|e| e.sign == "ACTIVATES").count();
    counts.inhibits = edges.iter().filter(|e| e.sign == "INHIBITS").count();

    Ok(EdgeFile { counts, edges })
}
