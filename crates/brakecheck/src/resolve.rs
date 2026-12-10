//! Name resolution: the ONE shared search function for the
//! whole tool (the user's DRY rule). The `find` command is a
//! thin wrapper over [`resolve`], and `check` / `influence`
//! call the same function whenever an input name misses, so a
//! trade name, a previous gene symbol, or a one-letter typo
//! behaves identically everywhere.
//!
//! Candidates are the names that actually exist in the opened
//! store (Drug names, Gene symbols, Disease names), enriched
//! with aliases from the Open Targets sidecar
//! (`opentargets_aliases.json`, next to the edge file) when it
//! is present: drug synonyms and trade names keyed by ChEMBL
//! id, gene previous symbols / synonyms / protein names keyed
//! by approved symbol, disease synonyms keyed by disease id.
//! Without the sidecar the resolver runs store-only and the
//! demo still works.
//!
//! Ranking is deterministic. Tiers, best first: exact
//! (canonical name, case-insensitive), then alias exact, then
//! prefix, then substring, then fuzzy. Prefix, substring and
//! fuzzy consider the canonical name and the aliases; within
//! a tier a canonical hit beats an alias hit, then smaller
//! edit distance, then name. Fuzzy is plain Levenshtein with
//! a small threshold that grows with the query length (see
//! [`fuzzy_threshold`]).

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use relate::Connection;
use serde::Deserialize;

use crate::store::{rows_as_maps, value_as_str};
use crate::Result;

/// What kind of node a candidate (or an input) names.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Kind {
    Drug,
    Gene,
    Disease,
}

impl Kind {
    pub fn as_str(&self) -> &'static str {
        match self {
            Kind::Drug => "drug",
            Kind::Gene => "gene",
            Kind::Disease => "disease",
        }
    }

    pub fn parse(s: &str) -> Option<Kind> {
        match s.to_lowercase().as_str() {
            "drug" => Some(Kind::Drug),
            "gene" => Some(Kind::Gene),
            "disease" => Some(Kind::Disease),
            _ => None,
        }
    }
}

/// One resolvable name in the store.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Candidate {
    /// The canonical name as stored (drugs are uppercase,
    /// genes are symbols, diseases are display names).
    pub name: String,
    pub kind: Kind,
    /// ChEMBL id for drugs, MONDO id for diseases, Ensembl id
    /// for genes when the sidecar supplied one.
    pub id: Option<String>,
    /// Aliases from the sidecar (empty without one).
    pub aliases: Vec<String>,
}

/// How a match was made, best first.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Tier {
    Exact,
    AliasExact,
    Prefix,
    Substring,
    Fuzzy,
}

impl Tier {
    pub fn as_str(&self) -> &'static str {
        match self {
            Tier::Exact => "exact",
            Tier::AliasExact => "alias",
            Tier::Prefix => "prefix",
            Tier::Substring => "substring",
            Tier::Fuzzy => "fuzzy",
        }
    }
}

/// One ranked match against a candidate.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Match {
    pub name: String,
    pub kind: Kind,
    pub id: Option<String>,
    pub tier: Tier,
    /// The alias the hit came through, when it was not the
    /// canonical name itself.
    pub via_alias: Option<String>,
    /// Edit distance for fuzzy matches.
    pub distance: Option<usize>,
}

/// Levenshtein edit distance over chars (implemented here so
/// the resolver needs no new crates).
pub fn levenshtein(a: &str, b: &str) -> usize {
    let a: Vec<char> = a.chars().collect();
    let b: Vec<char> = b.chars().collect();
    if a.is_empty() {
        return b.len();
    }
    if b.is_empty() {
        return a.len();
    }
    let mut prev: Vec<usize> = (0..=b.len()).collect();
    let mut cur: Vec<usize> = vec![0; b.len() + 1];
    for (i, ca) in a.iter().enumerate() {
        cur[0] = i + 1;
        for (j, cb) in b.iter().enumerate() {
            let cost = if ca == cb { 0 } else { 1 };
            cur[j + 1] = (prev[j + 1] + 1).min(cur[j] + 1).min(prev[j] + cost);
        }
        std::mem::swap(&mut prev, &mut cur);
    }
    prev[b.len()]
}

/// The fuzzy threshold: a small number of edits, growing with
/// the query length (roughly one edit per three characters,
/// at least one, at most three).
pub fn fuzzy_threshold(query_len: usize) -> usize {
    (query_len / 3).clamp(1, 3)
}

/// The best tier at which `query` hits one name (canonical or
/// alias), or None. `via` is the alias when the hit came
/// through one.
fn best_hit(query_l: &str, name: &str, aliases: &[String]) -> Option<(Tier, Option<String>, Option<usize>)> {
    let name_l = name.to_lowercase();
    if name_l == query_l {
        return Some((Tier::Exact, None, None));
    }
    for a in aliases {
        if a.to_lowercase() == query_l {
            return Some((Tier::AliasExact, Some(a.clone()), None));
        }
    }
    if !query_l.is_empty() && name_l.starts_with(query_l) {
        return Some((Tier::Prefix, None, None));
    }
    for a in aliases {
        if !query_l.is_empty() && a.to_lowercase().starts_with(query_l) {
            return Some((Tier::Prefix, Some(a.clone()), None));
        }
    }
    if !query_l.is_empty() && name_l.contains(query_l) {
        return Some((Tier::Substring, None, None));
    }
    for a in aliases {
        if !query_l.is_empty() && a.to_lowercase().contains(query_l) {
            return Some((Tier::Substring, Some(a.clone()), None));
        }
    }
    let threshold = fuzzy_threshold(query_l.chars().count());
    let mut best: Option<(usize, Option<String>)> = None;
    let d = levenshtein(query_l, &name_l);
    if d <= threshold {
        best = Some((d, None));
    }
    for a in aliases {
        let d = levenshtein(query_l, &a.to_lowercase());
        if d <= threshold && best.as_ref().is_none_or(|(bd, _)| d < *bd) {
            best = Some((d, Some(a.clone())));
        }
    }
    best.map(|(d, via)| (Tier::Fuzzy, via, Some(d)))
}

/// THE search function. Ranked matches for `query` over
/// `candidates`, best first; empty when nothing is within the
/// fuzzy threshold either. Deterministic: tier, then canonical
/// before alias, then edit distance, then name, then kind.
pub fn resolve(query: &str, candidates: &[Candidate]) -> Vec<Match> {
    let q = query.trim().to_lowercase();
    if q.is_empty() {
        return Vec::new();
    }
    let mut out: Vec<Match> = Vec::new();
    for c in candidates {
        if let Some((tier, via_alias, distance)) = best_hit(&q, &c.name, &c.aliases) {
            out.push(Match {
                name: c.name.clone(),
                kind: c.kind,
                id: c.id.clone(),
                tier,
                via_alias,
                distance,
            });
        }
    }
    out.sort_by(|a, b| {
        a.tier
            .cmp(&b.tier)
            .then(a.via_alias.is_some().cmp(&b.via_alias.is_some()))
            .then(a.distance.unwrap_or(0).cmp(&b.distance.unwrap_or(0)))
            .then(a.name.to_lowercase().cmp(&b.name.to_lowercase()))
            .then(a.kind.cmp(&b.kind))
    });
    out
}

/// The `n` nearest candidates by raw edit distance, ignoring
/// the fuzzy threshold — for "no match; closest:" messages.
pub fn closest(query: &str, candidates: &[Candidate], n: usize) -> Vec<Match> {
    let q = query.trim().to_lowercase();
    let mut scored: Vec<Match> = candidates
        .iter()
        .map(|c| {
            let mut d = levenshtein(&q, &c.name.to_lowercase());
            let mut via = None;
            for a in &c.aliases {
                let da = levenshtein(&q, &a.to_lowercase());
                if da < d {
                    d = da;
                    via = Some(a.clone());
                }
            }
            Match {
                name: c.name.clone(),
                kind: c.kind,
                id: c.id.clone(),
                tier: Tier::Fuzzy,
                via_alias: via,
                distance: Some(d),
            }
        })
        .collect();
    scored.sort_by(|a, b| {
        a.distance
            .unwrap_or(usize::MAX)
            .cmp(&b.distance.unwrap_or(usize::MAX))
            .then(a.name.to_lowercase().cmp(&b.name.to_lowercase()))
            .then(a.kind.cmp(&b.kind))
    });
    scored.truncate(n);
    scored
}

/// The outcome of resolving one input against one expected
/// kind, the decision `check` / `influence` act on.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum UniqueResolution {
    /// An exact canonical hit: proceed silently.
    Exact(Match),
    /// One clear non-exact winner: proceed, with a note.
    Resolved(Match),
    /// Several candidates tie at the best tier: run nothing.
    Ambiguous(Vec<Match>),
    /// Nothing in this kind is even fuzzily close.
    NoMatch,
}

/// Resolve `query` against only the candidates of `kind`.
pub fn resolve_unique(query: &str, candidates: &[Candidate], kind: Kind) -> UniqueResolution {
    let in_kind: Vec<Candidate> = candidates
        .iter()
        .filter(|c| c.kind == kind)
        .cloned()
        .collect();
    let matches = resolve(query, &in_kind);
    let Some(first) = matches.first() else {
        return UniqueResolution::NoMatch;
    };
    if first.tier == Tier::Exact {
        return UniqueResolution::Exact(first.clone());
    }
    let best_tier = first.tier;
    let top: Vec<Match> = matches
        .into_iter()
        .filter(|m| m.tier == best_tier)
        .collect();
    if top.len() == 1 {
        UniqueResolution::Resolved(top.into_iter().next().unwrap())
    } else {
        UniqueResolution::Ambiguous(top)
    }
}

// ---------------------------------------------------------------------
// The aliases sidecar
// ---------------------------------------------------------------------

/// File name of the sidecar inside the data directory.
pub const ALIASES_FILENAME: &str = "opentargets_aliases.json";

/// Where the sidecar lives for a given edge file: the same
/// directory (the data directory), like the tissue sidecar.
pub fn aliases_path(edges_path: &Path) -> PathBuf {
    let dir = edges_path.parent().filter(|p| !p.as_os_str().is_empty());
    match dir {
        Some(d) => d.join(ALIASES_FILENAME),
        None => PathBuf::from(ALIASES_FILENAME),
    }
}

#[derive(Debug, Deserialize)]
struct AliasDrug {
    id: String,
    #[allow(dead_code)]
    name: String,
    #[serde(default)]
    aliases: Vec<String>,
}

#[derive(Debug, Deserialize)]
struct AliasGene {
    id: String,
    symbol: String,
    #[serde(default)]
    aliases: Vec<String>,
}

#[derive(Debug, Deserialize)]
struct AliasDisease {
    id: String,
    #[allow(dead_code)]
    name: String,
    #[serde(default)]
    aliases: Vec<String>,
}

#[derive(Debug, Deserialize)]
struct AliasFile {
    #[serde(default)]
    drugs: Vec<AliasDrug>,
    #[serde(default)]
    genes: Vec<AliasGene>,
    #[serde(default)]
    diseases: Vec<AliasDisease>,
}

/// Aliases keyed for enrichment: drugs and diseases by their
/// store id, genes by uppercase approved symbol.
#[derive(Debug, Clone, Default)]
pub struct Aliases {
    drugs_by_id: HashMap<String, Vec<String>>,
    genes_by_symbol: HashMap<String, Vec<String>>,
    gene_id_by_symbol: HashMap<String, String>,
    diseases_by_id: HashMap<String, Vec<String>>,
}

impl Aliases {
    /// Parse the sidecar's JSON bytes.
    pub fn from_json(bytes: &[u8]) -> Result<Aliases> {
        let file: AliasFile = serde_json::from_slice(bytes)?;
        let mut out = Aliases::default();
        for d in file.drugs {
            out.drugs_by_id.insert(d.id, d.aliases);
        }
        for g in file.genes {
            out.gene_id_by_symbol
                .insert(g.symbol.to_uppercase(), g.id);
            out.genes_by_symbol.insert(g.symbol.to_uppercase(), g.aliases);
        }
        for d in file.diseases {
            out.diseases_by_id.insert(d.id, d.aliases);
        }
        Ok(out)
    }

    /// Build directly (tests, small fixtures).
    pub fn from_parts(
        drugs_by_id: HashMap<String, Vec<String>>,
        genes_by_symbol: HashMap<String, Vec<String>>,
        diseases_by_id: HashMap<String, Vec<String>>,
    ) -> Aliases {
        Aliases {
            drugs_by_id,
            genes_by_symbol: genes_by_symbol
                .into_iter()
                .map(|(symbol, aliases)| (symbol.to_uppercase(), aliases))
                .collect(),
            gene_id_by_symbol: HashMap::new(),
            diseases_by_id,
        }
    }

    fn aliases_for(&self, kind: Kind, name: &str, id: Option<&str>) -> Vec<String> {
        let raw: &[String] = match kind {
            Kind::Drug => id
                .and_then(|i| self.drugs_by_id.get(i))
                .map(Vec::as_slice)
                .unwrap_or(&[]),
            Kind::Disease => id
                .and_then(|i| self.diseases_by_id.get(i))
                .map(Vec::as_slice)
                .unwrap_or(&[]),
            Kind::Gene => self
                .genes_by_symbol
                .get(&name.to_uppercase())
                .map(Vec::as_slice)
                .unwrap_or(&[]),
        };
        // An alias that merely restates the canonical name is
        // not an alias.
        raw.iter()
            .filter(|a| !a.eq_ignore_ascii_case(name))
            .cloned()
            .collect()
    }

    fn gene_id(&self, symbol: &str) -> Option<String> {
        self.gene_id_by_symbol.get(&symbol.to_uppercase()).cloned()
    }

    /// Aliases for one gene symbol, canonical-name hits
    /// removed (for callers building gene candidates without
    /// a store).
    pub fn gene_aliases(&self, symbol: &str) -> Vec<String> {
        self.aliases_for(Kind::Gene, symbol, None)
    }

    /// The Ensembl id the sidecar files for one gene symbol.
    pub fn gene_id_for(&self, symbol: &str) -> Option<String> {
        self.gene_id(symbol)
    }
}

/// Load the aliases sidecar next to the edge file. Ok(None)
/// when it is simply not there (store-only resolution); an
/// error only when it exists but does not parse.
pub fn load_aliases(edges_path: &Path) -> Result<Option<Aliases>> {
    let path = aliases_path(edges_path);
    if !path.is_file() {
        return Ok(None);
    }
    let bytes = std::fs::read(&path)?;
    Ok(Some(Aliases::from_json(&bytes)?))
}

// ---------------------------------------------------------------------
// Candidate set from the store
// ---------------------------------------------------------------------

/// Every Drug name, Gene symbol and Disease name in the
/// store, enriched with sidecar aliases when available. This
/// is the candidate set [`resolve`] searches.
pub fn candidates_from_store(
    conn: &mut Connection,
    aliases: Option<&Aliases>,
) -> Result<Vec<Candidate>> {
    let mut out: Vec<Candidate> = Vec::new();
    let push_rows = |conn: &mut Connection,
                         cypher: &str,
                         kind: Kind,
                         with_id: bool,
                         out: &mut Vec<Candidate>|
     -> Result<()> {
        let res = conn.query(cypher)?;
        for row in rows_as_maps(&res) {
            let Some(name) = value_as_str(&row["name"]).map(str::to_string) else {
                continue;
            };
            let mut id = if with_id {
                value_as_str(&row["id"]).map(str::to_string)
            } else {
                None
            };
            if kind == Kind::Gene && id.is_none() {
                if let Some(a) = aliases {
                    id = a.gene_id(&name);
                }
            }
            let alias_list = aliases
                .map(|a| a.aliases_for(kind, &name, id.as_deref()))
                .unwrap_or_default();
            out.push(Candidate {
                name,
                kind,
                id,
                aliases: alias_list,
            });
        }
        Ok(())
    };
    push_rows(
        conn,
        "MATCH (d:Drug) RETURN d.name AS name, d.id AS id",
        Kind::Drug,
        true,
        &mut out,
    )?;
    push_rows(
        conn,
        "MATCH (g:Gene) RETURN g.symbol AS name",
        Kind::Gene,
        false,
        &mut out,
    )?;
    push_rows(
        conn,
        "MATCH (x:Disease) RETURN x.name AS name, x.id AS id",
        Kind::Disease,
        true,
        &mut out,
    )?;
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cand(name: &str, kind: Kind, aliases: &[&str]) -> Candidate {
        Candidate {
            name: name.to_string(),
            kind,
            id: None,
            aliases: aliases.iter().map(|s| s.to_string()).collect(),
        }
    }

    #[test]
    fn levenshtein_basics() {
        assert_eq!(levenshtein("", ""), 0);
        assert_eq!(levenshtein("abc", ""), 3);
        assert_eq!(levenshtein("", "abc"), 3);
        assert_eq!(levenshtein("kitten", "sitting"), 3);
        assert_eq!(levenshtein("dupilumab", "dupilumabb"), 1);
        assert_eq!(levenshtein("stat6", "stat6"), 0);
    }

    #[test]
    fn tiers_rank_in_order() {
        let cands = vec![
            cand("DUPILUMAB", Kind::Drug, &["Dupixent"]),
            cand("DUPIXENT-PLACEHOLDER", Kind::Drug, &[]),
        ];
        // exact
        let m = resolve("dupilumab", &cands);
        assert_eq!(m[0].name, "DUPILUMAB");
        assert_eq!(m[0].tier, Tier::Exact);
        // alias exact
        let m = resolve("Dupixent", &cands);
        assert_eq!(m[0].name, "DUPILUMAB");
        assert_eq!(m[0].tier, Tier::AliasExact);
        assert_eq!(m[0].via_alias.as_deref(), Some("Dupixent"));
        // prefix
        let m = resolve("dupi", &cands);
        assert_eq!(m[0].tier, Tier::Prefix);
        // fuzzy
        let m = resolve("dupilumabb", &cands);
        assert_eq!(m[0].name, "DUPILUMAB");
        assert_eq!(m[0].tier, Tier::Fuzzy);
        assert_eq!(m[0].distance, Some(1));
    }

    #[test]
    fn unique_resolution_decisions() {
        let cands = vec![
            cand("DUPILUMAB", Kind::Drug, &["Dupixent"]),
            cand("AFATINIB", Kind::Drug, &[]),
            cand("STAT6", Kind::Gene, &[]),
        ];
        assert!(matches!(
            resolve_unique("DUPILUMAB", &cands, Kind::Drug),
            UniqueResolution::Exact(_)
        ));
        match resolve_unique("Dupixent", &cands, Kind::Drug) {
            UniqueResolution::Resolved(m) => assert_eq!(m.name, "DUPILUMAB"),
            other => panic!("expected Resolved, got {other:?}"),
        }
        // a gene symbol asked as a drug: no in-kind match at all
        assert_eq!(
            resolve_unique("STAT6", &cands, Kind::Drug),
            UniqueResolution::NoMatch
        );
    }
}
