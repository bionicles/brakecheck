//! Name resolution: the single shared search function for the
//! whole tool. `find` wraps [`resolve`], and `check` / `influence`
//! / `mcp` call [`resolve_unique`] whenever an input misses an
//! exact canonical name.
//!
//! Safety rule: [`resolve_unique`] ONLY auto-proceeds on an exact
//! canonical name ([`Tier::Exact`]) or a unique exact alias
//! ([`Tier::AliasExact`], such as trade name `Dupixent` → `DUPILUMAB`
//! or previous symbol `ERBB1` → `EGFR`). Prefix, substring, and
//! fuzzy matches are NEVER silently substituted for a drug or gene;
//! instead they return [`UniqueResolution::Suggested`] or
//! [`UniqueResolution::Ambiguous`] so the caller prints suggestions
//! and exits non-zero.
//!
//! Candidates and their cleaned aliases are loaded directly from
//! the Relate store (`d.aliases`, `g.aliases`, `x.aliases`), with
//! optional enrichment from `opentargets_aliases.json` when opening
//! a store built without embedded aliases.

use std::collections::{HashMap, HashSet};
use std::path::{Path, PathBuf};

use relate::Connection;
use serde::{Deserialize, Serialize};

use crate::store::{params, rows_as_maps, str_value, value_as_str, value_as_string_list};
use crate::Result;

/// What kind of node a candidate (or an input) names.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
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
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Candidate {
    /// The canonical name as stored (drugs are uppercase,
    /// genes are symbols, diseases are display names).
    pub name: String,
    pub kind: Kind,
    /// ChEMBL id for drugs, MONDO id for diseases, Ensembl id
    /// for genes when available.
    pub id: Option<String>,
    /// Cleaned aliases (stored on the node in Relate or loaded from sidecar).
    pub aliases: Vec<String>,
}

/// How a match was made, best first.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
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
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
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

/// Audit trail of how a CLI / MCP input was resolved to a canonical name.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ResolutionRecord {
    pub input: String,
    pub canonical: String,
    pub kind: Kind,
    pub tier: Tier,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub via_alias: Option<String>,
}

/// Levenshtein edit distance over chars.
pub fn levenshtein(a: &str, b: &str) -> usize {
    let a: Vec<char> = a.chars().collect();
    let b: Vec<char> = b.chars().collect();
    levenshtein_chars(&a, &b)
}

fn levenshtein_chars(a: &[char], b: &[char]) -> usize {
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

/// Bounded Levenshtein over pre-collected char slices: returns `None`
/// immediately if `|a.len() - b.len()| > max_dist` or as soon as every
/// cell in a DP row exceeds `max_dist`.
fn levenshtein_bounded(a: &[char], b: &[char], max_dist: usize) -> Option<usize> {
    if a.len().abs_diff(b.len()) > max_dist {
        return None;
    }
    if a.is_empty() {
        return (b.len() <= max_dist).then_some(b.len());
    }
    if b.is_empty() {
        return (a.len() <= max_dist).then_some(a.len());
    }
    let mut prev: Vec<usize> = (0..=b.len()).collect();
    let mut cur: Vec<usize> = vec![0; b.len() + 1];
    for (i, ca) in a.iter().enumerate() {
        cur[0] = i + 1;
        let mut row_min = cur[0];
        for (j, cb) in b.iter().enumerate() {
            let cost = if ca == cb { 0 } else { 1 };
            let val = (prev[j + 1] + 1).min(cur[j] + 1).min(prev[j] + cost);
            cur[j + 1] = val;
            if val < row_min {
                row_min = val;
            }
        }
        if row_min > max_dist {
            return None;
        }
        std::mem::swap(&mut prev, &mut cur);
    }
    let d = prev[b.len()];
    (d <= max_dist).then_some(d)
}

/// The fuzzy threshold: a small number of edits, growing with
/// the query length (at least 1, at most 3).
pub fn fuzzy_threshold(query_len: usize) -> usize {
    (query_len / 3).clamp(1, 3)
}

/// The best tier at which `query` hits one name (canonical or
/// alias), or None.
fn best_hit(
    query_l: &str,
    query_chars: &[char],
    threshold: usize,
    name: &str,
    aliases: &[String],
) -> Option<(Tier, Option<String>, Option<usize>)> {
    let name_l = name.to_lowercase();
    if name_l == query_l {
        return Some((Tier::Exact, None, None));
    }
    let aliases_l: Vec<String> = aliases.iter().map(|a| a.to_lowercase()).collect();
    for (orig, a_l) in aliases.iter().zip(&aliases_l) {
        if a_l == query_l {
            return Some((Tier::AliasExact, Some(orig.clone()), None));
        }
    }
    if !query_l.is_empty() && name_l.starts_with(query_l) {
        return Some((Tier::Prefix, None, None));
    }
    for (orig, a_l) in aliases.iter().zip(&aliases_l) {
        if !query_l.is_empty() && a_l.starts_with(query_l) {
            return Some((Tier::Prefix, Some(orig.clone()), None));
        }
    }
    if !query_l.is_empty() && name_l.contains(query_l) {
        return Some((Tier::Substring, None, None));
    }
    for (orig, a_l) in aliases.iter().zip(&aliases_l) {
        if !query_l.is_empty() && a_l.contains(query_l) {
            return Some((Tier::Substring, Some(orig.clone()), None));
        }
    }
    let mut best: Option<(usize, Option<String>)> = None;
    let name_chars: Vec<char> = name_l.chars().collect();
    if let Some(d) = levenshtein_bounded(query_chars, &name_chars, threshold) {
        best = Some((d, None));
    }
    for (orig, a_l) in aliases.iter().zip(&aliases_l) {
        let limit = match best {
            Some((0, _)) => break,
            Some((bd, _)) => bd - 1,
            None => threshold,
        };
        let a_chars: Vec<char> = a_l.chars().collect();
        if let Some(d) = levenshtein_bounded(query_chars, &a_chars, limit) {
            best = Some((d, Some(orig.clone())));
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
    let q_chars: Vec<char> = q.chars().collect();
    let threshold = fuzzy_threshold(q_chars.len());
    let mut out: Vec<Match> = Vec::new();
    for c in candidates {
        if let Some((tier, via_alias, distance)) =
            best_hit(&q, &q_chars, threshold, &c.name, &c.aliases)
        {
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

/// The `n` nearest candidates by raw edit distance (against canonical
/// names and aliases), ignoring the fuzzy threshold. Pass an in-kind
/// slice when suggesting replacements for a missed drug or gene.
pub fn closest(query: &str, candidates: &[Candidate], n: usize) -> Vec<Match> {
    let q = query.trim().to_lowercase();
    let q_chars: Vec<char> = q.chars().collect();
    let mut scored: Vec<Match> = candidates
        .iter()
        .map(|c| {
            let name_chars: Vec<char> = c.name.to_lowercase().chars().collect();
            let mut d = levenshtein_chars(&q_chars, &name_chars);
            let mut via = None;
            for a in &c.aliases {
                if d == 0 {
                    break;
                }
                let a_chars: Vec<char> = a.to_lowercase().chars().collect();
                if let Some(da) = levenshtein_bounded(&q_chars, &a_chars, d - 1) {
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
            .then(a.via_alias.is_some().cmp(&b.via_alias.is_some()))
            .then(a.name.to_lowercase().cmp(&b.name.to_lowercase()))
            .then(a.kind.cmp(&b.kind))
    });
    scored.truncate(n);
    scored
}

/// The outcome of resolving one input against one expected kind.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum UniqueResolution {
    /// An exact canonical hit: proceed silently.
    Exact(Match),
    /// A unique exact alias hit (trade name or previous symbol):
    /// proceed and record the resolution explicitly.
    Resolved(Match),
    /// Several candidates matched at the best tier (e.g. multiple
    /// drugs share a trade name or fragment): run nothing.
    Ambiguous(Vec<Match>),
    /// No exact or exact-alias match; only weaker prefix, substring,
    /// or fuzzy near-matches exist. Never silently substitute — show
    /// suggestions and exit non-zero.
    Suggested(Vec<Match>),
    /// Nothing in this kind is even fuzzily close.
    NoMatch,
}

/// Resolve `query` against only the candidates of `kind`.
///
/// Safety invariant: ONLY [`Tier::Exact`] and unique [`Tier::AliasExact`]
/// auto-resolve. Prefix, substring, and fuzzy hits NEVER silently swap
/// in a different drug or gene.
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
    match first.tier {
        Tier::Exact => UniqueResolution::Exact(first.clone()),
        Tier::AliasExact => {
            let top: Vec<Match> = matches
                .into_iter()
                .filter(|m| m.tier == Tier::AliasExact)
                .collect();
            if top.len() == 1 {
                UniqueResolution::Resolved(top.into_iter().next().unwrap())
            } else {
                UniqueResolution::Ambiguous(top)
            }
        }
        best_tier => {
            // Never silently substitute on Prefix, Substring, or Fuzzy!
            // If multiple candidates share a Prefix/Substring tier (like "TINIB"),
            // report Ambiguous; otherwise return Suggested so the CLI says
            // "no exact match; did you mean ...?" and exits non-zero.
            let top: Vec<Match> = matches
                .iter()
                .filter(|m| m.tier == best_tier)
                .take(10)
                .cloned()
                .collect();
            if (best_tier == Tier::Prefix || best_tier == Tier::Substring) && top.len() > 1 {
                UniqueResolution::Ambiguous(top)
            } else {
                let mut suggestions: Vec<Match> = matches.into_iter().take(5).collect();
                // Deduplicate in case of duplicate names across ChEMBL ids.
                suggestions.dedup_by(|a, b| a.name == b.name && a.kind == b.kind && a.id == b.id);
                UniqueResolution::Suggested(suggestions)
            }
        }
    }
}

/// Query Relate's built-in Lucene fulltext index (`entity_names`)
/// directly for fast candidate retrieval over `symbol`, `name`, and
/// `aliases` without scanning every node in the store.
pub fn fulltext_query(
    conn: &mut Connection,
    query: &str,
    limit: usize,
) -> Result<Vec<(Candidate, f64)>> {
    let q = query.trim();
    if q.is_empty() {
        return Ok(Vec::new());
    }
    // Escape Lucene special syntax characters so arbitrary drug/gene
    // punctuation (hyphens, parens, brackets) never throws a parse error.
    let escaped: String = q
        .chars()
        .map(|c| {
            if matches!(
                c,
                '+' | '-'
                    | '!'
                    | '('
                    | ')'
                    | '{'
                    | '}'
                    | '['
                    | ']'
                    | '^'
                    | '"'
                    | '~'
                    | '*'
                    | '?'
                    | ':'
                    | '\\'
                    | '/'
            ) {
                format!("\\{c}")
            } else {
                c.to_string()
            }
        })
        .collect();
    let res = conn.query_with_params(
        "CALL db.index.fulltext.queryNodes('entity_names', $q, {limit: $lim}) \
         YIELD node, score \
         RETURN labels(node) AS lbls, coalesce(node.symbol, node.name) AS name, \
                node.id AS id, node.aliases AS aliases, score",
        params(vec![
            ("q", str_value(&escaped)),
            ("lim", relate::Value::Int(limit as i64)),
        ]),
    )?;
    let mut out = Vec::new();
    for row in rows_as_maps(&res) {
        let lbls = value_as_string_list(&row["lbls"]);
        let kind = if lbls.iter().any(|l| l == "Drug") {
            Kind::Drug
        } else if lbls.iter().any(|l| l == "Gene") {
            Kind::Gene
        } else if lbls.iter().any(|l| l == "Disease") {
            Kind::Disease
        } else {
            continue;
        };
        let Some(name) = value_as_str(&row["name"]).map(str::to_string) else {
            continue;
        };
        let id = value_as_str(&row["id"]).map(str::to_string);
        let aliases = value_as_string_list(&row["aliases"]);
        let score = match row.get("score") {
            Some(relate::Value::Float(f)) => *f,
            Some(relate::Value::Int(i)) => *i as f64,
            _ => 0.0,
        };
        out.push((
            Candidate {
                name,
                kind,
                id,
                aliases,
            },
            score,
        ));
    }
    Ok(out)
}

// ---------------------------------------------------------------------
// The aliases sidecar (used at `load` time to embed aliases into Relate,
// and as an optional fallback for legacy stores without node aliases)
// ---------------------------------------------------------------------

/// File name of the sidecar inside the data directory.
pub const ALIASES_FILENAME: &str = "opentargets_aliases.json";

/// Where the sidecar lives for a given edge file: the same directory.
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
    /// Parse the sidecar's JSON bytes. Drops cross-entity canonical
    /// name collisions (another drug's canonical name appearing in a
    /// drug's synonym list, or another gene's canonical HGNC symbol
    /// appearing in a gene's alias list).
    pub fn from_json(bytes: &[u8]) -> Result<Aliases> {
        let file: AliasFile = serde_json::from_slice(bytes)?;
        let canonical_drugs: HashSet<String> =
            file.drugs.iter().map(|d| d.name.to_lowercase()).collect();
        let canonical_genes: HashSet<String> =
            file.genes.iter().map(|g| g.symbol.to_uppercase()).collect();

        let mut out = Aliases::default();
        for d in file.drugs {
            let own = d.name.to_lowercase();
            let filtered: Vec<String> = d
                .aliases
                .into_iter()
                .filter(|a| {
                    let al = a.to_lowercase();
                    al != own && !canonical_drugs.contains(&al)
                })
                .collect();
            out.drugs_by_id.insert(d.id, filtered);
        }
        for g in file.genes {
            let own = g.symbol.to_uppercase();
            let filtered: Vec<String> = g
                .aliases
                .into_iter()
                .filter(|a| {
                    let au = a.to_uppercase();
                    au != own && !canonical_genes.contains(&au)
                })
                .collect();
            out.gene_id_by_symbol.insert(own.clone(), g.id);
            out.genes_by_symbol.insert(own, filtered);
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

    pub fn aliases_for(&self, kind: Kind, name: &str, id: Option<&str>) -> Vec<String> {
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
        raw.iter()
            .filter(|a| !a.eq_ignore_ascii_case(name))
            .cloned()
            .collect()
    }

    fn gene_id(&self, symbol: &str) -> Option<String> {
        self.gene_id_by_symbol.get(&symbol.to_uppercase()).cloned()
    }

    /// Aliases for one gene symbol, canonical-name hits removed.
    pub fn gene_aliases(&self, symbol: &str) -> Vec<String> {
        self.aliases_for(Kind::Gene, symbol, None)
    }

    /// The Ensembl id the sidecar files for one gene symbol.
    pub fn gene_id_for(&self, symbol: &str) -> Option<String> {
        self.gene_id(symbol)
    }
}

/// Load the aliases sidecar next to the edge file. Ok(None) when absent.
pub fn load_aliases(edges_path: &Path) -> Result<Option<Aliases>> {
    let path = aliases_path(edges_path);
    if !path.is_file() {
        return Ok(None);
    }
    let bytes = std::fs::read(&path)?;
    Ok(Some(Aliases::from_json(&bytes)?))
}

// ---------------------------------------------------------------------
// Candidate set from the Relate store (reads embedded node aliases first!)
// ---------------------------------------------------------------------

/// Every Drug name, Gene symbol and Disease name in the Relate store.
/// Reads `aliases` (and Gene `id`) directly from node properties inside
/// Relate; falls back to the optional `aliases` sidecar only for nodes
/// that have no embedded aliases in the store.
pub fn candidates_from_store(
    conn: &mut Connection,
    aliases: Option<&Aliases>,
) -> Result<Vec<Candidate>> {
    let mut out: Vec<Candidate> = Vec::new();
    let push_rows =
        |conn: &mut Connection, cypher: &str, kind: Kind, out: &mut Vec<Candidate>| -> Result<()> {
            let res = conn.query(cypher)?;
            for row in rows_as_maps(&res) {
                let Some(name) = value_as_str(&row["name"]).map(str::to_string) else {
                    continue;
                };
                let mut id = row.get("id").and_then(value_as_str).map(str::to_string);
                if kind == Kind::Gene && id.is_none() {
                    if let Some(a) = aliases {
                        id = a.gene_id(&name);
                    }
                }
                let mut alias_list: Vec<String> = row
                    .get("aliases")
                    .map(value_as_string_list)
                    .unwrap_or_default()
                    .into_iter()
                    .filter(|a| !a.is_empty() && !a.eq_ignore_ascii_case(&name))
                    .collect();
                if alias_list.is_empty() {
                    if let Some(a) = aliases {
                        alias_list = a.aliases_for(kind, &name, id.as_deref());
                    }
                }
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
        "MATCH (d:Drug) RETURN d.name AS name, d.id AS id, d.aliases AS aliases",
        Kind::Drug,
        &mut out,
    )?;
    push_rows(
        conn,
        "MATCH (g:Gene) RETURN g.symbol AS name, g.id AS id, g.aliases AS aliases",
        Kind::Gene,
        &mut out,
    )?;
    push_rows(
        conn,
        "MATCH (x:Disease) RETURN x.name AS name, x.id AS id, x.aliases AS aliases",
        Kind::Disease,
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
        let m = resolve("dupilumab", &cands);
        assert_eq!(m[0].name, "DUPILUMAB");
        assert_eq!(m[0].tier, Tier::Exact);
        let m = resolve("Dupixent", &cands);
        assert_eq!(m[0].name, "DUPILUMAB");
        assert_eq!(m[0].tier, Tier::AliasExact);
        assert_eq!(m[0].via_alias.as_deref(), Some("Dupixent"));
        let m = resolve("dupi", &cands);
        assert_eq!(m[0].tier, Tier::Prefix);
        let m = resolve("dupilumabb", &cands);
        assert_eq!(m[0].name, "DUPILUMAB");
        assert_eq!(m[0].tier, Tier::Fuzzy);
        assert_eq!(m[0].distance, Some(1));
    }

    #[test]
    fn unique_resolution_never_silently_swaps_on_fuzzy_or_substring() {
        let cands = vec![
            cand("DUPILUMAB", Kind::Drug, &["Dupixent"]),
            cand("OXYBUTYNIN", Kind::Drug, &[]),
            cand("MIIP", Kind::Gene, &["IGFBP2-binding protein"]),
            cand("STAT6", Kind::Gene, &[]),
        ];
        assert!(matches!(
            resolve_unique("DUPILUMAB", &cands, Kind::Drug),
            UniqueResolution::Exact(_)
        ));
        match resolve_unique("Dupixent", &cands, Kind::Drug) {
            UniqueResolution::Resolved(m) => assert_eq!(m.name, "DUPILUMAB"),
            other => panic!("expected Resolved on exact alias, got {other:?}"),
        }
        // Substring on descriptive alias MUST NOT auto-resolve IGFBP2 -> MIIP!
        assert!(
            matches!(
                resolve_unique("IGFBP2", &cands, Kind::Gene),
                UniqueResolution::Suggested(_) | UniqueResolution::NoMatch
            ),
            "substring hit on descriptive alias must never auto-proceed"
        );
        // Fuzzy typo MUST NOT auto-proceed either — suggests DUPILUMAB instead.
        match resolve_unique("DUPILUMABB", &cands, Kind::Drug) {
            UniqueResolution::Suggested(ms) => assert_eq!(ms[0].name, "DUPILUMAB"),
            other => panic!("expected Suggested on typo, got {other:?}"),
        }
        assert_eq!(
            resolve_unique("STAT6", &cands, Kind::Drug),
            UniqueResolution::NoMatch
        );
    }

    #[test]
    fn filters_cross_drug_and_cross_gene_canonical_collisions() {
        let raw = br#"{
            "drugs": [
                {"id": "CHEMBL1487", "name": "ATORVASTATIN", "aliases": ["Lipitor"]},
                {"id": "CHEMBL1064", "name": "SIMVASTATIN", "aliases": ["Zocor", "atorvastatin"]}
            ],
            "genes": [
                {"id": "ENSG1", "symbol": "EGFR", "aliases": ["ERBB1", "STAT6"]},
                {"id": "ENSG2", "symbol": "STAT6", "aliases": ["IL-4-STAT"]}
            ],
            "diseases": []
        }"#;
        let aliases = Aliases::from_json(raw).expect("parse");
        let simva_aliases = aliases.aliases_for(Kind::Drug, "SIMVASTATIN", Some("CHEMBL1064"));
        assert!(simva_aliases.contains(&"Zocor".to_string()));
        assert!(
            !simva_aliases
                .iter()
                .any(|a| a.eq_ignore_ascii_case("atorvastatin")),
            "another drug's canonical name must not remain as an alias: {simva_aliases:?}"
        );
        let egfr_aliases = aliases.gene_aliases("EGFR");
        assert!(egfr_aliases.contains(&"ERBB1".to_string()));
        assert!(
            !egfr_aliases.iter().any(|a| a.eq_ignore_ascii_case("STAT6")),
            "another gene's canonical symbol must not remain as an alias: {egfr_aliases:?}"
        );
    }
}
