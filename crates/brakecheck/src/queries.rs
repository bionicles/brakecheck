//! Core Cypher graph queries over the embedded Relate store:
//!
//! - **Q1 (`q1_path`)** — shortest signed path from a drug's target gene to
//!   a disease readout gene, with the published paper (PMID) on every hop.
//!   Handles 0-hop direct targeting (`target == readout`) and multi-target
//!   drugs (returning the genuinely shortest route across all targets).
//! - **Q2 (`q2_pushback` / `q2_pushback_detailed`)** — inbound `INHIBITS`
//!   brakes landing on path nodes, outbound inhibitory edges leaving path
//!   nodes, and **bounded** short feedback cycles (`<= FEEDBACK_MAX_HOPS`
//!   hops return path, with the actual return route and net cycle sign).
//! - **Q3 (`q3_claim_check` / `q3_write_back` / `record_claim` / `recall_claims`)** —
//!   verifies `"drug D works through gene X to reach readout R"` against
//!   signed paths (`supported` iff the shortest route through X is within
//!   [`SLACK`] hops of the shortest direct route; `detour` if a shorter
//!   direct route exists; `trivial_endpoint` if X is already the drug's
//!   target or the readout itself; `no path` if no route exists), persists
//!   the verdict as a `(:Claim)` node linked to `(:Drug)`, `(:Gene)`
//!   conduit/readout nodes, and `(:Paper)` evidence nodes in one explicit
//!   transaction, and recalls prior verdicts from the graph.
//! - **Store-backed warnings, tissue expression, and stats** — queries
//!   `(:Drug)-[:HAS_WARNING]->(:Warning)` and `(:Gene)-[:EXPRESSED_IN]->(:Tissue)`
//!   directly from Relate.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fmt;

use relate::{Connection, Value};
use serde::{Deserialize, Serialize};

use crate::store::{
    params, rows_as_maps, str_value, value_as_int, value_as_str, value_as_string_list,
};
use crate::tissue::TissueMap;
use crate::warnings::{deduplicate_warnings, DrugWarning, WarningReference};
use crate::Result;

/// A claimed conduit may add at most this many hops over the shortest
/// direct route and still count as near-shortest.
pub const SLACK: usize = 1;

/// Maximum return-path length in hops for a short feedback loop in Q2
/// (prevents unbounded giant-component reachability from being labeled
/// a feedback loop).
pub const FEEDBACK_MAX_HOPS: usize = 3;

/// Current UTC timestamp as `YYYY-MM-DDTHH:MM:SSZ` for recorded claims.
pub fn utc_iso8601() -> String {
    let secs = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_secs())
        .unwrap_or(0);
    let days = (secs / 86_400) as i64;
    let rem = secs % 86_400;
    let (h, mi, sec) = (rem / 3600, (rem % 3600) / 60, rem % 60);
    let z = days + 719_468;
    let era = if z >= 0 { z } else { z - 146_096 } / 146_097;
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let y = yoe + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let mo = if mp < 10 { mp + 3 } else { mp - 9 };
    let yr = if mo <= 2 { y + 1 } else { y };
    format!("{yr:04}-{mo:02}-{d:02}T{h:02}:{mi:02}:{sec:02}Z")
}

/// The Q1 answer: gene symbols per hop, relationship type per hop,
/// printed PMID per hop.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct PathResult {
    pub hops: Vec<String>,
    pub rels: Vec<String>,
    pub papers: Vec<String>,
}

impl PathResult {
    /// `IL4R -ACTIVATES[PMID:8609418]-> JAK2 ...`, or `HMGCR (direct target)`
    /// for a 0-hop direct hit where the drug targets the readout itself.
    pub fn format(&self) -> String {
        let Some(first) = self.hops.first() else {
            return String::new();
        };
        if self.rels.is_empty() {
            return format!("{first} (direct target)");
        }
        let mut out = vec![first.clone()];
        for ((rel, paper), node) in self
            .rels
            .iter()
            .zip(self.papers.iter())
            .zip(self.hops[1..].iter())
        {
            out.push(format!("-{rel}[{paper}]-> {node}"));
        }
        out.join(" ")
    }

    pub fn hop_count(&self) -> usize {
        self.hops.len().saturating_sub(1)
    }

    /// True when the drug directly targets the readout itself (0 gene-gene hops).
    pub fn is_direct(&self) -> bool {
        self.hops.len() == 1 && self.rels.is_empty()
    }

    /// Product of edge signs along this path (`+1` or `-1`).
    pub fn net_sign(&self) -> i8 {
        self.rels
            .iter()
            .fold(1i8, |acc, r| acc * if r == "INHIBITS" { -1 } else { 1 })
    }
}

/// Shortest signed path between two genes (`src_symbol` -> `dst_symbol`), or None.
pub fn shortest_gene_path(
    conn: &mut Connection,
    src_symbol: &str,
    dst_symbol: &str,
) -> Result<Option<PathResult>> {
    if src_symbol == dst_symbol {
        if gene_exists(conn, src_symbol)? {
            return Ok(Some(PathResult {
                hops: vec![src_symbol.to_string()],
                rels: Vec::new(),
                papers: Vec::new(),
            }));
        }
        return Ok(None);
    }
    let res = conn.query_with_params(
        "MATCH (a:Gene {symbol: $s}), (b:Gene {symbol: $d}) \
         WITH a, b \
         MATCH p = shortestPath((a)-[:ACTIVATES|INHIBITS*]->(b)) \
         RETURN [n IN nodes(p) | coalesce(n.symbol, n.name)] AS hops, \
         [rel IN relationships(p) | type(rel)] AS rels, \
         [rel IN relationships(p) | rel.paper] AS papers",
        params(vec![
            ("s", str_value(src_symbol)),
            ("d", str_value(dst_symbol)),
        ]),
    )?;
    let rows = rows_as_maps(&res);
    Ok(rows.first().map(|row| PathResult {
        hops: value_as_string_list(&row["hops"]),
        rels: value_as_string_list(&row["rels"]),
        papers: value_as_string_list(&row["papers"]),
    }))
}

/// Shortest signed path between two distinct genes bounded to `<= max_hops`.
pub fn shortest_gene_path_bounded(
    conn: &mut Connection,
    src_symbol: &str,
    dst_symbol: &str,
    max_hops: usize,
) -> Result<Option<PathResult>> {
    if src_symbol == dst_symbol || max_hops == 0 {
        return Ok(None);
    }
    let cypher = format!(
        "MATCH (a:Gene {{symbol: $s}}), (b:Gene {{symbol: $d}}) \
         WITH a, b \
         MATCH p = shortestPath((a)-[:ACTIVATES|INHIBITS*1..{max_hops}]->(b)) \
         RETURN [n IN nodes(p) | coalesce(n.symbol, n.name)] AS hops, \
         [rel IN relationships(p) | type(rel)] AS rels, \
         [rel IN relationships(p) | rel.paper] AS papers"
    );
    let res = conn.query_with_params(
        &cypher,
        params(vec![
            ("s", str_value(src_symbol)),
            ("d", str_value(dst_symbol)),
        ]),
    )?;
    let rows = rows_as_maps(&res);
    Ok(rows.first().map(|row| PathResult {
        hops: value_as_string_list(&row["hops"]),
        rels: value_as_string_list(&row["rels"]),
        papers: value_as_string_list(&row["papers"]),
    }))
}

/// Q1: shortest signed path from any target of `drug_name` to `readout_symbol`,
/// ordered by hop count so multi-target drugs always return their genuinely
/// shortest route. If the drug directly targets `readout_symbol`, returns a
/// 0-hop `PathResult`.
pub fn q1_path(
    conn: &mut Connection,
    drug_name: &str,
    readout_symbol: &str,
) -> Result<Option<PathResult>> {
    let direct = conn.query_with_params(
        "MATCH (d:Drug {name: $drug})-[:TARGETS]->(t:Gene {symbol: $readout}) \
         RETURN t.symbol AS s LIMIT 1",
        params(vec![
            ("drug", str_value(drug_name)),
            ("readout", str_value(readout_symbol)),
        ]),
    )?;
    if !direct.rows.is_empty() {
        return Ok(Some(PathResult {
            hops: vec![readout_symbol.to_string()],
            rels: Vec::new(),
            papers: Vec::new(),
        }));
    }

    let res = conn.query_with_params(
        "MATCH (d:Drug {name: $drug})-[:TARGETS]->(t:Gene) \
         WHERE t.symbol <> $readout \
         MATCH (r:Gene {symbol: $readout}) \
         WITH t, r \
         MATCH p = shortestPath((t)-[:ACTIVATES|INHIBITS*]->(r)) \
         RETURN [n IN nodes(p) | coalesce(n.symbol, n.name)] AS hops, \
         [rel IN relationships(p) | type(rel)] AS rels, \
         [rel IN relationships(p) | rel.paper] AS papers, \
         length(p) AS len \
         ORDER BY len ASC \
         LIMIT 1",
        params(vec![
            ("drug", str_value(drug_name)),
            ("readout", str_value(readout_symbol)),
        ]),
    )?;
    let rows = rows_as_maps(&res);
    Ok(rows.first().map(|row| PathResult {
        hops: value_as_string_list(&row["hops"]),
        rels: value_as_string_list(&row["rels"]),
        papers: value_as_string_list(&row["papers"]),
    }))
}

/// Shortest signed path from every reachable target of `drug_name` to
/// `readout_symbol`, ordered by hop count (direct 0-hop hits first).
pub fn q1_all_target_paths(
    conn: &mut Connection,
    drug_name: &str,
    readout_symbol: &str,
) -> Result<Vec<PathResult>> {
    let targets = drug_targets(conn, drug_name)?;
    let mut seen_targets: BTreeSet<String> = BTreeSet::new();
    let mut out = Vec::new();
    for t in targets {
        if !seen_targets.insert(t.clone()) {
            continue;
        }
        if let Some(p) = shortest_gene_path(conn, &t, readout_symbol)? {
            out.push(p);
        }
    }
    out.sort_by(|a, b| a.hop_count().cmp(&b.hop_count()).then(a.hops.cmp(&b.hops)));
    Ok(out)
}

/// Length (hops) of the shortest signed path `src_symbol -> dst_symbol`, or None.
/// Returns `Ok(Some(0))` when `src_symbol == dst_symbol` and the gene exists.
pub fn path_length(
    conn: &mut Connection,
    src_symbol: &str,
    dst_symbol: &str,
) -> Result<Option<usize>> {
    if src_symbol == dst_symbol {
        return Ok(if gene_exists(conn, src_symbol)? {
            Some(0)
        } else {
            None
        });
    }
    let res = conn.query_with_params(
        "MATCH (a:Gene {symbol: $s}), (b:Gene {symbol: $d}) \
         WITH a, b \
         MATCH p = shortestPath((a)-[:ACTIVATES|INHIBITS*]->(b)) \
         RETURN [n IN nodes(p) | n.symbol] AS hops",
        params(vec![
            ("s", str_value(src_symbol)),
            ("d", str_value(dst_symbol)),
        ]),
    )?;
    let rows = rows_as_maps(&res);
    Ok(rows
        .first()
        .map(|row| value_as_string_list(&row["hops"]).len().saturating_sub(1)))
}

pub fn path_exists(conn: &mut Connection, src_symbol: &str, dst_symbol: &str) -> Result<bool> {
    Ok(path_length(conn, src_symbol, dst_symbol)?.is_some())
}

/// True if a `:Drug` node with exact canonical `name` exists in the store.
pub fn drug_exists(conn: &mut Connection, drug_name: &str) -> Result<bool> {
    let res = conn.query_with_params(
        "MATCH (d:Drug {name: $name}) RETURN d.name AS name LIMIT 1",
        params(vec![("name", str_value(drug_name))]),
    )?;
    Ok(!res.rows.is_empty())
}

/// True if a `:Gene` node with exact canonical `symbol` exists in the store.
pub fn gene_exists(conn: &mut Connection, symbol: &str) -> Result<bool> {
    let res = conn.query_with_params(
        "MATCH (g:Gene {symbol: $s}) RETURN g.symbol AS s LIMIT 1",
        params(vec![("s", str_value(symbol))]),
    )?;
    Ok(!res.rows.is_empty())
}

/// Curated exceptions to the source graph. Keep the upstream sign intact.
pub(crate) fn evidence_note(paper: &str) -> Option<&'static str> {
    match paper {
        "PMID:28676638" => Some("The study reports enhanced JAK2 signaling in its experiments. OmniPath labels CBL -> JAK2 inhibitory. Treat the sign as disputed and check the study context."),
        _ => None,
    }
}

/// One `INHIBITS` edge touching the path.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Brake {
    pub from_gene: String,
    pub to_gene: String,
    pub paper: String,
}

/// A bounded short feedback loop from downstream path node `from` back
/// to upstream path node `to` (return route <= `FEEDBACK_MAX_HOPS` hops).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct FeedbackLoop {
    /// Downstream path node where the return route starts.
    pub from: String,
    /// Upstream path node where the return route lands.
    pub to: String,
    /// Return path nodes (`from`, ..., `to`).
    pub return_hops: Vec<String>,
    /// Return path relationship types (`ACTIVATES` / `INHIBITS`).
    pub return_rels: Vec<String>,
    /// Return path papers per hop.
    pub return_papers: Vec<String>,
    /// Net sign of the forward Q1 path segment (`to -> ... -> from`).
    pub forward_sign: i8,
    /// Net sign of the return leg (`from -> ... -> to`).
    pub return_sign: i8,
    /// Net polarity of the closed cycle (`forward_sign * return_sign`):
    /// `-1` = negative feedback cycle, `+1` = positive feedback cycle.
    pub cycle_sign: i8,
}

impl FeedbackLoop {
    pub fn hop_count(&self) -> usize {
        self.return_hops.len().saturating_sub(1)
    }

    pub fn format(&self) -> String {
        let p = PathResult {
            hops: self.return_hops.clone(),
            rels: self.return_rels.clone(),
            papers: self.return_papers.clone(),
        };
        let cycle_kind = if self.cycle_sign < 0 {
            "negative feedback cycle"
        } else {
            "positive feedback cycle"
        };
        let ret_sign = if self.return_sign < 0 { "-1" } else { "+1" };
        format!(
            "{} ({} return hop{}; return sign {ret_sign}, {cycle_kind})",
            p.format(),
            self.hop_count(),
            if self.hop_count() == 1 { "" } else { "s" }
        )
    }
}

/// Legacy Q2 tuple: `(all touching INHIBITS edges, bounded short feedback pairs)`.
pub type Pushback = (Vec<Brake>, Vec<(String, String)>);

/// Q2 detailed for a full [`PathResult`]: returns `(all touching INHIBITS brakes,
/// bounded short feedback loops)` with exact forward-segment sign and closed-cycle
/// polarity (`cycle_sign = forward_sign * return_sign`).
pub fn q2_pushback_for_path(
    conn: &mut Connection,
    path: &PathResult,
    max_return_hops: usize,
) -> Result<(Vec<Brake>, Vec<FeedbackLoop>)> {
    q2_pushback_inner(conn, &path.hops, Some(&path.rels), max_return_hops)
}

/// Q2 detailed: returns `(all touching INHIBITS brakes, bounded short feedback loops)`
/// where feedback loops only report real short return paths (`<= max_return_hops`)
/// from a downstream path node back to an earlier path node.
pub fn q2_pushback_detailed(
    conn: &mut Connection,
    path_symbols: &[String],
    max_return_hops: usize,
) -> Result<(Vec<Brake>, Vec<FeedbackLoop>)> {
    q2_pushback_inner(conn, path_symbols, None, max_return_hops)
}

fn q2_pushback_inner(
    conn: &mut Connection,
    path_symbols: &[String],
    path_rels: Option<&[String]>,
    max_return_hops: usize,
) -> Result<(Vec<Brake>, Vec<FeedbackLoop>)> {
    if path_symbols.is_empty() {
        return Ok((Vec::new(), Vec::new()));
    }
    let node_values: Vec<Value> = path_symbols.iter().map(|s| str_value(s)).collect();
    let res = conn.query_with_params(
        "MATCH (g:Gene)-[r:INHIBITS]->(h:Gene) \
         WHERE g.symbol IN $nodes OR h.symbol IN $nodes \
         RETURN g.symbol AS from_gene, h.symbol AS to_gene, r.paper AS paper \
         ORDER BY to_gene, from_gene",
        params(vec![("nodes", Value::List(node_values.into()))]),
    )?;
    let brakes = rows_as_maps(&res)
        .iter()
        .map(|row| Brake {
            from_gene: value_as_str(&row["from_gene"]).unwrap_or("").to_string(),
            to_gene: value_as_str(&row["to_gene"]).unwrap_or("").to_string(),
            paper: value_as_str(&row["paper"]).unwrap_or("").to_string(),
        })
        .collect::<Vec<_>>();

    // Distinct path nodes in path order, retaining their original index along `path_symbols`.
    let mut nodes: Vec<(usize, &String)> = Vec::new();
    for (idx, s) in path_symbols.iter().enumerate() {
        if !nodes.iter().any(|(_, existing)| *existing == s) {
            nodes.push((idx, s));
        }
    }

    // For every downstream node `j > i`, check if a short return path
    // exists from `nodes[j]` back to `nodes[i]` within `max_return_hops`,
    // and compute closed-cycle polarity from the forward segment + return leg.
    let mut loops = Vec::new();
    for a in 0..nodes.len() {
        for b in (a + 1)..nodes.len() {
            let (idx_i, upstream) = nodes[a];
            let (idx_j, downstream) = nodes[b];
            if let Some(ret) =
                shortest_gene_path_bounded(conn, downstream, upstream, max_return_hops)?
            {
                let forward_sign: i8 = match path_rels {
                    Some(rels) if idx_j <= rels.len() => rels[idx_i..idx_j]
                        .iter()
                        .fold(1i8, |acc, r| acc * if r == "INHIBITS" { -1 } else { 1 }),
                    _ => shortest_gene_path(conn, upstream, downstream)?
                        .map(|p| p.net_sign())
                        .unwrap_or(1),
                };
                let return_sign = ret.net_sign();
                let cycle_sign = forward_sign * return_sign;
                loops.push(FeedbackLoop {
                    from: downstream.clone(),
                    to: upstream.clone(),
                    return_hops: ret.hops,
                    return_rels: ret.rels,
                    return_papers: ret.papers,
                    forward_sign,
                    return_sign,
                    cycle_sign,
                });
            }
        }
    }
    Ok((brakes, loops))
}

/// Q2: `(brakes, short feedback pairs)`. Uses [`FEEDBACK_MAX_HOPS`] (3 hops)
/// so only genuine short feedback cycles are reported.
pub fn q2_pushback(conn: &mut Connection, path_symbols: &[String]) -> Result<Pushback> {
    let (brakes, detailed) = q2_pushback_detailed(conn, path_symbols, FEEDBACK_MAX_HOPS)?;
    let pairs = detailed.into_iter().map(|l| (l.from, l.to)).collect();
    Ok((brakes, pairs))
}

/// A Q3 mechanism-claim verdict.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Verdict {
    /// Route through the claimed gene is within `SLACK` hops of the
    /// shortest direct route.
    Supported,
    /// A route through the claimed gene exists, but adds more than
    /// `SLACK` hops over the shortest direct route (a real detour).
    Detour,
    /// A direct route from the drug to the readout exists, but NO signed
    /// route passes through the claimed conduit gene at all.
    NoConduitPath,
    /// Claimed gene is already the drug's direct target or the readout itself.
    TrivialEndpoint,
    /// No signed route exists from the drug's targets to the readout.
    NoPath,
}

impl Verdict {
    pub fn as_str(&self) -> &'static str {
        match self {
            Verdict::Supported => "supported",
            Verdict::Detour => "detour",
            Verdict::NoConduitPath => "no_conduit_path",
            Verdict::TrivialEndpoint => "trivial_endpoint",
            Verdict::NoPath => "no_path",
        }
    }
}

impl fmt::Display for Verdict {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.as_str())
    }
}

/// The measured hop counts behind a Q3 verdict.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ClaimDetail {
    pub targets: Vec<String>,
    pub direct_hops: Option<usize>,
    pub through_hops: Option<usize>,
    #[serde(default)]
    pub witness: Option<Vec<String>>,
}

/// The drug's target gene symbols, sorted deterministically.
pub fn drug_targets(conn: &mut Connection, drug_name: &str) -> Result<Vec<String>> {
    let res = conn.query_with_params(
        "MATCH (d:Drug {name: $drug})-[:TARGETS]->(t:Gene) RETURN DISTINCT t.symbol AS s ORDER BY s",
        params(vec![("drug", str_value(drug_name))]),
    )?;
    Ok(rows_as_maps(&res)
        .iter()
        .filter_map(|r| value_as_str(&r["s"]).map(str::to_string))
        .collect())
}

/// ChEMBL id(s) stored on `:Drug` nodes with canonical name `drug_name`.
pub fn drug_ids(conn: &mut Connection, drug_name: &str) -> Result<Vec<String>> {
    let res = conn.query_with_params(
        "MATCH (d:Drug {name: $drug}) RETURN d.id AS id ORDER BY id",
        params(vec![("drug", str_value(drug_name))]),
    )?;
    let mut ids: Vec<String> = rows_as_maps(&res)
        .iter()
        .filter_map(|r| value_as_str(&r["id"]).map(str::to_string))
        .collect();
    ids.dedup();
    Ok(ids)
}

/// Map of canonical drug name -> ChEMBL id(s) for every `:Drug` in the store.
pub fn all_drug_ids(conn: &mut Connection) -> Result<HashMap<String, Vec<String>>> {
    let res = conn.query("MATCH (d:Drug) RETURN d.name AS name, d.id AS id")?;
    let mut map: HashMap<String, Vec<String>> = HashMap::new();
    for row in rows_as_maps(&res) {
        if let (Some(name), Some(id)) = (value_as_str(&row["name"]), value_as_str(&row["id"])) {
            let entry = map.entry(name.to_string()).or_default();
            if !entry.iter().any(|existing| existing == id) {
                entry.push(id.to_string());
            }
        }
    }
    Ok(map)
}

/// Approved disease indications `(disease_id, disease_name)` for `drug_name`,
/// sorted by disease name.
pub fn drug_indications(conn: &mut Connection, drug_name: &str) -> Result<Vec<(String, String)>> {
    let res = conn.query_with_params(
        "MATCH (d:Drug {name: $drug})-[:USED_FOR]->(x:Disease) \
         RETURN x.id AS id, x.name AS name",
        params(vec![("drug", str_value(drug_name))]),
    )?;
    let mut out: Vec<(String, String)> = rows_as_maps(&res)
        .iter()
        .filter_map(|r| {
            let id = value_as_str(&r["id"])?.to_string();
            let name = value_as_str(&r["name"])?.to_string();
            Some((id, name))
        })
        .collect();
    out.sort_by(|a, b| a.1.cmp(&b.1).then(a.0.cmp(&b.0)));
    out.dedup();
    Ok(out)
}

/// Every `(drug, target gene)` pair in the store.
pub fn all_drug_targets(conn: &mut Connection) -> Result<Vec<(String, String)>> {
    let res = conn.query(
        "MATCH (d:Drug)-[:TARGETS]->(t:Gene) RETURN d.name AS drug, t.symbol AS s ORDER BY drug, s",
    )?;
    Ok(rows_as_maps(&res)
        .iter()
        .filter_map(|r| {
            let drug = value_as_str(&r["drug"])?;
            let symbol = value_as_str(&r["s"])?;
            Some((drug.to_string(), symbol.to_string()))
        })
        .collect())
}

/// One TARGETS edge from the store, with the action and mechanism
/// text `add_drugs` filed on the edge itself.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct DrugTargetAction {
    pub drug: String,
    pub target: String,
    /// Open Targets action type, e.g. "INHIBITOR", "ANTAGONIST".
    pub action: Option<String>,
    /// Open Targets mechanism text, e.g. "... receptor inhibitor".
    pub mechanism: Option<String>,
}

/// All TARGETS edges for one drug, sorted deterministically.
pub fn drug_target_actions(
    conn: &mut Connection,
    drug_name: &str,
) -> Result<Vec<DrugTargetAction>> {
    let res = conn.query_with_params(
        "MATCH (d:Drug {name: $drug})-[r:TARGETS]->(t:Gene) \
         RETURN d.name AS drug, t.symbol AS s, r.action AS action, r.mechanism AS mechanism \
         ORDER BY s, action, mechanism",
        params(vec![("drug", str_value(drug_name))]),
    )?;
    let mut out: Vec<DrugTargetAction> = rows_as_maps(&res)
        .iter()
        .filter_map(|r| {
            let drug = value_as_str(&r["drug"])?;
            let symbol = value_as_str(&r["s"])?;
            Some(DrugTargetAction {
                drug: drug.to_string(),
                target: symbol.to_string(),
                action: value_as_str(&r["action"]).map(str::to_string),
                mechanism: value_as_str(&r["mechanism"]).map(str::to_string),
            })
        })
        .collect();
    out.dedup();
    Ok(out)
}

/// Every TARGETS edge in the store, sorted deterministically.
pub fn all_drug_target_actions(conn: &mut Connection) -> Result<Vec<DrugTargetAction>> {
    let res = conn.query(
        "MATCH (d:Drug)-[r:TARGETS]->(t:Gene) \
         RETURN d.name AS drug, t.symbol AS s, r.action AS action, r.mechanism AS mechanism \
         ORDER BY drug, s, action, mechanism",
    )?;
    let mut out: Vec<DrugTargetAction> = rows_as_maps(&res)
        .iter()
        .filter_map(|r| {
            let drug = value_as_str(&r["drug"])?;
            let symbol = value_as_str(&r["s"])?;
            Some(DrugTargetAction {
                drug: drug.to_string(),
                target: symbol.to_string(),
                action: value_as_str(&r["action"]).map(str::to_string),
                mechanism: value_as_str(&r["mechanism"]).map(str::to_string),
            })
        })
        .collect();
    out.dedup();
    Ok(out)
}

/// `(Drug count, Disease count)` in the store.
pub fn drug_layer_counts(conn: &mut Connection) -> Result<(i64, i64)> {
    let count = |conn: &mut Connection, cypher: &str| -> Result<i64> {
        let res = conn.query(cypher)?;
        Ok(rows_as_maps(&res)
            .first()
            .and_then(|r| r.get("n"))
            .and_then(value_as_int)
            .unwrap_or(0))
    };
    Ok((
        count(conn, "MATCH (d:Drug) RETURN count(d) AS n")?,
        count(conn, "MATCH (d:Disease) RETURN count(d) AS n")?,
    ))
}

/// Query safety warnings stored directly on `(:Drug)-[:HAS_WARNING]->(:Warning)`
/// inside Relate for one canonical drug name (including preserved source references).
pub fn drug_warnings_from_store(
    conn: &mut Connection,
    drug_name: &str,
) -> Result<Vec<DrugWarning>> {
    let res = conn.query_with_params(
        "MATCH (d:Drug {name: $drug})-[:HAS_WARNING]->(w:Warning) \
         RETURN w.warning_type AS wt, w.toxicity_class AS tc, w.country AS c, \
                w.description AS desc, w.efo_term AS efo, w.efo_id AS efo_id, \
                w.year AS y, w.references_json AS refs_json",
        params(vec![("drug", str_value(drug_name))]),
    )?;
    let raw: Vec<DrugWarning> = rows_as_maps(&res)
        .iter()
        .map(|r| {
            let opt_str = |k: &str| {
                r.get(k)
                    .and_then(value_as_str)
                    .filter(|s| !s.is_empty())
                    .map(str::to_string)
            };
            let references: Vec<WarningReference> = r
                .get("refs_json")
                .and_then(value_as_str)
                .filter(|s| !s.is_empty())
                .and_then(|s| serde_json::from_str(s).ok())
                .unwrap_or_default();
            DrugWarning {
                warning_type: opt_str("wt"),
                toxicity_class: opt_str("tc"),
                country: opt_str("c"),
                description: opt_str("desc"),
                efo_term: opt_str("efo"),
                efo_id: opt_str("efo_id"),
                year: r.get("y").and_then(value_as_int),
                references,
            }
        })
        .collect();
    Ok(deduplicate_warnings(&raw))
}

/// Query ALL drug warnings stored in Relate as `drug_name -> Vec<DrugWarning>`.
pub fn all_drug_warnings_from_store(
    conn: &mut Connection,
) -> Result<BTreeMap<String, Vec<DrugWarning>>> {
    let res = conn.query(
        "MATCH (d:Drug)-[:HAS_WARNING]->(w:Warning) \
         RETURN d.name AS drug, w.warning_type AS wt, w.toxicity_class AS tc, \
                w.country AS c, w.description AS desc, w.efo_term AS efo, \
                w.efo_id AS efo_id, w.year AS y, w.references_json AS refs_json",
    )?;
    let mut raw_by_drug: BTreeMap<String, Vec<DrugWarning>> = BTreeMap::new();
    for r in rows_as_maps(&res) {
        let Some(drug) = r.get("drug").and_then(value_as_str) else {
            continue;
        };
        let opt_str = |k: &str| {
            r.get(k)
                .and_then(value_as_str)
                .filter(|s| !s.is_empty())
                .map(str::to_string)
        };
        let references: Vec<WarningReference> = r
            .get("refs_json")
            .and_then(value_as_str)
            .filter(|s| !s.is_empty())
            .and_then(|s| serde_json::from_str(s).ok())
            .unwrap_or_default();
        raw_by_drug
            .entry(drug.to_string())
            .or_default()
            .push(DrugWarning {
                warning_type: opt_str("wt"),
                toxicity_class: opt_str("tc"),
                country: opt_str("c"),
                description: opt_str("desc"),
                efo_term: opt_str("efo"),
                efo_id: opt_str("efo_id"),
                year: r.get("y").and_then(value_as_int),
                references,
            });
    }
    Ok(raw_by_drug
        .into_iter()
        .map(|(k, v)| (k, deduplicate_warnings(&v)))
        .collect())
}

/// Load the tissue-expression map directly from `(:Gene)-[:EXPRESSED_IN]->(:Tissue)`
/// in Relate. Returns `Ok(None)` if the store has no `:Tissue` nodes.
pub fn tissue_map_from_store(conn: &mut Connection) -> Result<Option<TissueMap>> {
    let t_res = conn.query("MATCH (t:Tissue) RETURN count(t) AS n")?;
    let n_tissues = rows_as_maps(&t_res)
        .first()
        .and_then(|r| r.get("n"))
        .and_then(value_as_int)
        .unwrap_or(0);
    if n_tissues == 0 {
        return Ok(None);
    }

    // Seed all network genes (including unexpressed ones) so coverage
    // counts reflect the whole store accurately.
    let g_res = conn.query("MATCH (g:Gene) RETURN g.symbol AS s")?;
    let mut by_gene: BTreeMap<String, Vec<String>> = BTreeMap::new();
    for r in rows_as_maps(&g_res) {
        if let Some(sym) = r.get("s").and_then(value_as_str) {
            by_gene.entry(sym.to_string()).or_default();
        }
    }

    let e_res =
        conn.query("MATCH (g:Gene)-[:EXPRESSED_IN]->(t:Tissue) RETURN g.symbol AS g, t.name AS t")?;
    for r in rows_as_maps(&e_res) {
        if let (Some(g), Some(t)) = (
            r.get("g").and_then(value_as_str),
            r.get("t").and_then(value_as_str),
        ) {
            by_gene
                .entry(g.to_string())
                .or_default()
                .push(t.to_string());
        }
    }
    for ts in by_gene.values_mut() {
        ts.sort();
        ts.dedup();
    }
    Ok(Some(TissueMap::from_map(by_gene)))
}

/// Q3: verdict for the claim `"drug works through <through> to reach
/// <readout>"`, computed from signed paths only.
///
/// Rejects trivial endpoints (`through` equal to a direct target of the
/// drug or equal to `readout`) as [`Verdict::TrivialEndpoint`].
pub fn q3_claim_check(
    conn: &mut Connection,
    drug_name: &str,
    readout_symbol: &str,
    through_symbol: &str,
) -> Result<(Verdict, ClaimDetail)> {
    let targets = drug_targets(conn, drug_name)?;
    let direct = q1_path(conn, drug_name, readout_symbol)?;
    if direct.is_none()
        || through_symbol == readout_symbol
        || targets.iter().any(|t| t == through_symbol)
    {
        return check_conduit(
            &Default::default(),
            &targets,
            direct.as_ref(),
            readout_symbol,
            through_symbol,
        );
    }
    let (adj, _) = crate::ladder::load_graph_from_store(conn)?;
    check_conduit(
        &adj,
        &targets,
        direct.as_ref(),
        readout_symbol,
        through_symbol,
    )
}

pub(crate) fn check_conduit(
    adj: &crate::ladder::Adj,
    targets: &[String],
    direct: Option<&PathResult>,
    readout: &str,
    through: &str,
) -> Result<(Verdict, ClaimDetail)> {
    let mut detail = ClaimDetail {
        targets: targets.to_vec(),
        direct_hops: direct.map(PathResult::hop_count),
        through_hops: None,
        witness: None,
    };
    let Some(best) = detail.direct_hops else {
        return Ok((Verdict::NoPath, detail));
    };
    if through == readout || targets.iter().any(|t| t == through) {
        detail.through_hops = Some(best);
        return Ok((Verdict::TrivialEndpoint, detail));
    }
    detail.witness = crate::conduit::via(adj, targets, through, readout)?;
    detail.through_hops = detail.witness.as_ref().map(|p| p.len() - 1);
    let verdict = match detail.through_hops {
        None => Verdict::NoConduitPath,
        Some(th) if th <= best + SLACK => Verdict::Supported,
        Some(_) => Verdict::Detour,
    };
    Ok((verdict, detail))
}

/// Collect the evidence PMIDs behind a Q3 verdict so `q3_write_back`
/// can link `(:Claim)` to `(:Paper {pmid})` nodes via `[:SUPPORTED_BY]`
/// (for supported conduits) or `[:DIRECT_ROUTE_EVIDENCE]` (for shorter
/// direct routes that bypass a detour).
fn evidence_papers(
    conn: &mut Connection,
    drug_name: &str,
    readout_symbol: &str,
    through_symbol: &str,
    verdict: Verdict,
) -> Result<Vec<String>> {
    let mut papers: BTreeSet<String> = BTreeSet::new();
    match verdict {
        Verdict::Supported => {
            let targets = drug_targets(conn, drug_name)?;
            let mut best: Option<(usize, Vec<String>)> = None;
            for t in &targets {
                let a = shortest_gene_path(conn, t, through_symbol)?;
                let b = shortest_gene_path(conn, through_symbol, readout_symbol)?;
                if let (Some(pa), Some(pb)) = (a, b) {
                    let total = pa.hop_count() + pb.hop_count();
                    let mut combined = pa.papers;
                    combined.extend(pb.papers);
                    if best.as_ref().is_none_or(|(bl, _)| total < *bl) {
                        best = Some((total, combined));
                    }
                }
            }
            if let Some((_, ps)) = best {
                for p in ps {
                    if !p.is_empty() {
                        papers.insert(p);
                    }
                }
            }
        }
        Verdict::Detour => {
            if let Some(p) = q1_path(conn, drug_name, readout_symbol)? {
                for paper in p.papers {
                    if !paper.is_empty() {
                        papers.insert(paper);
                    }
                }
            }
        }
        Verdict::NoConduitPath | Verdict::TrivialEndpoint | Verdict::NoPath => {}
    }
    Ok(papers.into_iter().collect())
}

/// The canonical claim text for a `(drug, through, readout)` triple.
pub fn claim_text(drug_name: &str, readout_symbol: &str, through_symbol: &str) -> String {
    format!("{drug_name} works through {through_symbol} to reach {readout_symbol}")
}

/// Q3 write-back: persist a `(:Claim)` node with timestamp and hop
/// counts, linked to `(:Drug)` (`[:ABOUT]`), conduit `(:Gene)`
/// (`[:THROUGH]`), readout `(:Gene)` (`[:FOR_READOUT]`), and evidence
/// `(:Paper)` (`[:SUPPORTED_BY]` or `[:DIRECT_ROUTE_EVIDENCE]`) in one
/// explicit transaction.
pub fn q3_write_back_with_detail(
    conn: &mut Connection,
    drug_name: &str,
    readout_symbol: &str,
    through_symbol: &str,
    verdict: Verdict,
    direct_hops: Option<usize>,
    through_hops: Option<usize>,
) -> Result<String> {
    let text = claim_text(drug_name, readout_symbol, through_symbol);
    let papers = evidence_papers(conn, drug_name, readout_symbol, through_symbol, verdict)?;
    let recorded_at = utc_iso8601();
    let rel_type = match verdict {
        Verdict::Supported => Some("SUPPORTED_BY"),
        Verdict::Detour => Some("DIRECT_ROUTE_EVIDENCE"),
        Verdict::NoConduitPath | Verdict::TrivialEndpoint | Verdict::NoPath => None,
    };

    conn.begin()?;
    let write_res: Result<()> = (|| {
        conn.query_with_params(
            "CREATE (c:Claim {text: $text, verdict: $verdict, drug: $drug, \
             through: $through, readout: $readout, direct_hops: $dh, \
             through_hops: $th, recorded_at: $ts}) \
             WITH c \
             MATCH (d:Drug {name: $drug}) \
             WITH c, d LIMIT 1 \
             CREATE (c)-[:ABOUT]->(d)",
            params(vec![
                ("text", str_value(&text)),
                ("verdict", str_value(verdict.as_str())),
                ("drug", str_value(drug_name)),
                ("through", str_value(through_symbol)),
                ("readout", str_value(readout_symbol)),
                (
                    "dh",
                    match direct_hops {
                        Some(n) => Value::Int(n as i64),
                        None => Value::Null,
                    },
                ),
                (
                    "th",
                    match through_hops {
                        Some(n) => Value::Int(n as i64),
                        None => Value::Null,
                    },
                ),
                ("ts", str_value(&recorded_at)),
            ]),
        )?;
        // Connect Claim directly to its conduit and readout Gene nodes.
        conn.query_with_params(
            "MATCH (c:Claim {text: $text}), (g:Gene {symbol: $through}) \
             WITH c, g LIMIT 1 \
             CREATE (c)-[:THROUGH]->(g)",
            params(vec![
                ("text", str_value(&text)),
                ("through", str_value(through_symbol)),
            ]),
        )?;
        conn.query_with_params(
            "MATCH (c:Claim {text: $text}), (r:Gene {symbol: $readout}) \
             WITH c, r LIMIT 1 \
             CREATE (c)-[:FOR_READOUT]->(r)",
            params(vec![
                ("text", str_value(&text)),
                ("readout", str_value(readout_symbol)),
            ]),
        )?;
        if let Some(rel) = rel_type {
            let link_cypher = format!(
                "MATCH (c:Claim {{text: $text}}) \
                 WITH c LIMIT 1 \
                 MERGE (p:Paper {{pmid: $pmid}}) \
                 CREATE (c)-[:{rel}]->(p)"
            );
            for pmid in &papers {
                conn.query_with_params(
                    &link_cypher,
                    params(vec![("text", str_value(&text)), ("pmid", str_value(pmid))]),
                )?;
            }
        }
        Ok(())
    })();

    match write_res {
        Ok(()) => {
            conn.commit()?;
            Ok(text)
        }
        Err(e) => {
            let _ = conn.rollback();
            Err(e)
        }
    }
}

/// Convenience wrapper for [`q3_write_back_with_detail`] without hop counts.
pub fn q3_write_back(
    conn: &mut Connection,
    drug_name: &str,
    readout_symbol: &str,
    through_symbol: &str,
    verdict: Verdict,
) -> Result<String> {
    q3_write_back_with_detail(
        conn,
        drug_name,
        readout_symbol,
        through_symbol,
        verdict,
        None,
        None,
    )
}

/// Write a claim verdict back unless the same claim text is already
/// recorded. Returns `(text, verdict_on_record, created)`.
pub fn record_claim_with_detail(
    conn: &mut Connection,
    drug_name: &str,
    readout_symbol: &str,
    through_symbol: &str,
    verdict: Verdict,
    direct_hops: Option<usize>,
    through_hops: Option<usize>,
) -> Result<(String, String, bool)> {
    let text = claim_text(drug_name, readout_symbol, through_symbol);
    let res = conn.query_with_params(
        "MATCH (c:Claim {text: $text}) RETURN c.verdict AS verdict",
        params(vec![("text", str_value(&text))]),
    )?;
    let rows = rows_as_maps(&res);
    if let Some(row) = rows.first() {
        let existing = value_as_str(&row["verdict"]).unwrap_or("").to_string();
        return Ok((text, existing, false));
    }
    q3_write_back_with_detail(
        conn,
        drug_name,
        readout_symbol,
        through_symbol,
        verdict,
        direct_hops,
        through_hops,
    )?;
    Ok((text, verdict.as_str().to_string(), true))
}

/// Convenience wrapper for [`record_claim_with_detail`].
pub fn record_claim(
    conn: &mut Connection,
    drug_name: &str,
    readout_symbol: &str,
    through_symbol: &str,
    verdict: Verdict,
) -> Result<(String, String, bool)> {
    record_claim_with_detail(
        conn,
        drug_name,
        readout_symbol,
        through_symbol,
        verdict,
        None,
        None,
    )
}

/// A persisted `(:Claim)` recalled from graph memory in Relate.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct StoredClaim {
    pub text: String,
    pub verdict: String,
    pub drug: String,
    pub through: String,
    pub readout: String,
    pub direct_hops: Option<usize>,
    pub through_hops: Option<usize>,
    pub recorded_at: Option<String>,
    pub papers: Vec<String>,
    #[serde(default)]
    pub evidence_notes: BTreeMap<String, String>,
}

/// Recall previously recorded `(:Claim)` nodes from the Relate graph,
/// optionally filtered by canonical drug name, conduit/readout gene
/// (`gene` matches either `THROUGH` or `FOR_READOUT`), exact `readout`,
/// or `verdict`.
pub fn recall_claims(
    conn: &mut Connection,
    drug: Option<&str>,
    gene: Option<&str>,
    readout: Option<&str>,
    verdict: Option<&str>,
) -> Result<Vec<StoredClaim>> {
    let res = conn.query(
        "MATCH (c:Claim) \
         OPTIONAL MATCH (c)-[:SUPPORTED_BY|DIRECT_ROUTE_EVIDENCE|CONTRADICTED_BY]->(p:Paper) \
         RETURN c.text AS text, c.verdict AS verdict, c.drug AS drug, \
                c.through AS through, c.readout AS readout, \
                c.direct_hops AS dh, c.through_hops AS th, \
                c.recorded_at AS ts, p.pmid AS pmid \
         ORDER BY text, pmid",
    )?;

    let mut by_text: BTreeMap<String, StoredClaim> = BTreeMap::new();
    for r in rows_as_maps(&res) {
        let Some(text) = r.get("text").and_then(value_as_str).map(str::to_string) else {
            continue;
        };
        let c_drug = r
            .get("drug")
            .and_then(value_as_str)
            .unwrap_or("")
            .to_string();
        let c_through = r
            .get("through")
            .and_then(value_as_str)
            .unwrap_or("")
            .to_string();
        let c_readout = r
            .get("readout")
            .and_then(value_as_str)
            .unwrap_or("")
            .to_string();
        let c_verdict = r
            .get("verdict")
            .and_then(value_as_str)
            .unwrap_or("")
            .to_string();

        if let Some(f) = drug {
            if !c_drug.eq_ignore_ascii_case(f) {
                continue;
            }
        }
        if let Some(f) = gene {
            if !c_through.eq_ignore_ascii_case(f) && !c_readout.eq_ignore_ascii_case(f) {
                continue;
            }
        }
        if let Some(f) = readout {
            if !c_readout.eq_ignore_ascii_case(f) {
                continue;
            }
        }
        if let Some(f) = verdict {
            if !c_verdict
                .replace(' ', "_")
                .eq_ignore_ascii_case(&f.replace(' ', "_"))
            {
                continue;
            }
        }

        let entry = by_text.entry(text.clone()).or_insert_with(|| StoredClaim {
            text,
            verdict: c_verdict,
            drug: c_drug,
            through: c_through,
            readout: c_readout,
            direct_hops: r.get("dh").and_then(value_as_int).map(|v| v as usize),
            through_hops: r.get("th").and_then(value_as_int).map(|v| v as usize),
            recorded_at: r.get("ts").and_then(value_as_str).map(str::to_string),
            papers: Vec::new(),
            evidence_notes: BTreeMap::new(),
        });
        if let Some(pmid) = r.get("pmid").and_then(value_as_str) {
            if !pmid.is_empty() && !entry.papers.iter().any(|p| p == pmid) {
                entry.papers.push(pmid.to_string());
                if let Some(note) = evidence_note(pmid) {
                    entry
                        .evidence_notes
                        .insert(pmid.to_string(), note.to_string());
                }
            }
        }
    }
    Ok(by_text.into_values().collect())
}

/// Summary statistics of the Relate store (for MCP `brakecheck_stats` and diagnostics).
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct StoreStats {
    pub genes: i64,
    pub drugs: i64,
    pub diseases: i64,
    pub tissues: i64,
    pub warnings: i64,
    pub claims: i64,
    pub papers: i64,
    pub activates: i64,
    pub inhibits: i64,
    pub targets: i64,
    pub used_for: i64,
    pub expressed_in: i64,
    pub has_warning: i64,
}

pub fn store_stats(conn: &mut Connection) -> Result<StoreStats> {
    let c = |conn: &mut Connection, q: &str| -> Result<i64> {
        let res = conn.query(q)?;
        Ok(rows_as_maps(&res)
            .first()
            .and_then(|r| r.get("n"))
            .and_then(value_as_int)
            .unwrap_or(0))
    };
    Ok(StoreStats {
        genes: c(conn, "MATCH (n:Gene) RETURN count(n) AS n")?,
        drugs: c(conn, "MATCH (n:Drug) RETURN count(n) AS n")?,
        diseases: c(conn, "MATCH (n:Disease) RETURN count(n) AS n")?,
        tissues: c(conn, "MATCH (n:Tissue) RETURN count(n) AS n")?,
        warnings: c(conn, "MATCH (n:Warning) RETURN count(n) AS n")?,
        claims: c(conn, "MATCH (n:Claim) RETURN count(n) AS n")?,
        papers: c(conn, "MATCH (n:Paper) RETURN count(n) AS n")?,
        activates: c(conn, "MATCH ()-[r:ACTIVATES]->() RETURN count(r) AS n")?,
        inhibits: c(conn, "MATCH ()-[r:INHIBITS]->() RETURN count(r) AS n")?,
        targets: c(conn, "MATCH ()-[r:TARGETS]->() RETURN count(r) AS n")?,
        used_for: c(conn, "MATCH ()-[r:USED_FOR]->() RETURN count(r) AS n")?,
        expressed_in: c(conn, "MATCH ()-[r:EXPRESSED_IN]->() RETURN count(r) AS n")?,
        has_warning: c(conn, "MATCH ()-[r:HAS_WARNING]->() RETURN count(r) AS n")?,
    })
}
