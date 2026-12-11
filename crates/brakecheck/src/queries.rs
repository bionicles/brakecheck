//! Core Cypher graph queries over the embedded Relate store:
//!
//! - **Q1 (`q1_path`)** — shortest signed path from a drug's target gene to
//!   a disease readout gene, with the published paper (PMID) on every hop.
//!   Handles 0-hop direct targeting (`target == readout`) and multi-target
//!   drugs (returning the genuinely shortest path across all targets).
//! - **Q2 (`q2_pushback`)** — `INHIBITS` edges touching the path's nodes,
//!   plus feedback loops between path nodes.
//! - **Q3 (`q3_claim_check` / `q3_write_back` / `record_claim`)** —
//!   verifies `"drug D works through gene X to reach readout R"` against
//!   signed paths (`supported` iff the shortest route through X is within
//!   [`SLACK`] hops of the shortest direct route; `contradicted` if routes
//!   exist but X requires a longer detour; `no path` if no route exists),
//!   and persists the verdict back into the graph as a `(:Claim)` node
//!   linked via `[:ABOUT]->(:Drug)` and `[:SUPPORTED_BY | :CONTRADICTED_BY]->(:Paper)`
//!   in one explicit transaction (`conn.begin()` … `conn.commit()`).

use std::collections::{BTreeSet, HashMap};
use std::fmt;

use relate::{Connection, Value};
use serde::{Deserialize, Serialize};

use crate::store::{
    params, rows_as_maps, str_value, value_as_int, value_as_str, value_as_string_list,
};
use crate::Result;

/// A claimed conduit may add at most this many hops over the shortest
/// direct route and still count as the mechanism.
pub const SLACK: usize = 1;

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
}

/// Shortest signed path between two genes (`src_symbol` -> `dst_symbol`), or None.
/// When `src_symbol == dst_symbol`, returns a 0-hop `PathResult` if the gene exists
/// in the store (avoiding Cypher's `ShortestPathCommonEndNodes` error).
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
        "MATCH (a:Gene {symbol: $s}), \
         p = shortestPath((a)-[:ACTIVATES|INHIBITS*]->(b:Gene {symbol: $d})) \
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

/// Q1: shortest signed path from any target of `drug_name` to `readout_symbol`,
/// ordered by hop count so multi-target drugs always return their genuinely
/// shortest route. If the drug directly targets `readout_symbol`, returns a
/// 0-hop `PathResult` (`hops = [readout]`, `rels = []`, `papers = []`).
pub fn q1_path(
    conn: &mut Connection,
    drug_name: &str,
    readout_symbol: &str,
) -> Result<Option<PathResult>> {
    // Check 0-hop direct hit first so Cypher shortestPath never receives identical endpoints.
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
         MATCH p = shortestPath((t)-[:ACTIVATES|INHIBITS*]->(r:Gene {symbol: $readout})) \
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
pub fn path_length(conn: &mut Connection, src_symbol: &str, dst_symbol: &str) -> Result<Option<usize>> {
    if src_symbol == dst_symbol {
        return Ok(if gene_exists(conn, src_symbol)? {
            Some(0)
        } else {
            None
        });
    }
    let res = conn.query_with_params(
        "MATCH (a:Gene {symbol: $s}), \
         p = shortestPath((a)-[:ACTIVATES|INHIBITS*]->(b:Gene {symbol: $d})) \
         RETURN [n IN nodes(p) | n.symbol] AS hops",
        params(vec![("s", str_value(src_symbol)), ("d", str_value(dst_symbol))]),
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

/// One INHIBITS edge touching the path.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Brake {
    pub from_gene: String,
    pub to_gene: String,
    pub paper: String,
}

/// The Q2 answer: the brakes, plus the feedback loops as ordered
/// pairs of path-node symbols.
pub type Pushback = (Vec<Brake>, Vec<(String, String)>);

/// Q2: (brakes, loops). Brakes are every INHIBITS edge touching a path
/// node; loops are ordered pairs of distinct path nodes (a, b) where a
/// reaches b and b reaches a (a feedback cycle through the path).
pub fn q2_pushback(conn: &mut Connection, path_symbols: &[String]) -> Result<Pushback> {
    if path_symbols.is_empty() {
        return Ok((Vec::new(), Vec::new()));
    }
    let node_values: Vec<Value> = path_symbols.iter().map(|s| str_value(s)).collect();
    let res = conn.query_with_params(
        "MATCH (g:Gene)-[r:INHIBITS]->(h:Gene) \
         WHERE g.symbol IN $nodes OR h.symbol IN $nodes \
         RETURN g.symbol AS from_gene, h.symbol AS to_gene, r.paper AS paper",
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

    // Distinct path nodes in first-seen order.
    let mut nodes: Vec<&String> = Vec::new();
    for s in path_symbols {
        if !nodes.contains(&s) {
            nodes.push(s);
        }
    }
    let mut loops = Vec::new();
    for a in &nodes {
        for b in &nodes {
            if a != b && path_exists(conn, a, b)? && path_exists(conn, b, a)? {
                loops.push(((*a).clone(), (*b).clone()));
            }
        }
    }
    Ok((brakes, loops))
}

/// A Q3 verdict.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Verdict {
    Supported,
    Contradicted,
    NoPath,
}

impl Verdict {
    pub fn as_str(&self) -> &'static str {
        match self {
            Verdict::Supported => "supported",
            Verdict::Contradicted => "contradicted",
            Verdict::NoPath => "no path",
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
}

/// The drug's target gene symbols, in store order.
pub fn drug_targets(conn: &mut Connection, drug_name: &str) -> Result<Vec<String>> {
    let res = conn.query_with_params(
        "MATCH (d:Drug {name: $drug})-[:TARGETS]->(t:Gene) RETURN t.symbol AS s",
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
        "MATCH (d:Drug {name: $drug}) RETURN d.id AS id",
        params(vec![("drug", str_value(drug_name))]),
    )?;
    let mut ids: Vec<String> = rows_as_maps(&res)
        .iter()
        .filter_map(|r| value_as_str(&r["id"]).map(str::to_string))
        .collect();
    ids.sort();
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

/// Every (drug, target gene) pair in the store, in store order.
pub fn all_drug_targets(conn: &mut Connection) -> Result<Vec<(String, String)>> {
    let res = conn.query(
        "MATCH (d:Drug)-[:TARGETS]->(t:Gene) RETURN d.name AS drug, t.symbol AS s",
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

/// All TARGETS edges for one drug, with action and mechanism text.
pub fn drug_target_actions(conn: &mut Connection, drug_name: &str) -> Result<Vec<DrugTargetAction>> {
    let res = conn.query_with_params(
        "MATCH (d:Drug {name: $drug})-[r:TARGETS]->(t:Gene) \
         RETURN d.name AS drug, t.symbol AS s, r.action AS action, r.mechanism AS mechanism",
        params(vec![("drug", str_value(drug_name))]),
    )?;
    Ok(rows_as_maps(&res)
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
        .collect())
}

/// Every TARGETS edge in the store with its filed action and
/// mechanism, in store order.
pub fn all_drug_target_actions(conn: &mut Connection) -> Result<Vec<DrugTargetAction>> {
    let res = conn.query(
        "MATCH (d:Drug)-[r:TARGETS]->(t:Gene) \
         RETURN d.name AS drug, t.symbol AS s, r.action AS action, r.mechanism AS mechanism",
    )?;
    Ok(rows_as_maps(&res)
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
        .collect())
}

/// (Drug count, Disease count) in the store, for provenance
/// stamps on generated output.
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

/// Q3: verdict for the claim `"drug works through <through> to reach
/// <readout>"`, computed from signed paths only.
pub fn q3_claim_check(
    conn: &mut Connection,
    drug_name: &str,
    readout_symbol: &str,
    through_symbol: &str,
) -> Result<(Verdict, ClaimDetail)> {
    let targets = drug_targets(conn, drug_name)?;
    if targets.is_empty() {
        return Ok((
            Verdict::NoPath,
            ClaimDetail { targets, direct_hops: None, through_hops: None },
        ));
    }
    let mut direct: Vec<usize> = Vec::new();
    for t in &targets {
        if let Some(d) = path_length(conn, t, readout_symbol)? {
            direct.push(d);
        }
    }
    if direct.is_empty() {
        return Ok((
            Verdict::NoPath,
            ClaimDetail { targets, direct_hops: None, through_hops: None },
        ));
    }
    let best_direct = *direct.iter().min().unwrap();
    let mut through_totals: Vec<usize> = Vec::new();
    for t in &targets {
        let a = path_length(conn, t, through_symbol)?;
        let b = path_length(conn, through_symbol, readout_symbol)?;
        if let (Some(a), Some(b)) = (a, b) {
            through_totals.push(a + b);
        }
    }
    let through_hops = through_totals.iter().min().copied();
    let detail = ClaimDetail {
        targets,
        direct_hops: Some(best_direct),
        through_hops,
    };
    if let Some(th) = through_hops {
        if th <= best_direct + SLACK {
            return Ok((Verdict::Supported, detail));
        }
    }
    Ok((Verdict::Contradicted, detail))
}

/// Collect the evidence PMIDs behind a Q3 verdict so `q3_write_back`
/// can link the `(:Claim)` node to `(:Paper {pmid})` nodes via
/// `[:SUPPORTED_BY]` or `[:CONTRADICTED_BY]`.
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
        Verdict::Contradicted => {
            // The shorter direct route is the published evidence that contradicts
            // the detour through `through_symbol`.
            if let Some(p) = q1_path(conn, drug_name, readout_symbol)? {
                for paper in p.papers {
                    if !paper.is_empty() {
                        papers.insert(paper);
                    }
                }
            }
        }
        Verdict::NoPath => {}
    }
    Ok(papers.into_iter().collect())
}

/// The canonical claim text for a (drug, through, readout) triple.
pub fn claim_text(drug_name: &str, readout_symbol: &str, through_symbol: &str) -> String {
    format!("{drug_name} works through {through_symbol} to reach {readout_symbol}")
}

/// Q3 write-back: write the verdict into the graph as a `(:Claim)` node
/// linked to the `(:Drug)` via `[:ABOUT]` and to its evidence `(:Paper)`
/// nodes via `[:SUPPORTED_BY]` or `[:CONTRADICTED_BY]`, in one explicit
/// transaction.
pub fn q3_write_back(
    conn: &mut Connection,
    drug_name: &str,
    readout_symbol: &str,
    through_symbol: &str,
    verdict: Verdict,
) -> Result<String> {
    let text = claim_text(drug_name, readout_symbol, through_symbol);
    let papers = evidence_papers(conn, drug_name, readout_symbol, through_symbol, verdict)?;
    let rel_type = match verdict {
        Verdict::Supported => Some("SUPPORTED_BY"),
        Verdict::Contradicted => Some("CONTRADICTED_BY"),
        Verdict::NoPath => None,
    };

    conn.begin()?;
    let write_res: Result<()> = (|| {
        conn.query_with_params(
            "CREATE (c:Claim {text: $text, verdict: $verdict, drug: $drug, \
             through: $through, readout: $readout}) \
             WITH c MATCH (d:Drug {name: $drug}) CREATE (c)-[:ABOUT]->(d)",
            params(vec![
                ("text", str_value(&text)),
                ("verdict", str_value(verdict.as_str())),
                ("drug", str_value(drug_name)),
                ("through", str_value(through_symbol)),
                ("readout", str_value(readout_symbol)),
            ]),
        )?;
        if let Some(rel) = rel_type {
            let link_cypher = format!(
                "MATCH (c:Claim {{text: $text}}) \
                 MERGE (p:Paper {{pmid: $pmid}}) \
                 CREATE (c)-[:{rel}]->(p)"
            );
            for pmid in &papers {
                conn.query_with_params(
                    &link_cypher,
                    params(vec![
                        ("text", str_value(&text)),
                        ("pmid", str_value(pmid)),
                    ]),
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

/// Write a claim verdict back unless the same claim text is already
/// recorded — a re-run must not stack duplicate Claim nodes onto the
/// store. Returns `(text, verdict_on_record, created)`.
pub fn record_claim(
    conn: &mut Connection,
    drug_name: &str,
    readout_symbol: &str,
    through_symbol: &str,
    verdict: Verdict,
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
    q3_write_back(conn, drug_name, readout_symbol, through_symbol, verdict)?;
    Ok((text, verdict.as_str().to_string(), true))
}
