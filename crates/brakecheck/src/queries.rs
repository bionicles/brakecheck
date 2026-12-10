//! The three demo questions as Cypher (port of queries.py).
//!
//! Q1 the path     — shortest signed path from a drug's target gene to
//!                   a disease readout gene, with the paper on every hop.
//! Q2 the pushback — INHIBITS edges touching the path's nodes, plus
//!                   feedback loops between path nodes.
//! Q3 claim check  — "drug D works through gene X to reach readout R":
//!                   supported    = the shortest signed route through X
//!                                  is within SLACK hops of the shortest
//!                                  direct route (X is a real conduit)
//!                   contradicted = routes exist, but X is not on any
//!                                  near-shortest route
//!                   no path      = no signed route target -> R at all
//!                   The slack rule exists because in the full 70k-edge
//!                   graph some long route through almost any hub gene
//!                   exists (measured 2026-12-02: a route through GATA3
//!                   exists at 7 hops vs the 2-hop direct route), so
//!                   plain existence would call every claim supported.
//!
//! The verdict is written back into the graph as a Claim node linked
//! to the drug. Where the Python client grouped the write with
//! `conn.autocommit = False` … `conn.commit()`, the Rust crate uses
//! its explicit transaction API: `conn.begin()` … `conn.commit()`.
//! Cypher `BEGIN`/`COMMIT` is never used.

use std::fmt;

use relate::{Connection, Value};

use crate::store::{
    params, rows_as_maps, str_value, value_as_int, value_as_str, value_as_string_list,
};
use crate::Result;

/// A claimed conduit may add at most this many hops over the shortest
/// direct route and still count as the mechanism.
pub const SLACK: usize = 1;

/// The Q1 answer: gene symbols per hop, relationship type per hop,
/// printed PMID per hop.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PathResult {
    pub hops: Vec<String>,
    pub rels: Vec<String>,
    pub papers: Vec<String>,
}

impl PathResult {
    /// `IL4R -ACTIVATES[PMID:8609418]-> JAK2 ...` (the demo's format).
    pub fn format(&self) -> String {
        let mut out = vec![self.hops[0].clone()];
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
        self.hops.len() - 1
    }
}

/// Q1: shortest signed path drug target -> readout, or None.
pub fn q1_path(
    conn: &mut Connection,
    drug_name: &str,
    readout_symbol: &str,
) -> Result<Option<PathResult>> {
    let res = conn.query_with_params(
        "MATCH (d:Drug {name: $drug})-[:TARGETS]->(t:Gene), \
         p = shortestPath((t)-[*]->(r:Gene {symbol: $readout})) \
         RETURN [n IN nodes(p) | coalesce(n.symbol, n.name)] AS hops, \
         [rel IN relationships(p) | type(rel)] AS rels, \
         [rel IN relationships(p) | rel.paper] AS papers",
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

/// Length (hops) of the shortest signed path src -> dst, or None.
pub fn path_length(conn: &mut Connection, src_symbol: &str, dst_symbol: &str) -> Result<Option<usize>> {
    let res = conn.query_with_params(
        "MATCH (a:Gene {symbol: $s}), \
         p = shortestPath((a)-[*]->(b:Gene {symbol: $d})) \
         RETURN [n IN nodes(p) | n.symbol] AS hops",
        params(vec![("s", str_value(src_symbol)), ("d", str_value(dst_symbol))]),
    )?;
    let rows = rows_as_maps(&res);
    Ok(rows
        .first()
        .map(|row| value_as_string_list(&row["hops"]).len() - 1))
}

pub fn path_exists(conn: &mut Connection, src_symbol: &str, dst_symbol: &str) -> Result<bool> {
    Ok(path_length(conn, src_symbol, dst_symbol)?.is_some())
}

/// One INHIBITS edge touching the path.
#[derive(Debug, Clone, PartialEq, Eq)]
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

    // Distinct path nodes, first-seen order (the Python used
    // dict.fromkeys for the same effect).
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

/// A Q3 verdict, spelled exactly as the Python spelled it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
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
#[derive(Debug, Clone, PartialEq, Eq)]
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
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DrugTargetAction {
    pub drug: String,
    pub target: String,
    /// Open Targets action type, e.g. "INHIBITOR", "ANTAGONIST".
    pub action: Option<String>,
    /// Open Targets mechanism text, e.g. "... receptor inhibitor".
    pub mechanism: Option<String>,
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

/// Q3: verdict for the claim "drug works through <through> to reach
/// <readout>", computed from signed paths only.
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

/// The canonical claim text for a (drug, through, readout) triple.
pub fn claim_text(drug_name: &str, readout_symbol: &str, through_symbol: &str) -> String {
    format!("{drug_name} works through {through_symbol} to reach {readout_symbol}")
}

/// Q3 write-back: write the verdict into the graph as a Claim node
/// linked to the drug, in one explicit transaction.
pub fn q3_write_back(
    conn: &mut Connection,
    drug_name: &str,
    readout_symbol: &str,
    through_symbol: &str,
    verdict: Verdict,
) -> Result<String> {
    let text = claim_text(drug_name, readout_symbol, through_symbol);
    conn.begin()?;
    let written = conn.query_with_params(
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
    );
    match written {
        Ok(_) => {
            conn.commit()?;
            Ok(text)
        }
        Err(e) => {
            let _ = conn.rollback();
            Err(e.into())
        }
    }
}

/// Write a claim verdict back unless the same claim text is already
/// recorded — a re-run of the demo must not stack duplicate Claim
/// nodes onto the store (demo.py's record_claim). Returns
/// (text, verdict_on_record, created).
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
