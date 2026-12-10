//! Store loading (port of load_store.py + add_drugs.py).
//!
//! The store is a persistent Relate directory store. Loading mirrors
//! the Python transaction pattern: where the Python client grouped
//! writes with `conn.autocommit = False` … `conn.commit()`, the Rust
//! crate has an explicit transaction API, `conn.begin()` …
//! `conn.commit()`. Cypher `BEGIN`/`COMMIT` statements are never used
//! (a parse error on the Python binding, per SPIKE.md).

use std::collections::{BTreeMap, HashMap, HashSet};
use std::path::Path;

use relate::{Connection, Database, QueryResult, Value};

use crate::omnipath::EdgeFile;
use crate::opentargets::MechanismsFile;
use crate::Result;

const CHUNK: usize = 10_000;

/// Open (creating if needed) the directory store at `path`.
pub fn open_store(path: &Path) -> Result<Database> {
    let uri = path.to_string_lossy().into_owned();
    Ok(Database::open(&uri)?)
}

/// Open an existing store read-only; a missing store is an error.
pub fn open_store_read_only(path: &Path) -> Result<Database> {
    let uri = path.to_string_lossy().into_owned();
    Ok(Database::open_read_only(&uri)?)
}

/// Build a parameter map for `query_with_params`.
pub fn params(pairs: Vec<(&str, Value)>) -> BTreeMap<String, Value> {
    pairs.into_iter().map(|(k, v)| (k.to_string(), v)).collect()
}

pub fn str_value(v: &str) -> Value {
    Value::String(v.into())
}

/// Result rows as name -> value maps (the Python rows were dicts
/// keyed by column name; the Rust rows are positional).
pub fn rows_as_maps(res: &QueryResult) -> Vec<HashMap<String, Value>> {
    let cols = &res.header.columns;
    res.rows
        .iter()
        .map(|row| {
            cols.iter()
                .cloned()
                .zip(row.iter().cloned())
                .collect::<HashMap<String, Value>>()
        })
        .collect()
}

pub fn value_as_str(v: &Value) -> Option<&str> {
    match v {
        Value::String(s) => Some(s),
        _ => None,
    }
}

pub fn value_as_int(v: &Value) -> Option<i64> {
    match v {
        Value::Int(i) => Some(*i),
        _ => None,
    }
}

/// A list-of-strings column (hops / rels / papers in Q1). Null
/// elements become empty strings, as a missing paper in the Python
/// row would surface in its assertion, not silently pass.
pub fn value_as_string_list(v: &Value) -> Vec<String> {
    match v {
        Value::List(items) => items
            .iter()
            .map(|item| value_as_str(item).unwrap_or("").to_string())
            .collect(),
        _ => Vec::new(),
    }
}

/// Readable rendering of a result value for the `query` escape hatch.
pub fn format_value(v: &Value) -> String {
    match v {
        Value::List(items) => {
            let parts: Vec<String> = items.iter().map(format_value).collect();
            format!("[{}]", parts.join(", "))
        }
        Value::Map(m) => {
            let parts: Vec<String> = m
                .iter()
                .map(|(k, val)| format!("{k}: {}", format_value(val)))
                .collect();
            format!("{{{}}}", parts.join(", "))
        }
        Value::Null
        | Value::Bool(_)
        | Value::Int(_)
        | Value::Float(_)
        | Value::String(_)
        | Value::Temporal(_)
        | Value::Uuid(_) => v.to_display_string(),
        other => format!("{other:?}"),
    }
}

/// What a store load produced, counted back from the store itself.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct LoadCounts {
    pub genes: i64,
    pub edges: i64,
    pub drugs: i64,
    pub diseases: i64,
    pub targets: i64,
    pub used_for: i64,
    /// Gene nodes `add_drugs` created bare for target symbols that
    /// are not in the edge network (0 for a plain edge load).
    pub bare_genes: i64,
}

fn count(conn: &mut Connection, cypher: &str) -> Result<i64> {
    let res = conn.query(cypher)?;
    let rows = rows_as_maps(&res);
    Ok(rows
        .first()
        .and_then(|r| r.get("n"))
        .and_then(value_as_int)
        .unwrap_or(0))
}

/// Rebuild the store at `store_path` from the filed edge list
/// (port of load_store.py: the existing store directory is replaced).
pub fn load_store(store_path: &Path, edge_file: &EdgeFile) -> Result<LoadCounts> {
    let edges = &edge_file.edges;
    let mut gene_set: Vec<&str> = Vec::new();
    {
        let mut seen: HashSet<&str> = HashSet::new();
        for e in edges {
            for g in [&e.source, &e.target] {
                if seen.insert(g.as_str()) {
                    gene_set.push(g.as_str());
                }
            }
        }
    }
    let mut genes = gene_set;
    genes.sort_unstable();

    if store_path.exists() {
        std::fs::remove_dir_all(store_path)?;
    }
    let db = open_store(store_path)?;
    let mut conn = db.connect()?;

    conn.begin()?;
    for g in &genes {
        conn.query_with_params(
            "CREATE (g:Gene {symbol: $s})",
            params(vec![("s", str_value(g))]),
        )?;
    }
    conn.commit()?;

    for (i, e) in edges.iter().enumerate() {
        if i % CHUNK == 0 {
            conn.begin()?;
        }
        let refs = e
            .pmids
            .iter()
            .map(|p| format!("PMID:{p}"))
            .collect::<Vec<_>>()
            .join(";");
        let cypher = format!(
            "MATCH (a:Gene {{symbol: $s}}), (b:Gene {{symbol: $t}}) \
             CREATE (a)-[:{} {{paper: $p, sources: $srcs, references: $refs}}]->(b)",
            e.sign
        );
        conn.query_with_params(
            &cypher,
            params(vec![
                ("s", str_value(&e.source)),
                ("t", str_value(&e.target)),
                ("p", str_value(&e.paper)),
                ("srcs", str_value(&e.sources.join(";"))),
                ("refs", str_value(&refs)),
            ]),
        )?;
        if (i + 1) % CHUNK == 0 || i == edges.len() - 1 {
            conn.commit()?;
        }
    }

    let mut counts = LoadCounts {
        genes: count(&mut conn, "MATCH (g:Gene) RETURN count(g) AS n")?,
        edges: count(&mut conn, "MATCH (a)-[r]->(b) RETURN count(r) AS n")?,
        ..Default::default()
    };
    debug_assert_eq!(counts.genes as usize, genes.len());
    debug_assert_eq!(counts.edges as usize, edges.len());
    counts.drugs = count(&mut conn, "MATCH (d:Drug) RETURN count(d) AS n")?;
    counts.diseases = count(&mut conn, "MATCH (d:Disease) RETURN count(d) AS n")?;
    counts.targets = count(&mut conn, "MATCH ()-[r:TARGETS]->() RETURN count(r) AS n")?;
    counts.used_for = count(&mut conn, "MATCH ()-[r:USED_FOR]->() RETURN count(r) AS n")?;
    Ok(counts)
}

/// Add the drug layer to a loaded store (port of add_drugs.py,
/// generalised from its filed tables to the files themselves):
/// every drug in the mechanisms file becomes a Drug node with its
/// TARGETS edges (mechanism + action type preserved); Disease nodes
/// and USED_FOR edges derive from the diseases file's APPROVAL-stage
/// rows, restricted to drugs present in the mechanisms file, so an
/// early-phase row never becomes a usage claim in the graph. A
/// TARGETS edge to a symbol outside the edge network creates a bare
/// Gene node for it (the count is reported in the returned counts).
pub fn add_drugs(
    conn: &mut Connection,
    mechs: &MechanismsFile,
    diseases: &crate::opentargets::DiseasesFile,
) -> Result<LoadCounts> {
    // APPROVAL (drug, disease) pairs from the diseases file, kept
    // only where the drug has a mechanisms entry; a disease becomes
    // a node only if at least one kept pair names it.
    let mut used_for: std::collections::BTreeSet<(String, String)> =
        std::collections::BTreeSet::new();
    let mut disease_names: BTreeMap<String, String> = BTreeMap::new();
    for (mondo, entry) in diseases {
        let name = entry
            .get("name")
            .and_then(|v| v.as_str())
            .unwrap_or(mondo)
            .to_string();
        let rows = entry
            .get("rows")
            .and_then(|v| v.as_array())
            .cloned()
            .unwrap_or_default();
        for row in &rows {
            let approved = row.get("maxClinicalStage").and_then(|v| v.as_str()) == Some("APPROVAL");
            let drug_id = row
                .get("drug")
                .and_then(|d| d.get("id"))
                .and_then(|v| v.as_str());
            if approved {
                if let Some(drug_id) = drug_id {
                    if mechs.contains_key(drug_id) {
                        used_for.insert((drug_id.to_string(), mondo.clone()));
                        disease_names.insert(mondo.clone(), name.clone());
                    }
                }
            }
        }
    }

    let res = conn.query("MATCH (g:Gene) RETURN g.symbol AS s")?;
    let mut existing: HashSet<String> = rows_as_maps(&res)
        .iter()
        .filter_map(|r| r.get("s"))
        .filter_map(|v| value_as_str(v).map(str::to_string))
        .collect();

    conn.begin()?;
    for (mondo, name) in &disease_names {
        conn.query_with_params(
            "CREATE (d:Disease {name: $n, id: $i})",
            params(vec![("n", str_value(name)), ("i", str_value(mondo))]),
        )?;
    }
    let mut bare_genes: i64 = 0;
    for (chembl_id, drug) in mechs {
        conn.query_with_params(
            "CREATE (d:Drug {name: $n, id: $i})",
            params(vec![("n", str_value(&drug.name)), ("i", str_value(chembl_id))]),
        )?;
        for row in &drug.mechanisms_of_action.rows {
            for t in &row.targets {
                let sym = &t.approved_symbol;
                if !existing.contains(sym) {
                    conn.query_with_params(
                        "CREATE (g:Gene {symbol: $s})",
                        params(vec![("s", str_value(sym))]),
                    )?;
                    existing.insert(sym.clone());
                    bare_genes += 1;
                }
                conn.query_with_params(
                    "MATCH (d:Drug {id: $di}), (g:Gene {symbol: $s}) \
                     CREATE (d)-[:TARGETS {mechanism: $m, action: $a}]->(g)",
                    params(vec![
                        ("di", str_value(chembl_id)),
                        ("s", str_value(sym)),
                        ("m", str_value(&row.mechanism_of_action)),
                        ("a", str_value(&row.action_type)),
                    ]),
                )?;
            }
        }
    }
    for (chembl_id, mondo) in &used_for {
        conn.query_with_params(
            "MATCH (d:Drug {id: $di}), (x:Disease {id: $xi}) \
             CREATE (d)-[:USED_FOR]->(x)",
            params(vec![("di", str_value(chembl_id)), ("xi", str_value(mondo))]),
        )?;
    }
    conn.commit()?;

    Ok(LoadCounts {
        genes: count(conn, "MATCH (g:Gene) RETURN count(g) AS n")?,
        edges: count(conn, "MATCH (a)-[r]->(b) RETURN count(r) AS n")?,
        drugs: count(conn, "MATCH (d:Drug) RETURN count(d) AS n")?,
        diseases: count(conn, "MATCH (d:Disease) RETURN count(d) AS n")?,
        targets: count(conn, "MATCH ()-[r:TARGETS]->() RETURN count(r) AS n")?,
        used_for: count(conn, "MATCH ()-[r:USED_FOR]->() RETURN count(r) AS n")?,
        bare_genes,
    })
}
