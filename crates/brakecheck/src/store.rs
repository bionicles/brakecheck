//! Persistent Relate directory store: schema constraints, RANGE and
//! FULLTEXT indexes, loading the signed gene network, drug layer,
//! FDA safety warnings, GTEx tissue expression, and cleaned node aliases
//! directly into Relate so every runtime query runs out of one store.
//!
//! Writes are grouped with the Relate connection's explicit
//! transaction calls (`conn.begin()` … `conn.commit()`) and batched
//! via `UNWIND`.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::path::Path;
use std::time::{Duration, Instant};

use relate::{Connection, Database, QueryResult, Value};
use serde::{Deserialize, Serialize};

use crate::omnipath::EdgeFile;
use crate::opentargets::MechanismsFile;
use crate::resolve::{Aliases, Kind};
use crate::tissue::TissueMap;
use crate::warnings::WarningsMap;
use crate::Result;

const BATCH: usize = 1_000;
const TX_BATCHES: usize = 10;

/// Open (creating if needed) the directory store at `path`.
pub fn open_store(path: &Path) -> Result<Database> {
    let uri = path.to_string_lossy().into_owned();
    Ok(Database::open(&uri)?)
}

/// Open the directory store read-write, retrying briefly if another
/// concurrent process currently holds the single-writer lock.
pub fn open_store_with_retry(path: &Path, max_wait: Duration) -> Result<Database> {
    let start = Instant::now();
    let uri = path.to_string_lossy().into_owned();
    loop {
        match Database::open(&uri) {
            Ok(db) => return Ok(db),
            Err(e) => {
                let msg = e.to_string();
                let is_lock = msg.contains("storage locked") || msg.contains(".relate.writer");
                if is_lock && start.elapsed() < max_wait {
                    std::thread::sleep(Duration::from_millis(50));
                    continue;
                }
                return Err(e.into());
            }
        }
    }
}

/// Open an existing store read-only; returns a helpful error when
/// the directory does not exist.
pub fn open_store_read_only(path: &Path) -> Result<Database> {
    if !path.exists() {
        return Err(format!(
            "Relate store not found at '{}'. Run from the brakecheck repository root, \
             pass --store <PATH>, or set BRAKECHECK_STORE.",
            path.display()
        )
        .into());
    }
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

fn map_value(pairs: Vec<(&str, Value)>) -> Value {
    let m: relate::ValueMap = pairs.into_iter().map(|(k, v)| (k.to_string(), v)).collect();
    Value::Map(std::sync::Arc::new(m))
}

/// Install the store's uniqueness constraints, RANGE indexes, and
/// Lucene FULLTEXT index (`entity_names`) if not already present.
pub fn ensure_indexes(conn: &mut Connection) -> Result<()> {
    for stmt in [
        "CREATE CONSTRAINT gene_symbol_uniq IF NOT EXISTS FOR (g:Gene) REQUIRE g.symbol IS UNIQUE",
        "CREATE CONSTRAINT drug_id_uniq IF NOT EXISTS FOR (d:Drug) REQUIRE d.id IS UNIQUE",
        "CREATE CONSTRAINT disease_id_uniq IF NOT EXISTS FOR (x:Disease) REQUIRE x.id IS UNIQUE",
        "CREATE CONSTRAINT paper_pmid_uniq IF NOT EXISTS FOR (p:Paper) REQUIRE p.pmid IS UNIQUE",
        "CREATE CONSTRAINT tissue_name_uniq IF NOT EXISTS FOR (t:Tissue) REQUIRE t.name IS UNIQUE",
        "CREATE INDEX drug_name_idx IF NOT EXISTS FOR (d:Drug) ON (d.name)",
        "CREATE INDEX claim_text_idx IF NOT EXISTS FOR (c:Claim) ON (c.text)",
        "CREATE FULLTEXT INDEX entity_names IF NOT EXISTS FOR (n:Gene|Drug|Disease) ON EACH [n.symbol, n.name, n.aliases]",
    ] {
        conn.query(stmt)?;
    }
    Ok(())
}

/// Result rows as name -> value maps.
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

/// A list-of-strings column. Null elements become empty strings.
pub fn value_as_string_list(v: &Value) -> Vec<String> {
    match v {
        Value::List(items) => items
            .iter()
            .map(|item| value_as_str(item).unwrap_or("").to_string())
            .collect(),
        _ => Vec::new(),
    }
}

fn format_props_text(props: &relate::PropertyMap) -> String {
    let parts: Vec<String> = props
        .iter()
        .map(|(k, val)| format!("{k}: {}", format_value(val)))
        .collect();
    format!("{{{}}}", parts.join(", "))
}

fn format_node_text(n: &relate::Node) -> String {
    let labels = if n.labels.is_empty() {
        String::new()
    } else {
        format!(":{}", n.labels.join(":"))
    };
    let props = format_props_text(&n.properties);
    if props == "{}" {
        format!("({labels})")
    } else {
        format!("({labels} {props})")
    }
}

fn format_rel_text(r: &relate::Relationship) -> String {
    let props = format_props_text(&r.properties);
    if props == "{}" {
        format!("[:{}]", r.rel_type)
    } else {
        format!("[:{} {props}]", r.rel_type)
    }
}

/// Readable rendering of a result value for the `query` subcommand,
/// formatting `Node`, `Relationship`, and `Path` values in clean Cypher
/// notation rather than raw Rust `Debug` output.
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
        Value::Node(n) => format_node_text(n),
        Value::Relationship(r) => format_rel_text(r),
        Value::Path(p) => {
            let mut out = String::new();
            for (i, node) in p.nodes.iter().enumerate() {
                out.push_str(&format_node_text(node));
                if let Some(rel) = p.rels.get(i) {
                    out.push_str(&format!("-{}->", format_rel_text(rel)));
                }
            }
            out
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

fn props_to_json(props: &relate::PropertyMap) -> serde_json::Value {
    let obj: serde_json::Map<String, serde_json::Value> = props
        .iter()
        .map(|(k, val)| (k.to_string(), value_to_json(val)))
        .collect();
    serde_json::Value::Object(obj)
}

fn node_to_json(n: &relate::Node) -> serde_json::Value {
    serde_json::json!({
        "id": n.id,
        "labels": n.labels.iter().map(|s| s.as_str()).collect::<Vec<_>>(),
        "properties": props_to_json(&n.properties),
    })
}

fn rel_to_json(r: &relate::Relationship) -> serde_json::Value {
    serde_json::json!({
        "id": r.id,
        "type": r.rel_type.as_str(),
        "start": r.start,
        "end": r.end,
        "properties": props_to_json(&r.properties),
    })
}

/// Convert any Relate `Value` (including `Node`, `Relationship`, and
/// `Path`) into structured JSON for `--json` and MCP responses.
pub fn value_to_json(v: &Value) -> serde_json::Value {
    match v {
        Value::Null => serde_json::Value::Null,
        Value::Bool(b) => serde_json::Value::Bool(*b),
        Value::Int(i) => serde_json::json!(i),
        Value::Float(f) => serde_json::json!(f),
        Value::String(s) => serde_json::Value::String(s.to_string()),
        Value::List(items) => serde_json::Value::Array(items.iter().map(value_to_json).collect()),
        Value::Map(m) => {
            let obj = m
                .iter()
                .map(|(k, val)| (k.clone(), value_to_json(val)))
                .collect();
            serde_json::Value::Object(obj)
        }
        Value::Node(n) => node_to_json(n),
        Value::Relationship(r) => rel_to_json(r),
        Value::Path(p) => serde_json::json!({
            "nodes": p.nodes.iter().map(node_to_json).collect::<Vec<_>>(),
            "relationships": p.rels.iter().map(rel_to_json).collect::<Vec<_>>(),
        }),
        other => serde_json::Value::String(format_value(other)),
    }
}

/// What a store load produced, counted back from the store itself.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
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
    #[serde(default)]
    pub warnings: i64,
    #[serde(default)]
    pub tissues: i64,
    #[serde(default)]
    pub expressed_in: i64,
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

fn exec_batched(conn: &mut Connection, cypher: &str, items: Vec<Value>) -> Result<()> {
    if items.is_empty() {
        return Ok(());
    }
    let chunks: Vec<&[Value]> = items.chunks(BATCH).collect();
    for (idx, chunk) in chunks.iter().enumerate() {
        if idx % TX_BATCHES == 0 {
            conn.begin()?;
        }
        let res = conn.query_with_params(
            cypher,
            params(vec![("rows", Value::List(chunk.to_vec().into()))]),
        );
        if let Err(e) = res {
            let _ = conn.rollback();
            return Err(e.into());
        }
        if (idx + 1) % TX_BATCHES == 0 || idx == chunks.len() - 1 {
            conn.commit()?;
        }
    }
    Ok(())
}

/// Rebuild the store at `store_path` from the filed edge list
/// (any existing store directory at `store_path` is replaced).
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

    ensure_indexes(&mut conn)?;

    let gene_rows: Vec<Value> = genes.iter().map(|g| str_value(g)).collect();
    exec_batched(
        &mut conn,
        "UNWIND $rows AS s CREATE (:Gene {symbol: s})",
        gene_rows,
    )?;

    let mut activates_rows: Vec<Value> = Vec::new();
    let mut inhibits_rows: Vec<Value> = Vec::new();
    for e in edges {
        let refs = e
            .pmids
            .iter()
            .map(|p| format!("PMID:{p}"))
            .collect::<Vec<_>>()
            .join(";");
        let row = map_value(vec![
            ("s", str_value(&e.source)),
            ("t", str_value(&e.target)),
            ("p", str_value(&e.paper)),
            ("srcs", str_value(&e.sources.join(";"))),
            ("refs", str_value(&refs)),
            ("sc", Value::Int(e.sources.len() as i64)),
            ("pc", Value::Int(e.pmids.len() as i64)),
        ]);
        if e.sign == "ACTIVATES" {
            activates_rows.push(row);
        } else if e.sign == "INHIBITS" {
            inhibits_rows.push(row);
        } else {
            return Err(format!("unexpected edge sign '{}'", e.sign).into());
        }
    }

    exec_batched(
        &mut conn,
        "UNWIND $rows AS row \
         MATCH (a:Gene {symbol: row.s}), (b:Gene {symbol: row.t}) \
         CREATE (a)-[:ACTIVATES {paper: row.p, sources: row.srcs, references: row.refs, \
                 source_count: row.sc, pmid_count: row.pc}]->(b)",
        activates_rows,
    )?;
    exec_batched(
        &mut conn,
        "UNWIND $rows AS row \
         MATCH (a:Gene {symbol: row.s}), (b:Gene {symbol: row.t}) \
         CREATE (a)-[:INHIBITS {paper: row.p, sources: row.srcs, references: row.refs, \
                 source_count: row.sc, pmid_count: row.pc}]->(b)",
        inhibits_rows,
    )?;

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

/// Add the Open Targets drug layer to a loaded store.
pub fn add_drugs(
    conn: &mut Connection,
    mechs: &MechanismsFile,
    diseases: &crate::opentargets::DiseasesFile,
) -> Result<LoadCounts> {
    ensure_indexes(conn)?;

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

    let disease_rows: Vec<Value> = disease_names
        .iter()
        .map(|(mondo, name)| map_value(vec![("n", str_value(name)), ("i", str_value(mondo))]))
        .collect();
    exec_batched(
        conn,
        "UNWIND $rows AS row CREATE (:Disease {name: row.n, id: row.i})",
        disease_rows,
    )?;

    let mut drug_rows: Vec<Value> = Vec::with_capacity(mechs.len());
    let mut bare_gene_rows: Vec<Value> = Vec::new();
    let mut target_rows: Vec<Value> = Vec::new();
    let mut bare_genes: i64 = 0;

    for (chembl_id, drug) in mechs {
        drug_rows.push(map_value(vec![
            ("n", str_value(&drug.name)),
            ("i", str_value(chembl_id)),
        ]));
        for row in &drug.mechanisms_of_action.rows {
            for t in &row.targets {
                let sym = &t.approved_symbol;
                if existing.insert(sym.clone()) {
                    bare_gene_rows.push(str_value(sym));
                    bare_genes += 1;
                }
                target_rows.push(map_value(vec![
                    ("di", str_value(chembl_id)),
                    ("s", str_value(sym)),
                    ("m", str_value(&row.mechanism_of_action)),
                    ("a", str_value(&row.action_type)),
                ]));
            }
        }
    }

    exec_batched(
        conn,
        "UNWIND $rows AS row CREATE (:Drug {name: row.n, id: row.i})",
        drug_rows,
    )?;
    exec_batched(
        conn,
        "UNWIND $rows AS s CREATE (:Gene {symbol: s})",
        bare_gene_rows,
    )?;
    exec_batched(
        conn,
        "UNWIND $rows AS row \
         MATCH (d:Drug {id: row.di}), (g:Gene {symbol: row.s}) \
         CREATE (d)-[:TARGETS {mechanism: row.m, action: row.a}]->(g)",
        target_rows,
    )?;

    let used_for_rows: Vec<Value> = used_for
        .iter()
        .map(|(chembl_id, mondo)| {
            map_value(vec![("di", str_value(chembl_id)), ("xi", str_value(mondo))])
        })
        .collect();
    exec_batched(
        conn,
        "UNWIND $rows AS row \
         MATCH (d:Drug {id: row.di}), (x:Disease {id: row.xi}) \
         CREATE (d)-[:USED_FOR]->(x)",
        used_for_rows,
    )?;

    Ok(LoadCounts {
        genes: count(conn, "MATCH (g:Gene) RETURN count(g) AS n")?,
        edges: count(conn, "MATCH (a)-[r]->(b) RETURN count(r) AS n")?,
        drugs: count(conn, "MATCH (d:Drug) RETURN count(d) AS n")?,
        diseases: count(conn, "MATCH (d:Disease) RETURN count(d) AS n")?,
        targets: count(conn, "MATCH ()-[r:TARGETS]->() RETURN count(r) AS n")?,
        used_for: count(conn, "MATCH ()-[r:USED_FOR]->() RETURN count(r) AS n")?,
        bare_genes,
        warnings: 0,
        tissues: 0,
        expressed_in: 0,
    })
}

/// Load deduplicated Open Targets safety warnings into the Relate graph
/// as `(:Drug)-[:HAS_WARNING]->(:Warning)` nodes and edges for drugs
/// present in the store. Returns the number of `:Warning` nodes created.
pub fn add_warnings(conn: &mut Connection, warnings: &WarningsMap) -> Result<i64> {
    let res = conn.query("MATCH (d:Drug) RETURN d.id AS id")?;
    let present: HashSet<String> = rows_as_maps(&res)
        .iter()
        .filter_map(|r| r.get("id").and_then(value_as_str).map(str::to_string))
        .collect();

    let mut rows: Vec<Value> = Vec::new();
    for (chembl_id, ws) in warnings.iter() {
        if !present.contains(chembl_id) {
            continue;
        }
        for w in ws {
            let refs_json = serde_json::to_string(&w.references)?;
            rows.push(map_value(vec![
                ("di", str_value(chembl_id)),
                ("wt", str_value(w.warning_type.as_deref().unwrap_or(""))),
                ("tc", str_value(w.toxicity_class.as_deref().unwrap_or(""))),
                ("c", str_value(w.country.as_deref().unwrap_or(""))),
                ("desc", str_value(w.description.as_deref().unwrap_or(""))),
                ("efo", str_value(w.efo_term.as_deref().unwrap_or(""))),
                ("efo_id", str_value(w.efo_id.as_deref().unwrap_or(""))),
                (
                    "y",
                    match w.year {
                        Some(y) => Value::Int(y),
                        None => Value::Null,
                    },
                ),
                ("refs", str_value(&refs_json)),
            ]));
        }
    }

    exec_batched(
        conn,
        "UNWIND $rows AS row \
         MATCH (d:Drug {id: row.di}) \
         CREATE (w:Warning {warning_type: row.wt, toxicity_class: row.tc, \
                country: row.c, description: row.desc, efo_term: row.efo, \
                efo_id: row.efo_id, year: row.y, references_json: row.refs}) \
         CREATE (d)-[:HAS_WARNING]->(w)",
        rows,
    )?;

    count(conn, "MATCH (w:Warning) RETURN count(w) AS n")
}

/// Load GTEx tissue expression (including subunit-derived protein
/// complexes) into the Relate graph as `(:Tissue {name})` nodes and
/// `(:Gene)-[:EXPRESSED_IN]->(:Tissue)` edges for genes present in the
/// store. Returns `(tissue_nodes, expressed_in_edges)`.
pub fn add_tissues(conn: &mut Connection, tissue_map: &TissueMap) -> Result<(i64, i64)> {
    let all_tissues = tissue_map.all_tissues();
    let tissue_rows: Vec<Value> = all_tissues.iter().map(|t| str_value(t)).collect();
    exec_batched(
        conn,
        "UNWIND $rows AS name MERGE (:Tissue {name: name})",
        tissue_rows,
    )?;

    let res = conn.query("MATCH (g:Gene) RETURN g.symbol AS s")?;
    let present: HashSet<String> = rows_as_maps(&res)
        .iter()
        .filter_map(|r| r.get("s").and_then(value_as_str).map(str::to_string))
        .collect();

    let mut edge_rows: Vec<Value> = Vec::new();
    for (gene, tissues) in tissue_map.iter() {
        if tissues.is_empty() || !present.contains(gene) {
            continue;
        }
        for t in tissues {
            edge_rows.push(map_value(vec![("g", str_value(gene)), ("t", str_value(t))]));
        }
    }

    exec_batched(
        conn,
        "UNWIND $rows AS row \
         MATCH (g:Gene {symbol: row.g}), (t:Tissue {name: row.t}) \
         CREATE (g)-[:EXPRESSED_IN]->(t)",
        edge_rows,
    )?;

    Ok((
        count(conn, "MATCH (t:Tissue) RETURN count(t) AS n")?,
        count(conn, "MATCH ()-[r:EXPRESSED_IN]->() RETURN count(r) AS n")?,
    ))
}

/// Attach cleaned Open Targets aliases (and Ensembl IDs for genes)
/// directly onto `:Drug`, `:Gene`, and `:Disease` nodes in Relate so
/// name resolution and the `entity_names` FULLTEXT index run entirely
/// inside the Relate store without any external JSON sidecar.
pub fn add_aliases(conn: &mut Connection, aliases: &Aliases) -> Result<i64> {
    let mut total_attached: i64 = 0;

    // Drugs (keyed by ChEMBL id)
    let res = conn.query("MATCH (d:Drug) RETURN d.id AS id, d.name AS name")?;
    let mut drug_rows: Vec<Value> = Vec::new();
    for r in rows_as_maps(&res) {
        if let (Some(id), Some(name)) = (
            r.get("id").and_then(value_as_str),
            r.get("name").and_then(value_as_str),
        ) {
            let list = aliases.aliases_for(Kind::Drug, name, Some(id));
            if !list.is_empty() {
                total_attached += list.len() as i64;
                let vals: Vec<Value> = list.iter().map(|s| str_value(s)).collect();
                drug_rows.push(map_value(vec![
                    ("id", str_value(id)),
                    ("aliases", Value::List(vals.into())),
                ]));
            }
        }
    }
    exec_batched(
        conn,
        "UNWIND $rows AS row MATCH (d:Drug {id: row.id}) SET d.aliases = row.aliases",
        drug_rows,
    )?;

    // Genes (keyed by symbol; also attach Ensembl id when available)
    let res = conn.query("MATCH (g:Gene) RETURN g.symbol AS s")?;
    let mut gene_rows: Vec<Value> = Vec::new();
    for r in rows_as_maps(&res) {
        if let Some(sym) = r.get("s").and_then(value_as_str) {
            let list = aliases.gene_aliases(sym);
            let gid = aliases.gene_id_for(sym);
            if !list.is_empty() || gid.is_some() {
                total_attached += list.len() as i64;
                let vals: Vec<Value> = list.iter().map(|s| str_value(s)).collect();
                gene_rows.push(map_value(vec![
                    ("s", str_value(sym)),
                    (
                        "id",
                        match gid {
                            Some(i) => str_value(&i),
                            None => Value::Null,
                        },
                    ),
                    ("aliases", Value::List(vals.into())),
                ]));
            }
        }
    }
    exec_batched(
        conn,
        "UNWIND $rows AS row MATCH (g:Gene {symbol: row.s}) \
         SET g.aliases = row.aliases, g.id = row.id",
        gene_rows,
    )?;

    // Diseases (keyed by MONDO/EFO id)
    let res = conn.query("MATCH (x:Disease) RETURN x.id AS id, x.name AS name")?;
    let mut dis_rows: Vec<Value> = Vec::new();
    for r in rows_as_maps(&res) {
        if let (Some(id), Some(name)) = (
            r.get("id").and_then(value_as_str),
            r.get("name").and_then(value_as_str),
        ) {
            let list = aliases.aliases_for(Kind::Disease, name, Some(id));
            if !list.is_empty() {
                total_attached += list.len() as i64;
                let vals: Vec<Value> = list.iter().map(|s| str_value(s)).collect();
                dis_rows.push(map_value(vec![
                    ("id", str_value(id)),
                    ("aliases", Value::List(vals.into())),
                ]));
            }
        }
    }
    exec_batched(
        conn,
        "UNWIND $rows AS row MATCH (x:Disease {id: row.id}) SET x.aliases = row.aliases",
        dis_rows,
    )?;

    Ok(total_attached)
}
