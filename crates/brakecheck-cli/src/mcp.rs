//! Zero-dependency stdio Model Context Protocol (MCP) JSON-RPC 2.0 server
//! (`brakecheck-cli mcp`).
//!
//! Keeps one persistent embedded Relate connection open across the MCP
//! session and lazily caches the signed signaling graph, edge weights,
//! tissue expression map, drug-target actions, and resolver candidates
//! directly from Relate so agent tool calls run in milliseconds.
//!
//! Exposed tools:
//! - `brakecheck_find` — resolve drug / trade name / gene / disease via Relate
//!   fulltext + exact/alias/fuzzy resolver.
//! - `brakecheck_check` — full Q1–Q3 + prior graph-memory recall + qualitative
//!   sign propagation & edge-deletion sensitivity + qualified safety warnings.
//! - `brakecheck_claims` — recall persisted `(:Claim)` verdicts and `(:Paper)`
//!   provenance from Relate graph memory.
//! - `brakecheck_influence` — ranked upstream drug candidates reaching a
//!   readout (optionally tissue-filtered via Relate `(:Gene)-[:EXPRESSED_IN]->(:Tissue)`).
//! - `brakecheck_query` — run a Cypher query directly against Relate (read-only
//!   by default).
//! - `brakecheck_stats` — inspect Relate store counts, constraints, and indexes.

use std::collections::BTreeMap;
use std::io::{self, BufRead, Write};
use std::path::Path;
use std::time::Duration;

use brakecheck::check::{self, CheckOptions};
use brakecheck::ladder::{self, Adj, EdgeWeights};
use brakecheck::queries::{self, DrugTargetAction};
use brakecheck::report;
use brakecheck::resolve::{self, Candidate, Kind, ResolutionRecord, Tier, UniqueResolution};
use brakecheck::store::{self, rows_as_maps, value_to_json};
use brakecheck::tissue::TissueMap;
use brakecheck::warnings::DrugWarning;
use brakecheck::Result;
use relate::Connection;
use serde_json::{json, Value};

use crate::{is_read_only_cypher, parse_remove_edge};

const DEFAULT_PROTOCOL_VERSION: &str = "2024-11-05";

struct McpState {
    conn: Connection,
    read_only: bool,
    graph: Option<(Adj, EdgeWeights)>,
    candidates: Option<Vec<Candidate>>,
    actions: Option<Vec<DrugTargetAction>>,
    tissues: Option<TissueMap>,
    warnings: Option<BTreeMap<String, Vec<DrugWarning>>>,
}

impl McpState {
    fn new(conn: Connection, read_only: bool) -> Self {
        Self {
            conn,
            read_only,
            graph: None,
            candidates: None,
            actions: None,
            tissues: None,
            warnings: None,
        }
    }

    fn invalidate_caches(&mut self) {
        self.graph = None;
        self.candidates = None;
        self.actions = None;
        self.tissues = None;
        self.warnings = None;
    }

    fn ensure_graph(&mut self) -> Result<&(Adj, EdgeWeights)> {
        if self.graph.is_none() {
            let loaded = ladder::load_graph_from_store(&mut self.conn)?;
            self.graph = Some(loaded);
        }
        Ok(self.graph.as_ref().expect("graph initialized"))
    }

    fn ensure_candidates(&mut self) -> Result<&[Candidate]> {
        if self.candidates.is_none() {
            let loaded = resolve::candidates_from_store(&mut self.conn, None)?;
            self.candidates = Some(loaded);
        }
        Ok(self.candidates.as_deref().expect("candidates initialized"))
    }

    fn ensure_actions(&mut self) -> Result<&[DrugTargetAction]> {
        if self.actions.is_none() {
            let loaded = queries::all_drug_target_actions(&mut self.conn)?;
            self.actions = Some(loaded);
        }
        Ok(self.actions.as_deref().expect("actions initialized"))
    }

    fn ensure_tissues(&mut self) -> Result<&TissueMap> {
        if self.tissues.is_none() {
            let loaded = queries::tissue_map_from_store(&mut self.conn)?.unwrap_or_default();
            self.tissues = Some(loaded);
        }
        Ok(self.tissues.as_ref().expect("tissues initialized"))
    }

    fn ensure_warnings(&mut self) -> Result<&BTreeMap<String, Vec<DrugWarning>>> {
        if self.warnings.is_none() {
            let loaded = queries::all_drug_warnings_from_store(&mut self.conn)?;
            self.warnings = Some(loaded);
        }
        Ok(self.warnings.as_ref().expect("warnings initialized"))
    }
}

fn tool_definitions() -> Value {
    json!({
        "tools": [
            {
                "name": "brakecheck_find",
                "description": "Resolve a drug name, brand/trade name, gene symbol, previous HGNC symbol, or disease name against the embedded Relate graph (using Lucene fulltext search and exact/alias/prefix/fuzzy tiers).",
                "inputSchema": {
                    "type": "object",
                    "properties": {
                        "query": {
                            "type": "string",
                            "description": "Name, synonym, brand name, or fragment to search (e.g. 'Dupixent', 'Ozempic', 'ERBB1', 'STAT6')."
                        },
                        "kind": {
                            "type": "string",
                            "enum": ["any", "drug", "gene", "disease"],
                            "default": "any",
                            "description": "Restrict results to one entity type."
                        }
                    },
                    "required": ["query"]
                }
            },
            {
                "name": "brakecheck_check",
                "description": "Check a drug against a disease readout gene in the embedded Relate graph: Q1 shortest literature-backed signed path, Q2 inbound inhibitory brakes + outbound inhibits + bounded short feedback loops (<=3 hops), Q3 mechanism claim verification with transactional write-back to (:Claim) + (:Paper) graph memory, prior claim recall, qualitative sign propagation & edge-deletion sensitivity, approved indications, and qualified FDA safety warnings. Only exact canonical names and unique exact aliases auto-resolve; typos or missing entities return explicit suggestions without silently substituting another drug or gene.",
                "inputSchema": {
                    "type": "object",
                    "properties": {
                        "drug": {
                            "type": "string",
                            "description": "Drug name or exact brand/alias (e.g. 'DUPILUMAB', 'Dupixent', 'SEMAGLUTIDE', 'Ozempic')."
                        },
                        "readout": {
                            "type": "string",
                            "description": "Readout gene symbol or exact previous symbol (e.g. 'STAT6', 'EGFR', 'ERBB1')."
                        },
                        "through": {
                            "type": "array",
                            "items": { "type": "string" },
                            "description": "Optional claimed conduit gene symbol(s) to verify in Q3 ('drug works through GENE to reach READOUT')."
                        },
                        "direction": {
                            "type": "integer",
                            "enum": [-1, 1],
                            "description": "Optional perturbation sign override on the drug target (-1 = block, 1 = activate). Defaults to the Open Targets TARGETS.action sign."
                        },
                        "remove_edge": {
                            "type": "string",
                            "description": "Optional directed edge 'FROM:TO' to delete in sensitivity analysis (defaults to the final hop of the Q1 path)."
                        },
                        "write_back": {
                            "type": "boolean",
                            "default": true,
                            "description": "Persist verified --through claims into Relate as (:Claim) nodes linked to (:Drug), (:Gene), and (:Paper)."
                        }
                    },
                    "required": ["drug", "readout"]
                }
            },
            {
                "name": "brakecheck_claims",
                "description": "Recall previously verified mechanism claims stored as (:Claim) nodes in Relate's persistent graph memory, along with their verdicts, hop counts, timestamps, and (:Paper) PMID provenance.",
                "inputSchema": {
                    "type": "object",
                    "properties": {
                        "drug": {
                            "type": "string",
                            "description": "Optional drug name filter."
                        },
                        "gene": {
                            "type": "string",
                            "description": "Optional gene filter matching either the claimed conduit (THROUGH) or readout (FOR_READOUT)."
                        },
                        "readout": {
                            "type": "string",
                            "description": "Optional exact readout gene filter."
                        },
                        "verdict": {
                            "type": "string",
                            "enum": ["supported", "detour", "no_conduit_path", "trivial_endpoint", "no_path", "no path"],
                            "description": "Optional verdict filter."
                        }
                    }
                }
            },
            {
                "name": "brakecheck_influence",
                "description": "Compute the ranked upstream pre-image of a disease readout gene in Relate: returns direct (0-hop) drugs, top horizon-dominant drugs pushing the readout DOWN or UP (ranked by shortest hop distance, margin to nearest opposing detour, and OmniPath source support), safety warning counts, and conflict census. Optionally filters the signaling network to genes expressed in one GTEx tissue stored in Relate.",
                "inputSchema": {
                    "type": "object",
                    "properties": {
                        "readout": {
                            "type": "string",
                            "description": "Target readout gene symbol (e.g. 'STAT6', 'EGFR')."
                        },
                        "max_hops": {
                            "type": "integer",
                            "minimum": 1,
                            "maximum": 12,
                            "default": 6,
                            "description": "Maximum path length in hops (1..=12, default 6)."
                        },
                        "tissue": {
                            "type": "string",
                            "description": "Optional GTEx tissue name (e.g. 'Skin - Not Sun Exposed (Suprapubic)', 'Lung', 'Liver', 'Heart - Atrial Appendage') to restrict the signaling network and direct hits to expressed genes."
                        },
                        "top_n": {
                            "type": "integer",
                            "minimum": 1,
                            "maximum": 100,
                            "default": 25,
                            "description": "Maximum number of top ranked Down and Up drugs to return (default 25)."
                        }
                    },
                    "required": ["readout"]
                }
            },
            {
                "name": "brakecheck_query",
                "description": "Execute a Cypher query directly against the embedded Relate graph store (nodes: Gene, Drug, Disease, Warning, Tissue, Claim, Paper; relationships: ACTIVATES, INHIBITS, TARGETS, USED_FOR, HAS_WARNING, EXPRESSED_IN, ABOUT, THROUGH, FOR_READOUT, SUPPORTED_BY, DIRECT_ROUTE_EVIDENCE). Read-only by default.",
                "inputSchema": {
                    "type": "object",
                    "properties": {
                        "cypher": {
                            "type": "string",
                            "description": "Cypher query string."
                        },
                        "allow_write": {
                            "type": "boolean",
                            "default": false,
                            "description": "Must be explicitly true to execute mutating Cypher statements (CREATE/MERGE/SET/DELETE/DROP)."
                        }
                    },
                    "required": ["cypher"]
                }
            },
            {
                "name": "brakecheck_stats",
                "description": "Return Relate store health and schema statistics: counts of all node labels and relationship types, plus active constraints and indexes.",
                "inputSchema": {
                    "type": "object",
                    "properties": {}
                }
            }
        ]
    })
}

fn format_suggestions(matches: &[resolve::Match]) -> String {
    matches
        .iter()
        .map(|m| {
            let mut s = format!("{} ({})", m.name, m.kind.as_str());
            if let Some(alias) = &m.via_alias {
                s += &format!(" via alias '{alias}'");
            }
            if let Some(d) = m.distance {
                s += &format!(" [edit distance {d}]");
            }
            s
        })
        .collect::<Vec<_>>()
        .join(", ")
}

fn resolve_strict_mcp(
    candidates: &[Candidate],
    input: &str,
    kind: Kind,
) -> std::result::Result<(String, Option<ResolutionRecord>), String> {
    match resolve::resolve_unique(input, candidates, kind) {
        UniqueResolution::Exact(m) => Ok((m.name, None)),
        UniqueResolution::Resolved(m) => {
            let rec = ResolutionRecord {
                input: input.to_string(),
                canonical: m.name.clone(),
                kind,
                tier: m.tier,
                via_alias: m.via_alias,
            };
            Ok((m.name, Some(rec)))
        }
        UniqueResolution::Suggested(ms) => Err(format!(
            "no exact {} match for '{input}' (not auto-substituting). Did you mean: {}?",
            kind.as_str(),
            format_suggestions(&ms)
        )),
        UniqueResolution::Ambiguous(ms) => Err(format!(
            "'{input}' is ambiguous for a {}. Candidates: {}",
            kind.as_str(),
            format_suggestions(&ms)
        )),
        UniqueResolution::NoMatch => {
            let in_kind: Vec<Candidate> = candidates
                .iter()
                .filter(|c| c.kind == kind)
                .cloned()
                .collect();
            let near = resolve::closest(input, &in_kind, 5);
            Err(format!(
                "no {} named '{input}' in the Relate store. Closest {}s: {}",
                kind.as_str(),
                kind.as_str(),
                format_suggestions(&near)
            ))
        }
    }
}

fn tool_ok(payload: Value) -> Value {
    let text = serde_json::to_string_pretty(&payload).unwrap_or_else(|_| payload.to_string());
    json!({
        "content": [{ "type": "text", "text": text }],
        "isError": false
    })
}

fn tool_err(message: impl Into<String>) -> Value {
    json!({
        "content": [{ "type": "text", "text": message.into() }],
        "isError": true
    })
}

fn handle_tool_call(state: &mut McpState, name: &str, args: &Value) -> Value {
    match name {
        "brakecheck_find" => handle_find(state, args),
        "brakecheck_check" => handle_check(state, args),
        "brakecheck_claims" => handle_claims(state, args),
        "brakecheck_influence" => handle_influence(state, args),
        "brakecheck_query" => handle_query(state, args),
        "brakecheck_stats" => handle_stats(state),
        other => tool_err(format!("unknown tool '{other}'")),
    }
}

fn handle_find(state: &mut McpState, args: &Value) -> Value {
    let Some(query) = args.get("query").and_then(Value::as_str) else {
        return tool_err("missing required string argument 'query'");
    };
    let kind_str = args.get("kind").and_then(Value::as_str).unwrap_or("any");
    let kind_filter = if kind_str == "any" {
        None
    } else {
        match Kind::parse(kind_str) {
            Some(k) => Some(k),
            None => {
                return tool_err(format!(
                    "invalid kind '{kind_str}' (expected any|drug|gene|disease)"
                ))
            }
        }
    };

    // Include Relate fulltext hits alongside exact/alias/prefix/fuzzy tiers.
    let ft_hits: Vec<Value> = resolve::fulltext_query(&mut state.conn, query, 10)
        .unwrap_or_default()
        .into_iter()
        .filter(|(c, _)| kind_filter.is_none_or(|k| c.kind == k))
        .map(|(c, score)| {
            json!({
                "name": c.name,
                "kind": c.kind.as_str(),
                "id": c.id,
                "score": score
            })
        })
        .collect();

    let candidates = match state.ensure_candidates() {
        Ok(c) => c,
        Err(e) => return tool_err(format!("failed to load store candidates: {e}")),
    };
    let pool: Vec<Candidate> = match kind_filter {
        Some(k) => candidates.iter().filter(|c| c.kind == k).cloned().collect(),
        None => candidates.to_vec(),
    };
    let matches = resolve::resolve(query, &pool);
    let strong: Vec<resolve::Match> = matches
        .iter()
        .filter(|m| m.tier != Tier::Fuzzy)
        .take(25)
        .cloned()
        .collect();
    let matched = !strong.is_empty();
    let shown: Vec<resolve::Match> = if matched {
        strong
    } else if !matches.is_empty() {
        matches.into_iter().take(10).collect()
    } else {
        resolve::closest(query, &pool, 5)
    };

    tool_ok(json!({
        "query": query,
        "kind": kind_str,
        "matched": matched,
        "matches": shown,
        "fulltext_hits": ft_hits,
        "disclaimer": brakecheck::DISCLAIMER,
    }))
}

fn handle_check(state: &mut McpState, args: &Value) -> Value {
    let Some(drug_raw) = args.get("drug").and_then(Value::as_str) else {
        return tool_err("missing required string argument 'drug'");
    };
    let Some(readout_raw) = args.get("readout").and_then(Value::as_str) else {
        return tool_err("missing required string argument 'readout'");
    };
    let through_raw: Vec<String> = args
        .get("through")
        .and_then(Value::as_array)
        .map(|arr| {
            arr.iter()
                .filter_map(|v| v.as_str().map(str::to_string))
                .collect()
        })
        .unwrap_or_default();
    let direction: Option<i8> = match args.get("direction") {
        None | Some(Value::Null) => None,
        Some(v) => match v.as_i64() {
            Some(-1) => Some(-1),
            Some(1) => Some(1),
            _ => return tool_err("'direction' must be -1 or 1"),
        },
    };
    let remove_parsed = match args.get("remove_edge").and_then(Value::as_str) {
        Some(spec) => match parse_remove_edge(spec) {
            Ok(pair) => Some(pair),
            Err(e) => return tool_err(e.to_string()),
        },
        None => None,
    };
    let write_back = args
        .get("write_back")
        .and_then(Value::as_bool)
        .unwrap_or(true)
        && !state.read_only;

    // Resolve all entities safely (exact or unique exact alias only).
    let candidates = match state.ensure_candidates() {
        Ok(c) => c.to_vec(),
        Err(e) => return tool_err(format!("failed to load store candidates: {e}")),
    };
    let mut resolutions: Vec<ResolutionRecord> = Vec::new();
    let drug = match resolve_strict_mcp(&candidates, drug_raw, Kind::Drug) {
        Ok((name, rec)) => {
            if let Some(r) = rec {
                resolutions.push(r);
            }
            name
        }
        Err(msg) => return tool_err(msg),
    };
    let readout = match resolve_strict_mcp(&candidates, readout_raw, Kind::Gene) {
        Ok((name, rec)) => {
            if let Some(r) = rec {
                resolutions.push(r);
            }
            name
        }
        Err(msg) => return tool_err(msg),
    };
    let mut through = Vec::new();
    for t in &through_raw {
        match resolve_strict_mcp(&candidates, t, Kind::Gene) {
            Ok((name, rec)) => {
                if let Some(r) = rec {
                    resolutions.push(r);
                }
                through.push(name);
            }
            Err(msg) => return tool_err(msg),
        }
    }
    let remove_edge = match remove_parsed {
        Some((f, t)) => {
            let rf = match resolve_strict_mcp(&candidates, &f, Kind::Gene) {
                Ok((name, rec)) => {
                    if let Some(r) = rec {
                        resolutions.push(r);
                    }
                    name
                }
                Err(msg) => return tool_err(msg),
            };
            let rt = match resolve_strict_mcp(&candidates, &t, Kind::Gene) {
                Ok((name, rec)) => {
                    if let Some(r) = rec {
                        resolutions.push(r);
                    }
                    name
                }
                Err(msg) => return tool_err(msg),
            };
            Some((rf, rt))
        }
        None => None,
    };

    if let Err(e) = state.ensure_graph() {
        return tool_err(format!("failed to load signaling graph from Relate: {e}"));
    }
    let opts = CheckOptions {
        drug,
        readout,
        direction,
        through,
        remove_edge,
        write_back,
        resolutions,
    };
    // Borrow graph and conn cleanly by cloning Arc-free? Take out of Option briefly to avoid double &mut self.
    let graph = state.graph.take().expect("graph initialized");
    let res = check::run_check(&mut state.conn, &graph.0, None, &opts);
    state.graph = Some(graph);

    match res {
        Ok(report) => match serde_json::to_value(&report) {
            Ok(val) => tool_ok(val),
            Err(e) => tool_err(format!("serialization error: {e}")),
        },
        Err(e) => tool_err(e.to_string()),
    }
}

fn handle_claims(state: &mut McpState, args: &Value) -> Value {
    let drug = args.get("drug").and_then(Value::as_str);
    let gene = args.get("gene").and_then(Value::as_str);
    let readout = args.get("readout").and_then(Value::as_str);
    let verdict = args.get("verdict").and_then(Value::as_str);

    // Resolve aliases on drug/gene/readout filters when possible so "Dupixent" finds "DUPILUMAB".
    let candidates = state.ensure_candidates().ok().map(|c| c.to_vec());
    let resolve_opt = |raw: Option<&str>, kind: Kind| -> Option<String> {
        let r = raw?;
        if let Some(cands) = &candidates {
            match resolve::resolve_unique(r, cands, kind) {
                UniqueResolution::Exact(m) | UniqueResolution::Resolved(m) => return Some(m.name),
                _ => {}
            }
        }
        Some(r.to_string())
    };
    let drug_r = resolve_opt(drug, Kind::Drug);
    let gene_r = resolve_opt(gene, Kind::Gene);
    let readout_r = resolve_opt(readout, Kind::Gene);

    match queries::recall_claims(
        &mut state.conn,
        drug_r.as_deref(),
        gene_r.as_deref(),
        readout_r.as_deref(),
        verdict,
    ) {
        Ok(claims) => tool_ok(json!({
            "count": claims.len(),
            "claims": claims,
            "disclaimer": brakecheck::DISCLAIMER,
        })),
        Err(e) => tool_err(format!("failed to recall claims: {e}")),
    }
}

fn handle_influence(state: &mut McpState, args: &Value) -> Value {
    let Some(readout_raw) = args.get("readout").and_then(Value::as_str) else {
        return tool_err("missing required string argument 'readout'");
    };
    let max_hops = args
        .get("max_hops")
        .and_then(Value::as_u64)
        .map(|n| n as usize)
        .unwrap_or(ladder::MAX_HOPS);
    if !(1..=12).contains(&max_hops) {
        return tool_err("'max_hops' must be between 1 and 12");
    }
    let top_n = args
        .get("top_n")
        .and_then(Value::as_u64)
        .map(|n| (n as usize).clamp(1, 100))
        .unwrap_or(25);
    let tissue_req = args.get("tissue").and_then(Value::as_str);

    let candidates = match state.ensure_candidates() {
        Ok(c) => c.to_vec(),
        Err(e) => return tool_err(format!("failed to load store candidates: {e}")),
    };
    let mut resolutions: Vec<ResolutionRecord> = Vec::new();
    let readout = match resolve_strict_mcp(&candidates, readout_raw, Kind::Gene) {
        Ok((name, rec)) => {
            if let Some(r) = rec {
                resolutions.push(r);
            }
            name
        }
        Err(msg) => return tool_err(msg),
    };

    if let Err(e) = state.ensure_graph() {
        return tool_err(format!("failed to load signaling graph from Relate: {e}"));
    }
    if let Err(e) = state.ensure_actions() {
        return tool_err(format!("failed to load drug actions from Relate: {e}"));
    }
    if let Err(e) = state.ensure_warnings() {
        return tool_err(format!("failed to load drug warnings from Relate: {e}"));
    }

    let mut tissue_filter: Option<String> = None;
    let mut readout_expressed_in_tissue: Option<bool> = None;
    let filtered_adj: Option<Adj> = if let Some(t_name) = tissue_req {
        let tmap = match state.ensure_tissues() {
            Ok(t) => t.clone(),
            Err(e) => return tool_err(format!("failed to load tissues from Relate: {e}")),
        };
        if tmap.tissue_count() == 0 {
            return tool_err("no tissue expression data loaded in this Relate store");
        }
        let Some(canonical) = tmap.canonical_tissue(t_name) else {
            return tool_err(format!(
                "unknown tissue '{t_name}'. Available tissues: {}",
                tmap.all_tissues().join(", ")
            ));
        };
        let keep = tmap.genes_in_tissue(&canonical);
        readout_expressed_in_tissue = Some(keep.contains(&readout));
        tissue_filter = Some(canonical);
        let (full_adj, _) = state.graph.as_ref().expect("graph initialized");
        Some(ladder::filter_genes(full_adj, &|g: &str| keep.contains(g)))
    } else {
        None
    };

    let (full_adj, weights) = state.graph.as_ref().expect("graph initialized");
    let adj_ref = filtered_adj.as_ref().unwrap_or(full_adj);
    let pre = ladder::preimage(adj_ref, &readout, max_hops);
    let actions = state.actions.as_deref().expect("actions initialized");
    let include_direct = readout_expressed_in_tissue.unwrap_or(true);
    let drug_paths = report::build_drug_paths_filtered(&pre, actions, include_direct);
    let warnings = state.warnings.as_ref();

    let mut summary = report::summarize_influence(
        &pre,
        &drug_paths,
        max_hops,
        tissue_filter,
        weights,
        warnings,
        top_n,
    );
    summary.resolutions = resolutions;
    summary.readout_expressed_in_tissue = readout_expressed_in_tissue;
    match serde_json::to_value(&summary) {
        Ok(val) => tool_ok(val),
        Err(e) => tool_err(format!("serialization error: {e}")),
    }
}

fn handle_query(state: &mut McpState, args: &Value) -> Value {
    let Some(cypher) = args.get("cypher").and_then(Value::as_str) else {
        return tool_err("missing required string argument 'cypher'");
    };
    let allow_write = args
        .get("allow_write")
        .and_then(Value::as_bool)
        .unwrap_or(false);
    let is_write = !is_read_only_cypher(cypher);
    if is_write {
        if state.read_only {
            return tool_err(
                "MCP server was started in --read-only mode; write queries are disabled",
            );
        }
        if !allow_write {
            return tool_err(
                "refusing mutating Cypher query by default; pass allow_write=true if you intend to modify the Relate store",
            );
        }
    }
    match state.conn.query(cypher) {
        Ok(res) => {
            if is_write {
                state.invalidate_caches();
            }
            let cols = res.header.columns.clone();
            let rows = rows_as_maps(&res);
            let json_rows: Vec<Value> = rows
                .iter()
                .map(|row| {
                    let obj = cols
                        .iter()
                        .map(|c| (c.clone(), value_to_json(&row[c])))
                        .collect();
                    Value::Object(obj)
                })
                .collect();
            tool_ok(json!({
                "columns": cols,
                "row_count": json_rows.len(),
                "rows": json_rows,
            }))
        }
        Err(e) => tool_err(format!("Cypher error: {e}")),
    }
}

fn handle_stats(state: &mut McpState) -> Value {
    let stats = match queries::store_stats(&mut state.conn) {
        Ok(s) => s,
        Err(e) => return tool_err(format!("failed to query store stats: {e}")),
    };
    let query_rows = |conn: &mut Connection, q: &str| -> Vec<Value> {
        let Ok(res) = conn.query(q) else {
            return Vec::new();
        };
        let cols = res.header.columns.clone();
        rows_as_maps(&res)
            .iter()
            .map(|row| {
                let obj = cols
                    .iter()
                    .map(|c| (c.clone(), value_to_json(&row[c])))
                    .collect();
                Value::Object(obj)
            })
            .collect()
    };
    let constraints = query_rows(&mut state.conn, "SHOW CONSTRAINTS");
    let indexes = query_rows(&mut state.conn, "SHOW INDEXES");
    tool_ok(json!({
        "counts": stats,
        "constraints": constraints,
        "indexes": indexes,
    }))
}

fn handle_request(state: &mut McpState, req: &Value) -> Option<Value> {
    let id = req.get("id").cloned();
    let method = req.get("method").and_then(Value::as_str).unwrap_or("");
    let params = req.get("params").cloned().unwrap_or_else(|| json!({}));

    // Notifications (no id) must not receive a JSON-RPC response.
    if id.is_none() || method.starts_with("notifications/") {
        return None;
    }
    let id = id.unwrap();

    let response = match method {
        "initialize" => {
            let requested = params
                .get("protocolVersion")
                .and_then(Value::as_str)
                .unwrap_or(DEFAULT_PROTOCOL_VERSION);
            json!({
                "jsonrpc": "2.0",
                "id": id,
                "result": {
                    "protocolVersion": requested,
                    "capabilities": {
                        "tools": {}
                    },
                    "serverInfo": {
                        "name": "brakecheck",
                        "version": env!("CARGO_PKG_VERSION")
                    }
                }
            })
        }
        "ping" => json!({
            "jsonrpc": "2.0",
            "id": id,
            "result": {}
        }),
        "tools/list" => json!({
            "jsonrpc": "2.0",
            "id": id,
            "result": tool_definitions()
        }),
        "tools/call" => {
            let tool_name = params.get("name").and_then(Value::as_str).unwrap_or("");
            let tool_args = params
                .get("arguments")
                .cloned()
                .unwrap_or_else(|| json!({}));
            let res = handle_tool_call(state, tool_name, &tool_args);
            json!({
                "jsonrpc": "2.0",
                "id": id,
                "result": res
            })
        }
        other => json!({
            "jsonrpc": "2.0",
            "id": id,
            "error": {
                "code": -32601,
                "message": format!("method not found: {other}")
            }
        }),
    };
    Some(response)
}

/// Run the stdio MCP JSON-RPC 2.0 server against `store_path`.
pub fn run_mcp(store_path: &Path, read_only: bool) -> Result<()> {
    if !store_path.exists() {
        return Err(format!(
            "Relate store not found at '{}'. Pass --store <PATH> or set BRAKECHECK_STORE.",
            store_path.display()
        )
        .into());
    }
    let db = if read_only {
        store::open_store_read_only(store_path)?
    } else {
        store::open_store_with_retry(store_path, Duration::from_secs(2))?
    };
    let conn = db.connect()?;
    let mut state = McpState::new(conn, read_only);

    let stdin = io::stdin();
    let stdout = io::stdout();
    let mut out = io::BufWriter::new(stdout.lock());

    for line_res in stdin.lock().lines() {
        let line = match line_res {
            Ok(l) => l,
            Err(_) => break,
        };
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        let req: Value = match serde_json::from_str(trimmed) {
            Ok(v) => v,
            Err(e) => {
                let err_resp = json!({
                    "jsonrpc": "2.0",
                    "id": Value::Null,
                    "error": {
                        "code": -32700,
                        "message": format!("parse error: {e}")
                    }
                });
                let _ = writeln!(out, "{err_resp}");
                let _ = out.flush();
                continue;
            }
        };
        if let Some(resp) = handle_request(&mut state, &req) {
            if writeln!(out, "{resp}").is_err() || out.flush().is_err() {
                break;
            }
        }
    }
    Ok(())
}
