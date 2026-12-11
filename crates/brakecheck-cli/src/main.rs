//! BrakeCheck command line.
//!
//! Subcommands:
//!   fetch     — download the public sources (OmniPath TSV per the
//!               INGEST.md recipe, Open Targets drug links) and file
//!               them atomically as data files.
//!   load      — build the indexed Relate directory store from the
//!               filed edge list, attach the Open Targets drug layer,
//!               and enrich with FDA safety warnings, GTEx tissues,
//!               and cleaned aliases inside Relate.
//!   check     — run Q1 (path), Q2 (inbound/outbound pushback &
//!               bounded feedback loops), Q3 (claim check with
//!               transactional write-back to Claim + Paper nodes +
//!               prior graph-memory recall), qualitative sign
//!               propagation & edge-deletion sensitivity, and
//!               qualified FDA safety warnings directly from Relate.
//!   claims    — recall previously verified mechanism claims and their
//!               Paper provenance from Relate's persistent graph memory.
//!   find      — look a drug, gene, or disease name up through the
//!               shared resolver over Relate's embedded aliases.
//!   query     — free-form mode: run one Cypher query against the
//!               Relate store and print its rows cleanly.
//!   influence — the inverse problem: every gene that can reach a
//!               readout (its pre-image), ranked horizon-dominant
//!               drug candidates, and reproducible artifacts or JSON.
//!   mcp       — run a zero-dependency stdio JSON-RPC 2.0 MCP server
//!               exposing BrakeCheck's tools to AI agents.

mod mcp;

use std::collections::{BTreeMap, BTreeSet, HashSet};
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::time::Duration;

use brakecheck::check::{self, CheckOptions, CheckReport};
use brakecheck::ladder::{self, Adj};
use brakecheck::omnipath::{self, EdgeFile};
use brakecheck::opentargets;
use brakecheck::queries::{self, FeedbackLoop};
use brakecheck::resolve::{self, Candidate, Kind, ResolutionRecord, Tier, UniqueResolution};
use brakecheck::store::{self, format_value, rows_as_maps, value_to_json};
use brakecheck::tissue::TissueMap;
use brakecheck::warnings::{self, DrugWarning};
use brakecheck::Result;
use clap::{Parser, Subcommand};
use relate::Database;

#[derive(Parser)]
#[command(
    name = "brakecheck-cli",
    version,
    about = "BrakeCheck: what connects, and what fights back."
)]
struct Cli {
    /// Relate directory store [default: store, or $BRAKECHECK_STORE].
    #[arg(long, global = true)]
    store: Option<PathBuf>,
    /// Signed edge file (used by `load`, and as a fallback in store-free `--no-drugs` runs).
    #[arg(long, global = true, default_value = "data/edges.json")]
    edges: PathBuf,
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Download OmniPath + Open Targets into data files (atomic writes),
    /// or re-ingest an existing raw OmniPath TSV offline via --from-tsv.
    Fetch {
        /// Directory the data files are written to.
        #[arg(long, default_value = "data")]
        out_dir: PathBuf,
        /// Re-ingest a local raw OmniPath TSV into edges.json without network access.
        #[arg(long)]
        from_tsv: Option<PathBuf>,
    },
    /// Build the indexed Relate store from the edge list, drug layer,
    /// safety warnings, GTEx tissues, and cleaned aliases.
    Load {
        /// Filed Open Targets mechanisms file (defaults to the full 7,464-drug layer).
        #[arg(long, default_value = "data/opentargets_mechanisms_full.json")]
        mechanisms: PathBuf,
        /// Filed Open Targets diseases file (defaults to opentargets_diseases_full.json
        /// when loading *_full.json mechanisms, else opentargets_diseases.json).
        #[arg(long)]
        diseases: Option<PathBuf>,
        /// Skip loading optional warnings, tissue expression, and aliases into Relate.
        #[arg(long)]
        no_enrich: bool,
    },
    /// Check a drug against a disease readout (Q1–Q3 + graph memory + sign propagation + safety warnings).
    /// --drug, --readout, and --through may repeat.
    Check {
        #[arg(long, default_value = "DUPILUMAB")]
        drug: Vec<String>,
        #[arg(long, default_value = "STAT6")]
        readout: Vec<String>,
        /// Claimed conduit gene(s) to verify in Q3 ("drug works through GENE to reach READOUT").
        #[arg(long)]
        through: Vec<String>,
        /// Perturbation direction on target: -1 (block) or 1 (activate).
        /// Defaults to the drug's Open Targets action sign in the store
        /// (left uncalled when the action is non-directional or conflicting).
        #[arg(long, allow_hyphen_values = true, value_parser = ["-1", "1"])]
        direction: Option<String>,
        /// Optional directed edge FROM:TO to delete in edge-deletion sensitivity
        /// (defaults to the last hop of the Q1 path).
        #[arg(long, value_name = "FROM:TO")]
        remove_edge: Option<String>,
        /// Print the claim verdicts without writing them back to the store.
        #[arg(long)]
        no_write: bool,
        /// Emit structured JSON output instead of human-readable text.
        #[arg(long)]
        json: bool,
    },
    /// Recall previously verified mechanism claims persisted in Relate's graph memory.
    Claims {
        /// Filter by drug name (accepts exact trade names / aliases).
        #[arg(long)]
        drug: Option<String>,
        /// Filter by gene (matches either claimed conduit THROUGH or readout FOR_READOUT).
        #[arg(long)]
        gene: Option<String>,
        /// Filter by exact readout gene symbol.
        #[arg(long)]
        readout: Option<String>,
        /// Filter by verdict (supported, detour, no_conduit_path, trivial_endpoint, no_path).
        #[arg(long)]
        verdict: Option<String>,
        /// Emit structured JSON output instead of human-readable text.
        #[arg(long)]
        json: bool,
    },
    /// Run one Cypher query against the Relate store and print its rows.
    Query {
        #[arg(long)]
        cypher: String,
        /// Emit structured JSON output instead of human-readable rows.
        #[arg(long)]
        json: bool,
    },
    /// Look a drug, gene or disease name up in the Relate store
    /// (synonyms, trade names, previous symbols, near-spellings).
    Find {
        /// The name (or fragment, or near-spelling) to look up.
        query: String,
        /// Restrict to one kind of node.
        #[arg(long, default_value = "any", value_parser = ["any", "drug", "gene", "disease"])]
        kind: String,
        /// Emit structured JSON output instead of plain text.
        #[arg(long)]
        json: bool,
    },
    /// Find every gene that can reach a readout (the inverse problem) and rank candidate drugs.
    /// --readout may repeat; each readout gets its own folder (or JSON summary with --json).
    Influence {
        #[arg(long, default_value = "STAT6")]
        readout: Vec<String>,
        /// Longest path counted, in hops (1..=12, default 6).
        #[arg(long, default_value_t = ladder::MAX_HOPS)]
        max_hops: usize,
        /// Directory the timestamped output folder is created in
        /// (default: current directory, or omitted when --json is set without --out).
        #[arg(long)]
        out: Option<PathBuf>,
        /// Skip the drug layer: gene routes only, no drug artifacts.
        #[arg(long)]
        no_drugs: bool,
        /// Restrict the whole run to genes expressed in this GTEx tissue.
        #[arg(long)]
        tissue: Option<String>,
        /// Emit ranked InfluenceSummary JSON (writes disk artifacts only if --out is also passed).
        #[arg(long)]
        json: bool,
    },
    /// Run a stdio JSON-RPC 2.0 MCP server for AI agents (Claude, Cursor, etc.).
    Mcp {
        /// Open the Relate store read-only (disables claim write-back and mutating Cypher).
        #[arg(long)]
        read_only: bool,
    },
}

fn resolve_store_path(cli_store: Option<&PathBuf>) -> PathBuf {
    if let Some(p) = cli_store {
        return p.clone();
    }
    if let Some(env_p) = std::env::var_os("BRAKECHECK_STORE") {
        if !env_p.is_empty() {
            return PathBuf::from(env_p);
        }
    }
    PathBuf::from("store")
}

/// The candidate set for name resolution: every Drug, Gene, and Disease
/// in Relate, using embedded node aliases first and falling back to
/// `opentargets_aliases.json` only for stores built without embedded aliases.
fn build_candidates(store_path: &Path, edges_path: &Path) -> Result<Vec<Candidate>> {
    let db = store::open_store_read_only(store_path)?;
    let mut conn = db.connect()?;
    let cands = resolve::candidates_from_store(&mut conn, None)?;
    if cands.iter().any(|c| !c.aliases.is_empty()) {
        return Ok(cands);
    }
    if let Some(aliases) = resolve::load_aliases(edges_path)? {
        return resolve::candidates_from_store(&mut conn, Some(&aliases));
    }
    Ok(cands)
}

/// Candidate set for `influence`: reads from Relate when the store opens,
/// else falls back to the edge file's gene symbols (so `--no-drugs` runs
/// can still operate without a store).
fn influence_candidates(store_path: &Path, edges_path: &Path) -> Result<Vec<Candidate>> {
    if store_path.exists() {
        if let Ok(cands) = build_candidates(store_path, edges_path) {
            return Ok(cands);
        }
    }
    let aliases = resolve::load_aliases(edges_path)?;
    let edge_file = EdgeFile::load(edges_path)?;
    let mut seen: HashSet<String> = HashSet::new();
    for e in &edge_file.edges {
        seen.insert(e.source.clone());
        seen.insert(e.target.clone());
    }
    let mut symbols: Vec<String> = seen.into_iter().collect();
    symbols.sort();
    Ok(symbols
        .into_iter()
        .map(|name| Candidate {
            id: aliases.as_ref().and_then(|a| a.gene_id_for(&name)),
            aliases: aliases
                .as_ref()
                .map(|a| a.gene_aliases(&name))
                .unwrap_or_default(),
            name,
            kind: Kind::Gene,
        })
        .collect())
}

/// Fast-path exact match check against the store before loading the full
/// candidate list: if every requested canonical name already exists verbatim
/// in Relate, skip scanning all nodes.
fn fast_exact_check(store_path: &Path, drugs: &[String], genes: &[String]) -> Result<bool> {
    let Ok(db) = store::open_store_read_only(store_path) else {
        return Ok(false);
    };
    let mut conn = db.connect()?;
    for d in drugs {
        if !queries::drug_exists(&mut conn, d)? {
            return Ok(false);
        }
    }
    for g in genes {
        if !queries::gene_exists(&mut conn, g)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// One match per line, for candidate listings.
fn format_matches(matches: &[resolve::Match]) -> String {
    matches
        .iter()
        .map(|m| {
            let mut line = format!("  {} ({})", m.name, m.kind.as_str());
            if let Some(id) = &m.id {
                line += &format!(" [{id}]");
            }
            if let Some(alias) = &m.via_alias {
                line += &format!(" (via alias: {alias})");
            }
            if let Some(d) = m.distance {
                line += &format!(" (distance {d})");
            }
            line
        })
        .collect::<Vec<_>>()
        .join("\n")
}

/// Resolve one user input strictly against the expected kind.
///
/// Safety rule: ONLY exact canonical names (`Tier::Exact`) and unique
/// exact aliases (`Tier::AliasExact`, such as trade name `Dupixent` ->
/// `DUPILUMAB` or previous symbol `ERBB1` -> `EGFR`) auto-proceed.
/// Prefix, substring, and fuzzy hits return an error with explicit
/// suggestions and never silently substitute a different drug or gene.
fn resolve_input_strict(
    candidates: &[Candidate],
    input: &str,
    kind: Kind,
    quiet: bool,
) -> Result<(String, Option<ResolutionRecord>)> {
    match resolve::resolve_unique(input, candidates, kind) {
        UniqueResolution::Exact(m) => Ok((m.name, None)),
        UniqueResolution::Resolved(m) => {
            if !quiet {
                if let Some(alias) = &m.via_alias {
                    println!(
                        "resolved '{input}' to {} ({}, via alias: {alias})",
                        m.name,
                        kind.as_str()
                    );
                } else {
                    println!("resolved '{input}' to {} ({})", m.name, kind.as_str());
                }
            }
            let rec = ResolutionRecord {
                input: input.to_string(),
                canonical: m.name.clone(),
                kind,
                tier: m.tier,
                via_alias: m.via_alias,
            };
            Ok((m.name, Some(rec)))
        }
        UniqueResolution::Suggested(matches) => Err(format!(
            "no exact {} matches '{input}' (will not auto-substitute); did you mean:\n{}",
            kind.as_str(),
            format_matches(&matches)
        )
        .into()),
        UniqueResolution::Ambiguous(matches) => Err(format!(
            "'{input}' is ambiguous for a {} — candidates:\n{}",
            kind.as_str(),
            format_matches(&matches)
        )
        .into()),
        UniqueResolution::NoMatch => {
            let other_kind: Vec<resolve::Match> = resolve::resolve(input, candidates)
                .into_iter()
                .filter(|m| m.kind != kind && m.tier != Tier::Fuzzy)
                .collect();
            if !other_kind.is_empty() {
                let shown = &other_kind[..other_kind.len().min(10)];
                Err(format!(
                    "no {} matches '{input}'; the store's closest matches are another kind:\n{}",
                    kind.as_str(),
                    format_matches(shown)
                )
                .into())
            } else {
                // Keep closest fallback within the requested kind so a missing gene
                // suggests genes, never unrelated drugs.
                let in_kind: Vec<Candidate> = candidates
                    .iter()
                    .filter(|c| c.kind == kind)
                    .cloned()
                    .collect();
                let near = resolve::closest(input, &in_kind, 5);
                Err(format!(
                    "no {} matches '{input}'; closest {}s in the store:\n{}",
                    kind.as_str(),
                    kind.as_str(),
                    format_matches(&near)
                )
                .into())
            }
        }
    }
}

/// `find`: resolve a name across drugs, genes, and diseases.
fn cmd_find(
    store_path: &Path,
    edges_path: &Path,
    query: &str,
    kind_filter: Option<Kind>,
    as_json: bool,
) -> Result<()> {
    let candidates = build_candidates(store_path, edges_path)?;
    let pool: Vec<Candidate> = match kind_filter {
        Some(k) => candidates.into_iter().filter(|c| c.kind == k).collect(),
        None => candidates,
    };
    let matches = resolve::resolve(query, &pool);
    let strong: Vec<&resolve::Match> = matches.iter().filter(|m| m.tier != Tier::Fuzzy).collect();

    if as_json {
        let found = !strong.is_empty();
        let shown: Vec<resolve::Match> = if found {
            strong.into_iter().take(25).cloned().collect()
        } else if !matches.is_empty() {
            matches.into_iter().take(10).collect()
        } else {
            resolve::closest(query, &pool, 5)
        };
        let payload = serde_json::json!({
            "query": query,
            "matched": found,
            "matches": shown,
            "disclaimer": brakecheck::DISCLAIMER,
        });
        println!("{}", serde_json::to_string_pretty(&payload)?);
        return if found {
            Ok(())
        } else {
            Err(format!("no match for '{query}'").into())
        };
    }

    let line = |m: &resolve::Match| {
        let mut s = format!(
            "{}  {}  {}",
            m.name,
            m.kind.as_str(),
            m.id.as_deref().unwrap_or("-")
        );
        if let Some(alias) = &m.via_alias {
            s += &format!("  (via alias: {alias})");
        }
        s
    };
    if !strong.is_empty() {
        for m in strong.iter().take(25) {
            println!("{}", line(m));
        }
        if strong.len() > 25 {
            println!("  ... and {} more", strong.len() - 25);
        }
        return Ok(());
    }
    println!("no exact match; closest:");
    let near: Vec<resolve::Match> = if !matches.is_empty() {
        matches
    } else {
        resolve::closest(query, &pool, 5)
    };
    for m in near.iter().take(10) {
        println!("{}", line(m));
    }
    Err(format!("no match for '{query}'").into())
}

fn atomic_write(path: &Path, bytes: &[u8]) -> Result<()> {
    let fname = path.file_name().and_then(|s| s.to_str()).unwrap_or("tmp");
    let tmp = path.with_file_name(format!(".{fname}.tmp.{}", std::process::id()));
    std::fs::write(&tmp, bytes)?;
    std::fs::rename(&tmp, path)?;
    Ok(())
}

fn cmd_fetch(out_dir: &Path, from_tsv: Option<&Path>) -> Result<()> {
    std::fs::create_dir_all(out_dir)?;

    if let Some(local_tsv) = from_tsv {
        let tsv = std::fs::read_to_string(local_tsv)?;
        let edge_file = omnipath::ingest_tsv(&tsv)?;
        let edges_json = edge_file.to_json()?;
        let edges_path = out_dir.join("edges.json");
        atomic_write(&edges_path, edges_json.as_bytes())?;
        println!(
            "edges -> {} (rows_raw {}, rows_after_filter {}, edges_after_dedup {}, genes {}, activates {}, inhibits {})",
            edges_path.display(),
            edge_file.counts.rows_raw,
            edge_file.counts.rows_after_filter,
            edge_file.counts.edges_after_dedup,
            edge_file.counts.genes,
            edge_file.counts.activates,
            edge_file.counts.inhibits,
        );
        return Ok(());
    }

    let tsv = omnipath::download_tsv()?;
    let edge_file = omnipath::ingest_tsv(&tsv)?;
    let edges_json = edge_file.to_json()?;

    let raw_path = out_dir.join("omnipath_raw.tsv");
    atomic_write(&raw_path, tsv.as_bytes())?;
    println!(
        "omnipath raw TSV -> {} ({} bytes)",
        raw_path.display(),
        tsv.len()
    );

    let edges_path = out_dir.join("edges.json");
    atomic_write(&edges_path, edges_json.as_bytes())?;
    println!(
        "edges -> {} (rows_raw {}, rows_after_filter {}, edges_after_dedup {}, genes {}, activates {}, inhibits {})",
        edges_path.display(),
        edge_file.counts.rows_raw,
        edge_file.counts.rows_after_filter,
        edge_file.counts.edges_after_dedup,
        edge_file.counts.genes,
        edge_file.counts.activates,
        edge_file.counts.inhibits,
    );

    let (diseases, mechs) = opentargets::fetch_all()?;
    let diseases_json = serde_json::to_string_pretty(&diseases)?;
    let mechs_json = serde_json::to_string_pretty(&mechs)?;

    let diseases_path = out_dir.join("opentargets_diseases.json");
    atomic_write(&diseases_path, diseases_json.as_bytes())?;
    let mechs_path = out_dir.join("opentargets_drug_mechanisms.json");
    atomic_write(&mechs_path, mechs_json.as_bytes())?;
    println!(
        "opentargets -> {} diseases, {} drug mechanisms",
        diseases.len(),
        mechs.len()
    );
    Ok(())
}

fn default_diseases_sibling(mechanisms_path: &Path) -> PathBuf {
    let fname = mechanisms_path
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("");
    if fname.contains("_full") {
        mechanisms_path.with_file_name("opentargets_diseases_full.json")
    } else {
        mechanisms_path.with_file_name("opentargets_diseases.json")
    }
}

fn cmd_load(
    store_path: &Path,
    edges_path: &Path,
    mechanisms_path: &Path,
    diseases_path: Option<&Path>,
    no_enrich: bool,
) -> Result<()> {
    let edge_file = EdgeFile::load(edges_path)?;
    let counts = store::load_store(store_path, &edge_file)?;
    println!("genes loaded: {}", counts.genes);
    println!("edges loaded: {}", counts.edges);

    let diseases_path = diseases_path
        .map(Path::to_path_buf)
        .unwrap_or_else(|| default_diseases_sibling(mechanisms_path));
    let mechs = opentargets::load_mechanisms(mechanisms_path)?;
    let diseases = opentargets::load_diseases(&diseases_path)?;
    let db = store::open_store(store_path)?;
    let mut conn = db.connect()?;
    let mut counts = store::add_drugs(&mut conn, &mechs, &diseases)?;
    println!("Drug {}", counts.drugs);
    println!("Disease {}", counts.diseases);
    println!("TARGETS {}", counts.targets);
    println!("USED_FOR {}", counts.used_for);
    println!(
        "bare Gene nodes created for out-of-network targets: {}",
        counts.bare_genes
    );

    if !no_enrich {
        if let Some((_, _, wmap)) = warnings::load_warnings_map(edges_path)? {
            let n = store::add_warnings(&mut conn, &wmap)?;
            counts.warnings = n;
            println!("Warning {} (HAS_WARNING attached inside Relate)", n);
        }
        if let Some((_, _, tmap)) = brakecheck::tissue::load_sidecar(edges_path)? {
            let (tissues, rels) = store::add_tissues(&mut conn, &tmap)?;
            counts.tissues = tissues;
            counts.expressed_in = rels;
            println!(
                "Tissue {} ({} EXPRESSED_IN edges inside Relate)",
                tissues, rels
            );
        }
        if let Some(aliases) = resolve::load_aliases(edges_path)? {
            let alias_strings = store::add_aliases(&mut conn, &aliases)?;
            println!(
                "Aliases embedded: {} alias strings on Drug/Gene/Disease nodes (indexed by entity_names fulltext)",
                alias_strings
            );
        }
    }

    let total_edges = counts.edges + counts.warnings + counts.expressed_in;
    println!(
        "store check: {} Gene nodes, {} relationships total",
        counts.genes, total_edges
    );
    Ok(())
}

pub(crate) fn parse_remove_edge(spec: &str) -> Result<(String, String)> {
    let Some((from, to)) = spec.split_once(':') else {
        return Err(format!("--remove-edge expects FROM:TO, got '{spec}'").into());
    };
    let from = from.trim();
    let to = to.trim();
    if from.is_empty() || to.is_empty() {
        return Err(format!("--remove-edge expects non-empty FROM:TO, got '{spec}'").into());
    }
    Ok((from.to_string(), to.to_string()))
}

fn format_feedback_loop(fl: &FeedbackLoop) -> String {
    let cycle_kind = if fl.cycle_sign < 0 {
        "negative feedback cycle"
    } else {
        "positive feedback cycle"
    };
    let ret_sign = if fl.return_sign < 0 { "-1" } else { "+1" };
    let mut chain = vec![fl.from.clone()];
    for ((rel, paper), node) in fl
        .return_rels
        .iter()
        .zip(fl.return_papers.iter())
        .zip(fl.return_hops.iter().skip(1))
    {
        chain.push(format!("-{rel}[{paper}]-> {node}"));
    }
    let hops = fl.return_rels.len();
    let unit = if hops == 1 { "hop" } else { "hops" };
    format!(
        "{} ({hops} return {unit}; return sign {ret_sign}, {cycle_kind})",
        chain.join(" ")
    )
}

fn print_check_report(report: &CheckReport) {
    println!(
        "=== BrakeCheck: {} -> {} ===\n",
        report.drug, report.readout
    );

    if let Some(badge) = &report.warning_badge {
        println!("SAFETY WARNING [{badge}] (Open Targets drug_warning in Relate):");
        for w in report.warnings.iter().take(5) {
            println!("    - {}", w.format_short());
        }
        if report.warnings.len() > 5 {
            println!(
                "    - ... and {} more warning entries",
                report.warnings.len() - 5
            );
        }
        println!();
    }

    // Drug context from the store: target action(s) + approved disease indications.
    if !report.target_actions.is_empty() || !report.indications.is_empty() {
        let mut ctx_parts: Vec<String> = Vec::new();
        let primary_target = report
            .path
            .as_ref()
            .and_then(|p| p.hops.first())
            .map(String::as_str);
        if let Some(t) = primary_target {
            let acts: Vec<&str> = report
                .target_actions
                .iter()
                .filter(|a| a.target == t)
                .filter_map(|a| a.action.as_deref())
                .collect::<BTreeSet<_>>()
                .into_iter()
                .collect();
            let act_str = if acts.is_empty() {
                "action not filed".to_string()
            } else {
                acts.join(" / ")
            };
            ctx_parts.push(format!("target {t} ({act_str})"));
        }
        if !report.indications.is_empty() {
            let shown: Vec<&str> = report
                .indications
                .iter()
                .take(5)
                .map(|(_, name)| name.as_str())
                .collect();
            let suffix = if report.indications.len() > 5 {
                format!(" (+{} more)", report.indications.len() - 5)
            } else {
                String::new()
            };
            ctx_parts.push(format!("approved for: {}{suffix}", shown.join(", ")));
        }
        if !ctx_parts.is_empty() {
            println!("CONTEXT: {}\n", ctx_parts.join("; "));
        }
    }

    // Prior graph memory recalled from Relate.
    if !report.prior_claims.is_empty() {
        println!(
            "PRIOR GRAPH MEMORY - {} previously verified claim(s) in Relate:",
            report.prior_claims.len()
        );
        for pc in &report.prior_claims {
            let ts = pc.recorded_at.as_deref().unwrap_or("recorded");
            let papers = if pc.papers.is_empty() {
                String::new()
            } else {
                format!("; papers: {}", pc.papers.join(", "))
            };
            println!("    [{}] '{}' (recorded {ts}{papers})", pc.verdict, pc.text);
        }
        println!();
    }

    // --- Q1: the path ------------------------------------------------
    println!("Q1 THE PATH - how does the drug's target reach the readout?");
    for (paper, note) in &report.evidence_notes {
        println!("    Evidence review [{paper}] {note}");
    }
    if let Some(path) = &report.path {
        println!("    {}", path.format());
        for (hop, paper) in path.hops.windows(2).zip(&path.papers) {
            if let Some(url) = pubmed_url(paper) {
                println!("    {} -> {}  {url}", hop[0], hop[1]);
            }
        }
        if path.is_direct() {
            println!("    (0 hops: drug directly targets the readout itself)\n");
        } else {
            let n = path.hop_count();
            let unit = if n == 1 { "hop" } else { "hops" };
            println!("    ({n} {unit}, paper on every hop)\n");
        }

        // --- Q2: the pushback --------------------------------------------
        println!("Q2 THE PUSHBACK - what fights this path?");
        println!(
        "    {} inbound INHIBITS edges land on path nodes ({} outbound INHIBITS leave path nodes):",
        report.brakes_landing_on_path.len(),
        report.outbound_inhibits.len()
    );
        for b in report.brakes_landing_on_path.iter().take(10) {
            println!("    {} -INHIBITS[{}]-> {}", b.from_gene, b.paper, b.to_gene);
        }
        if report.brakes_landing_on_path.len() > 10 {
            println!(
                "    ... and {} more inbound brakes",
                report.brakes_landing_on_path.len() - 10
            );
        }
        if report.feedback_loops.is_empty() {
            println!(
                "    short feedback loops (<= {} return hops between path nodes): none\n",
                queries::FEEDBACK_MAX_HOPS
            );
        } else {
            println!(
                "    short feedback loops (<= {} return hops between path nodes):",
                queries::FEEDBACK_MAX_HOPS
            );
            for fl in report.feedback_loops.iter().take(5) {
                println!("    {}", format_feedback_loop(fl));
            }
            if report.feedback_loops.len() > 5 {
                println!(
                    "    ... and {} more short feedback loops",
                    report.feedback_loops.len() - 5
                );
            }
            println!();
        }
    } else {
        println!("    No signed path found from any target to this readout.\n");
    }
    // --- Q3: the claim check ------------------------------------------
    println!("Q3 THE CLAIM CHECK - does the graph agree with a stated mechanism?");
    let hops = |o: Option<usize>| match o {
        Some(n) => format!("{n} hops"),
        None => "no path".to_string(),
    };
    if report.claims.is_empty() {
        println!(
            "    (no mechanism claim supplied; pass --through <GENE> to test a conduit and record it in Relate)"
        );
    } else {
        for c in &report.claims {
            let note = match c.written_back {
                Some(true) => "recorded in Relate",
                Some(false) => "already recorded in Relate",
                None if c.verdict == queries::Verdict::TrivialEndpoint => {
                    "not recorded; endpoint gene"
                }
                None => "not written back; --no-write",
            };
            println!(
                "    claim: '{}' -> {} ({note}; direct {}, through {} {})",
                c.text,
                c.verdict,
                hops(c.direct_hops),
                c.through,
                hops(c.through_hops),
            );
            if let Some(witness) = &c.witness {
                println!("      via {}", witness.join(" -> "));
            }
        }
    }
    println!();

    // --- Qualitative sign propagation & sensitivity -------------------
    if let Some(l) = &report.ladder {
        if let (Some(dir), Some(r2), Some(r2_plus)) = (l.direction, &l.rung2, &l.rung2_plus_one) {
            let verb = if dir == -1 { "block" } else { "activate" };
            let src_note = if l.direction_overridden {
                ", user --direction override"
            } else {
                ""
            };
            println!(
                "SIGN PROPAGATION & SENSITIVITY - what if we {verb} {}? (horizon {} hops{src_note})",
                l.target, l.horizon
            );
            if l.conflicting_target_actions {
                println!(
                    "    note: {} has conflicting Open Targets action types on {}; showing requested direction {dir}",
                    report.drug, l.target
                );
            }
            println!(
                "    Intervention (do): {verb} {} -> {} goes {}",
                l.target,
                report.readout,
                r2.prediction.to_uppercase()
            );
            for (sign, witness) in &r2.witnesses {
                println!(
                    "      via {} (sign {}1)",
                    ladder::format_signed_witness(&l.target, witness),
                    if *sign > 0 { "+" } else { "-" }
                );
            }
            if r2_plus.prediction != r2.prediction {
                println!(
                    "    One hop further out ({} hops) it turns {} -- a longer opposing detour exists. Direction holds at shorter horizons only.",
                    l.horizon + 1,
                    r2_plus.prediction.to_uppercase()
                );
            } else {
                println!(
                    "    One hop further out ({} hops) the call is still {}.",
                    l.horizon + 1,
                    r2_plus.prediction.to_uppercase()
                );
            }
            if let Some(c) = &l.rung3 {
                if !c.edge_existed || c.verdict == "edge_not_found" {
                    println!(
                        "    Edge-deletion sensitivity: {} -> {} does not exist in the signed network (nothing removed)",
                        c.removed_edge.0, c.removed_edge.1
                    );
                } else {
                    println!(
                        "    Edge-deletion sensitivity: delete {} -> {} => {}",
                        c.removed_edge.0,
                        c.removed_edge.1,
                        c.verdict.to_uppercase()
                    );
                    if c.verdict == "unchanged" {
                        for witness in c.after.witnesses.values() {
                            println!(
                                "      backup route carries it: {}",
                                ladder::format_signed_witness(&l.target, witness)
                            );
                        }
                    }
                }
            }
        } else {
            let reason = if l.conflicting_target_actions {
                format!(
                    "{} has conflicting Open Targets action types on {}",
                    report.drug, l.target
                )
            } else {
                format!(
                    "{} has no directional Open Targets action sign on {}",
                    report.drug, l.target
                )
            };
            println!(
                "SIGN PROPAGATION & SENSITIVITY - UNCALLED ({reason}; horizon {} hops)",
                l.horizon
            );
            println!(
                "    Pass --direction -1 (block) or --direction 1 (activate) to run a directional intervention."
            );
            if let Some(hb) = &l.hypothetical_if_blocked {
                println!(
                    "    Hypothetical if {} is blocked (-1):   {} goes {}",
                    l.target,
                    report.readout,
                    hb.prediction.to_uppercase()
                );
                for (sign, witness) in &hb.witnesses {
                    println!(
                        "      via {} (sign {}1)",
                        ladder::format_signed_witness(&l.target, witness),
                        if *sign > 0 { "+" } else { "-" }
                    );
                }
            }
            if let Some(ha) = &l.hypothetical_if_activated {
                println!(
                    "    Hypothetical if {} is activated (+1): {} goes {}",
                    l.target,
                    report.readout,
                    ha.prediction.to_uppercase()
                );
                for (sign, witness) in &ha.witnesses {
                    println!(
                        "      via {} (sign {}1)",
                        ladder::format_signed_witness(&l.target, witness),
                        if *sign > 0 { "+" } else { "-" }
                    );
                }
            }
        }
    } else if report.direct_action_sign.is_some() {
        let effect = match report.direct_action_sign {
            Some(-1) => "DOWN (direct inhibition/blockade)",
            Some(1) => "UP (direct activation/agonism)",
            _ => "UNCALLED (action type has no directional sign)",
        };
        println!("DIRECT TARGET ACTION (0 hops - sign propagation not needed):");
        println!(
            "    {} directly targets {} -> {}",
            report.drug, report.readout, effect
        );
        if let Some(direction) = report.direct_direction_override {
            let hypothetical = if direction == -1 { "DOWN" } else { "UP" };
            println!("    Hypothetical user override (--direction={direction}): {hypothetical}");
        }
    }
}

fn cmd_claims(
    store_path: &Path,
    edges_path: &Path,
    drug: Option<&str>,
    gene: Option<&str>,
    readout: Option<&str>,
    verdict: Option<&str>,
    as_json: bool,
) -> Result<()> {
    let db = store::open_store_read_only(store_path)?;
    let mut conn = db.connect()?;

    // Allow brand/alias filters (e.g. --drug Dupixent) without failing on unfound names.
    let resolve_opt = |raw: Option<&str>, kind: Kind| -> Option<String> {
        let r = raw?;
        if let Ok(cands) = build_candidates(store_path, edges_path) {
            if let UniqueResolution::Exact(m) | UniqueResolution::Resolved(m) =
                resolve::resolve_unique(r, &cands, kind)
            {
                return Some(m.name);
            }
        }
        Some(r.to_string())
    };
    let drug_r = resolve_opt(drug, Kind::Drug);
    let gene_r = resolve_opt(gene, Kind::Gene);
    let readout_r = resolve_opt(readout, Kind::Gene);

    let claims = queries::recall_claims(
        &mut conn,
        drug_r.as_deref(),
        gene_r.as_deref(),
        readout_r.as_deref(),
        verdict,
    )?;

    if as_json {
        let payload = serde_json::json!({
            "count": claims.len(),
            "claims": claims,
            "disclaimer": brakecheck::DISCLAIMER,
        });
        println!("{}", serde_json::to_string_pretty(&payload)?);
        return Ok(());
    }

    println!(
        "=== BrakeCheck graph memory: {} stored claim(s) ===\n",
        claims.len()
    );
    if claims.is_empty() {
        println!("(no recorded claims match these filters; run `brakecheck-cli check --through <GENE>` to verify and record one)");
        return Ok(());
    }
    for c in &claims {
        let hops = match (c.direct_hops, c.through_hops) {
            (Some(d), Some(t)) => format!("direct {d} hops, through {} {t} hops", c.through),
            (Some(d), None) => format!("direct {d} hops, through {} no path", c.through),
            _ => format!("through {}", c.through),
        };
        let ts = c.recorded_at.as_deref().unwrap_or("-");
        println!("[{}] {}", c.verdict, c.text);
        println!("    {hops}; recorded: {ts}");
        for (paper, note) in &c.evidence_notes {
            println!("    Evidence review [{paper}] {note}");
        }
        if !c.papers.is_empty() {
            let role = if c.verdict == "detour" {
                "shorter route"
            } else {
                "claimed route"
            };
            for paper in &c.papers {
                let url = pubmed_url(paper).unwrap_or_default();
                println!("    {role}  {paper}  {url}");
            }
        }
    }
    Ok(())
}

fn pubmed_url(paper: &str) -> Option<String> {
    let id = paper.strip_prefix("PMID:")?;
    (!id.is_empty() && id.bytes().all(|b| b.is_ascii_digit()))
        .then(|| format!("https://pubmed.ncbi.nlm.nih.gov/{id}/"))
}

/// Current UTC time as YYYYMMDD-HHMMSS, from the system clock.
fn utc_stamp() -> String {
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
    format!("{yr:04}{mo:02}{d:02}-{h:02}{mi:02}{sec:02}")
}

const GIT_HASH: Option<&str> = option_env!("BRAKECHECK_GIT_HASH");

fn detect_drug_source(
    edges_path: &Path,
    store_drug_count: usize,
) -> Option<brakecheck::report::DrugSource> {
    let dir = edges_path.parent().unwrap_or(Path::new(""));
    let full_candidate = dir.join("opentargets_mechanisms_full.json");
    let demo_candidate = dir.join("opentargets_drug_mechanisms.json");

    if store_drug_count > 100 {
        if let Ok(bytes) = std::fs::read(&full_candidate) {
            return Some(brakecheck::report::DrugSource::FullMechanismsFile {
                sha256: brakecheck::manifest::sha256_hex(&bytes),
            });
        }
    }
    std::fs::read(&demo_candidate).ok().map(|bytes| {
        brakecheck::report::DrugSource::MechanismsFile {
            sha256: brakecheck::manifest::sha256_hex(&bytes),
        }
    })
}

fn graph_counts(adj: &Adj) -> (usize, usize) {
    let mut genes: HashSet<&str> = HashSet::new();
    let mut edges = 0usize;
    for (src, outs) in adj {
        genes.insert(src.as_str());
        edges += outs.len();
        for (dst, _, _) in outs {
            genes.insert(dst.as_str());
        }
    }
    (edges, genes.len())
}

/// The inverse problem: who can reach the readout, and which store drugs
/// touch that set? Reads graph, weights, tissues, and warnings directly
/// from Relate (falling back to `--edges` only for store-free `--no-drugs` runs).
#[allow(clippy::too_many_arguments)]
fn cmd_influence(
    store_path: &Path,
    edges_path: &Path,
    readout: &str,
    resolutions: Vec<ResolutionRecord>,
    max_hops: usize,
    out_dir: Option<&Path>,
    no_drugs: bool,
    tissue_name: Option<&str>,
    as_json: bool,
) -> Result<brakecheck::report::InfluenceSummary> {
    use brakecheck::manifest::{
        EdgesInput, Inputs, Manifest, RunInfo, StoreInput, TissueInput, ToolInfo, WarningsInput,
    };
    use brakecheck::report::{Provenance, TissueStamp};

    let command_line = std::env::args().collect::<Vec<_>>().join(" ");

    // Open Relate read-only when present (required unless --no-drugs).
    let store_db = if !no_drugs {
        Some(store::open_store_read_only(store_path)?)
    } else if store_path.exists() {
        store::open_store_read_only(store_path).ok()
    } else {
        None
    };
    let mut store_conn = match &store_db {
        Some(db) => Some(db.connect()?),
        None => None,
    };

    // Load signed signaling graph + OmniPath source weights from Relate first,
    // falling back to edges.json only when running store-free (--no-drugs).
    let loaded_from_store = store_conn.is_some();
    let (full_adj, weights, source_file_sha256, edge_count, gene_count) =
        if let Some(conn) = &mut store_conn {
            let (adj, w) = ladder::load_graph_from_store(conn)?;
            let (ec, gc) = graph_counts(&adj);
            let file_sha = std::fs::read(edges_path)
                .ok()
                .map(|b| brakecheck::manifest::sha256_hex(&b));
            (adj, w, file_sha, ec, gc)
        } else {
            let edges_bytes = std::fs::read(edges_path)?;
            let file_sha = brakecheck::manifest::sha256_hex(&edges_bytes);
            let edge_file = EdgeFile::from_json(&String::from_utf8(edges_bytes)?)?;
            let adj = ladder::graph_from_file(&edge_file);
            let w = ladder::weights_from_file(&edge_file);
            let (ec, gc) = graph_counts(&adj);
            (adj, w, Some(file_sha), ec, gc)
        };
    // Canonical SHA-256 of the actual analyzed graph (directory-independent!).
    let graph_sha256 = ladder::fingerprint_graph(&full_adj);

    // Tissue expression: prefer Relate `:EXPRESSED_IN` layer; fall back to sidecar JSON if empty.
    let mut sidecar_file_info: Option<(PathBuf, Vec<u8>)> = None;
    let tissue_map: Option<TissueMap> = {
        let from_store = match &mut store_conn {
            Some(conn) => queries::tissue_map_from_store(conn)?,
            None => None,
        };
        if let Some(tm) = from_store {
            if let Ok(bytes) = std::fs::read(brakecheck::tissue::sidecar_path(edges_path)) {
                sidecar_file_info = Some((brakecheck::tissue::sidecar_path(edges_path), bytes));
            }
            Some(tm)
        } else if let Some((path, bytes, tm)) = brakecheck::tissue::load_sidecar(edges_path)? {
            sidecar_file_info = Some((path, bytes));
            Some(tm)
        } else {
            None
        }
    };

    let mut tissue_filter: Option<String> = None;
    let mut readout_expressed_in_tissue: Option<bool> = None;
    let adj = match tissue_name {
        Some(name) => {
            let Some(map) = &tissue_map else {
                return Err(format!(
                    "--tissue {name}: no tissue expression data in Relate or at {}",
                    brakecheck::tissue::sidecar_path(edges_path).display()
                )
                .into());
            };
            let Some(canonical) = map.canonical_tissue(name) else {
                return Err(format!(
                    "--tissue {name}: no such tissue (available: {})",
                    map.all_tissues().join(", ")
                )
                .into());
            };
            let keep = map.genes_in_tissue(&canonical);
            readout_expressed_in_tissue = Some(keep.contains(readout));
            tissue_filter = Some(canonical);
            ladder::filter_genes(&full_adj, &|g: &str| keep.contains(g))
        }
        None => full_adj,
    };
    let pre = ladder::preimage(&adj, readout, max_hops);

    // Drug layer + safety warnings directly from Relate (unless --no-drugs).
    let mut warnings_sidecar_info: Option<(PathBuf, Vec<u8>, usize, usize)> = None;
    let (drug_paths, actions, store_info, drug_warnings_by_name) = if no_drugs {
        (None, None, None, None)
    } else {
        let conn = store_conn.as_mut().expect("store open when !no_drugs");
        let (drugs, diseases) = queries::drug_layer_counts(conn)?;
        let actions = queries::all_drug_target_actions(conn)?;
        let include_direct = readout_expressed_in_tissue.unwrap_or(true);
        let paths = brakecheck::report::build_drug_paths_filtered(&pre, &actions, include_direct);

        let from_store_warnings = queries::all_drug_warnings_from_store(conn)?;
        let by_name: Option<BTreeMap<String, Vec<DrugWarning>>> = if !from_store_warnings.is_empty()
        {
            if let Some((wp, wb, wm)) = warnings::load_warnings_map(edges_path)? {
                warnings_sidecar_info = Some((wp, wb, wm.drug_count(), wm.warning_count()));
            }
            Some(from_store_warnings)
        } else if let Some((wp, wb, wm)) = warnings::load_warnings_map(edges_path)? {
            let ids = queries::all_drug_ids(conn)?;
            let mapped = wm.by_drug_name(&ids);
            warnings_sidecar_info = Some((wp, wb, wm.drug_count(), wm.warning_count()));
            Some(mapped)
        } else {
            None
        };

        (
            Some(paths),
            Some(actions),
            Some((drugs as usize, diseases as usize)),
            by_name,
        )
    };

    let mut summary = brakecheck::report::summarize_influence(
        &pre,
        drug_paths.as_deref().unwrap_or(&[]),
        max_hops,
        tissue_filter.clone(),
        &weights,
        drug_warnings_by_name.as_ref(),
        25,
    );
    summary.resolutions = resolutions;
    summary.readout_expressed_in_tissue = readout_expressed_in_tissue;

    // Write disk artifacts unless running pure `--json` without an explicit `--out` directory.
    let write_disk = !as_json || out_dir.is_some();
    let mut folder_written: Option<(PathBuf, Vec<String>)> = None;
    if write_disk {
        let drug_source = store_info.and_then(|(drugs, _)| detect_drug_source(edges_path, drugs));
        let stamp = utc_stamp();
        let prov = Provenance {
            generated_stamp: stamp.clone(),
            tool: format!("{} {}", env!("CARGO_PKG_NAME"), env!("CARGO_PKG_VERSION")),
            edge_count,
            gene_count,
            drug_layer: store_info,
            tool_version: env!("CARGO_PKG_VERSION").to_string(),
            git_commit: GIT_HASH.map(str::to_string),
            edges_sha256: source_file_sha256
                .clone()
                .unwrap_or_else(|| graph_sha256.clone()),
            drug_source,
            tissue: match (&tissue_map, &tissue_filter) {
                (None, _) => TissueStamp::Absent,
                (Some(map), filter) => TissueStamp::Present {
                    genes: map.expressed_gene_count(),
                    tissues: map.tissue_count(),
                    filter: filter.clone(),
                },
            },
        };

        let base = out_dir
            .map(Path::to_path_buf)
            .unwrap_or_else(|| PathBuf::from("."));
        let folder = base.join(format!("influence-{readout}-{stamp}"));
        let written = brakecheck::report::write_artifacts_full(
            &folder,
            &pre,
            drug_paths.as_deref(),
            max_hops,
            &prov,
            tissue_map.as_ref(),
            drug_warnings_by_name.as_ref(),
            &weights,
        )?;

        let artifacts = brakecheck::manifest::hash_artifacts(&folder, &written)?;
        let manifest = Manifest {
            tool: ToolInfo {
                name: env!("CARGO_PKG_NAME").to_string(),
                version: env!("CARGO_PKG_VERSION").to_string(),
                git_commit: GIT_HASH.map(str::to_string),
            },
            run: RunInfo {
                timestamp: stamp,
                readout: readout.to_string(),
                max_hops,
                tissue: tissue_filter.clone(),
                no_drugs,
                command_line,
            },
            inputs: Inputs {
                edges: EdgesInput {
                    path: if loaded_from_store {
                        store_path.display().to_string()
                    } else {
                        edges_path.display().to_string()
                    },
                    sha256: graph_sha256,
                    source_file_sha256,
                    edges: edge_count,
                    genes: gene_count,
                },
                store: store_info.map(|(drugs, diseases)| StoreInput {
                    path: store_path.display().to_string(),
                    drugs,
                    diseases,
                }),
                mechanisms: None,
                tissue_sidecar: tissue_map.as_ref().map(|map| TissueInput {
                    path: sidecar_file_info
                        .as_ref()
                        .map(|(p, _)| p.display().to_string())
                        .unwrap_or_else(|| store_path.display().to_string()),
                    sha256: sidecar_file_info
                        .as_ref()
                        .map(|(_, b)| brakecheck::manifest::sha256_hex(b))
                        .unwrap_or_else(|| "relate-store".to_string()),
                    genes: map.expressed_gene_count(),
                    tissues: map.tissue_count(),
                }),
                warnings_sidecar: warnings_sidecar_info.map(|(p, b, d, w)| WarningsInput {
                    path: p.display().to_string(),
                    sha256: brakecheck::manifest::sha256_hex(&b),
                    drugs_with_warnings: d,
                    warnings: w,
                }),
            },
            artifacts,
        };
        brakecheck::manifest::write_manifest(&folder, &manifest)?;
        folder_written = Some((folder, written));
    }

    if as_json {
        return Ok(summary);
    }

    println!("=== BrakeCheck influence: who can reach {readout}? ===\n");
    println!(
        "INFLUENCE - the pre-image of {readout}: every gene with a signed simple path to {readout}, up to {max_hops} hops"
    );

    let class_counts = |genes: &[&ladder::Influence]| {
        let (mut act, mut inh, mut both) = (0usize, 0usize, 0usize);
        for g in genes {
            match g.signs.as_slice() {
                [1] => act += 1,
                [-1] => inh += 1,
                _ => both += 1,
            }
        }
        (act, inh, both)
    };
    for d in 1..=max_hops {
        let at_d: Vec<&ladder::Influence> =
            pre.genes.values().filter(|g| g.distance == d).collect();
        if at_d.is_empty() {
            continue;
        }
        let (act, inh, both) = class_counts(&at_d);
        println!(
            "    distance {d}: {} genes ({act} activates only, {inh} inhibits only, {both} both signs)",
            at_d.len()
        );
    }
    let all: Vec<&ladder::Influence> = pre.genes.values().collect();
    let (act, inh, both) = class_counts(&all);
    println!(
        "    total: {} genes reach {readout} within {max_hops} hops ({act} activates only, {inh} inhibits only, {both} both signs)",
        all.len()
    );

    if let (Some(paths), Some(actions)) = (&drug_paths, &actions) {
        let n_drugs: BTreeSet<&str> = paths.iter().map(|p| p.drug.as_str()).collect();
        let n_pairs: BTreeSet<(&str, &str)> = paths
            .iter()
            .map(|p| (p.drug.as_str(), p.target.as_str()))
            .collect();
        println!(
            "    drugs touching the set: {} drugs ({} direct), {} drug targets, {} drug paths",
            n_drugs.len(),
            summary.direct_drugs.len(),
            n_pairs.len(),
            paths.len()
        );
        if summary.withdrawn_drugs_count > 0 || summary.black_box_drugs_count > 0 {
            println!(
                "    safety warnings among hitting drugs: {} withdrawn, {} black-box warned (flagged in drugs.md)",
                summary.withdrawn_drugs_count, summary.black_box_drugs_count
            );
        }
        if !summary.direct_drugs.is_empty() {
            println!("    direct targets of {readout}:");
            for d in summary.direct_drugs.iter().take(5) {
                let badge = d
                    .warning_badge
                    .as_deref()
                    .map(|b| format!(" [{b}]"))
                    .unwrap_or_default();
                let acts = if d.actions.is_empty() {
                    "action not filed".to_string()
                } else {
                    d.actions.join(" / ")
                };
                println!("      - {}{badge} ({acts})", d.drug);
            }
        }
        if !summary.horizon_dominant_down.is_empty() {
            println!("    top horizon-dominant candidates pushing {readout} DOWN:");
            for r in summary.horizon_dominant_down.iter().take(5) {
                let badge = r
                    .warning_badge
                    .as_deref()
                    .map(|b| format!(" [{b}]"))
                    .unwrap_or_default();
                let opp = match r.opposing_hops {
                    Some(oh) => format!("opposing detour at {oh} hops"),
                    None => "unopposed".to_string(),
                };
                println!(
                    "      - {}{badge} via {} ({}h, {opp}, {}): {}",
                    r.drug,
                    r.target,
                    r.shortest_hops,
                    r.action.as_deref().unwrap_or("?"),
                    r.route
                );
            }
        }
        if !summary.horizon_dominant_up.is_empty() {
            println!("    top horizon-dominant candidates pushing {readout} UP:");
            for r in summary.horizon_dominant_up.iter().take(5) {
                let badge = r
                    .warning_badge
                    .as_deref()
                    .map(|b| format!(" [{b}]"))
                    .unwrap_or_default();
                let opp = match r.opposing_hops {
                    Some(oh) => format!("opposing detour at {oh} hops"),
                    None => "unopposed".to_string(),
                };
                println!(
                    "      - {}{badge} via {} ({}h, {opp}, {}): {}",
                    r.drug,
                    r.target,
                    r.shortest_hops,
                    r.action.as_deref().unwrap_or("?"),
                    r.route
                );
            }
        }
        let drugs_seen: BTreeSet<&str> = actions.iter().map(|a| a.drug.as_str()).collect();
        let missing: Vec<&str> = drugs_seen
            .iter()
            .copied()
            .filter(|d| !n_drugs.contains(d))
            .collect();
        if !missing.is_empty() {
            if missing.len() <= 15 {
                println!(
                    "    drugs whose targets do not reach {readout} within {max_hops} hops: {}",
                    missing.join(", ")
                );
            } else {
                println!(
                    "    {} drugs whose targets do not reach {readout} within {max_hops} hops (e.g. {}, ...)",
                    missing.len(),
                    missing[..5].join(", ")
                );
            }
        }
    } else {
        println!("    paths-only mode (--no-drugs): no drug layer computed");
    }
    if let Some(name) = &tissue_filter {
        if readout_expressed_in_tissue == Some(false) {
            println!(
                "    tissue filter: {name} (readout {readout} has no filed GTEx expression edge in {name}; direct and walked hits excluded)"
            );
        } else {
            println!("    tissue filter: {name} (only genes expressed in {name} are included)");
        }
    } else if tissue_map.is_none() {
        println!("    tissue data: not loaded in Relate and no sidecar present");
    }
    if let Some((folder, written)) = folder_written {
        println!(
            "    full report written to {} ({} + manifest.json)",
            folder.display(),
            written.join(", ")
        );
    }
    Ok(summary)
}

/// Detect whether a Cypher query is read-only so we avoid acquiring a
/// write lock or touching WAL files on pure reads.
pub(crate) fn is_read_only_cypher(cypher: &str) -> bool {
    let upper = cypher.to_ascii_uppercase();
    let write_tokens = [
        "CREATE ", "CREATE(", "MERGE ", "MERGE(", "DELETE ", "DETACH ", "SET ", "REMOVE ", "DROP ",
        "LOAD ",
    ];
    !write_tokens.iter().any(|tok| upper.contains(tok))
}

fn cmd_query(store_path: &Path, cypher: &str, as_json: bool) -> Result<()> {
    // Never silently create an empty store directory when the path is missing.
    if !store_path.exists() {
        return Err(format!(
            "Relate store not found at '{}'. Run from the brakecheck repository root, \
             pass --store <PATH>, or set BRAKECHECK_STORE.",
            store_path.display()
        )
        .into());
    }
    let db: Database = if is_read_only_cypher(cypher) {
        store::open_store_read_only(store_path)?
    } else {
        store::open_store_with_retry(store_path, Duration::from_secs(2))?
    };
    let mut conn = db.connect()?;
    let res = conn.query(cypher)?;
    let cols = res.header.columns.clone();
    let rows = rows_as_maps(&res);
    if as_json {
        let json_rows: Vec<serde_json::Value> = rows
            .iter()
            .map(|row| {
                let obj = cols
                    .iter()
                    .map(|c| (c.clone(), value_to_json(&row[c])))
                    .collect();
                serde_json::Value::Object(obj)
            })
            .collect();
        let payload = serde_json::json!({
            "columns": cols,
            "row_count": json_rows.len(),
            "rows": json_rows,
        });
        println!("{}", serde_json::to_string_pretty(&payload)?);
        return Ok(());
    }
    for row in &rows {
        let parts: Vec<String> = cols
            .iter()
            .map(|c| format!("{c}: {}", format_value(&row[c])))
            .collect();
        println!("{{{}}}", parts.join(", "));
    }
    println!("({} rows)", rows.len());
    Ok(())
}

fn print_disclaimer() {
    println!("\n{}", brakecheck::DISCLAIMER);
}

fn run() -> Result<()> {
    let cli = Cli::parse();
    let store_path = resolve_store_path(cli.store.as_ref());

    // Print the scientific disclaimer ONLY on human-readable prediction commands.
    let emit_disclaimer = matches!(
        &cli.command,
        Command::Check { json: false, .. }
            | Command::Influence { json: false, .. }
            | Command::Claims { json: false, .. }
    );

    let result = match &cli.command {
        Command::Fetch { out_dir, from_tsv } => cmd_fetch(out_dir, from_tsv.as_deref()),
        Command::Load {
            mechanisms,
            diseases,
            no_enrich,
        } => cmd_load(
            &store_path,
            &cli.edges,
            mechanisms,
            diseases.as_deref(),
            *no_enrich,
        ),
        Command::Check {
            drug,
            readout,
            through,
            direction,
            remove_edge,
            no_write,
            json,
        } => {
            let remove_parsed = match remove_edge {
                Some(spec) => Some(parse_remove_edge(spec)?),
                None => None,
            };
            let mut all_genes: Vec<String> = readout.clone();
            all_genes.extend(through.iter().cloned());
            if let Some((f, t)) = &remove_parsed {
                all_genes.push(f.clone());
                all_genes.push(t.clone());
            }

            let mut resolutions: Vec<ResolutionRecord> = Vec::new();
            let (drugs, readouts, throughs, remove_resolved) =
                if fast_exact_check(&store_path, drug, &all_genes)? {
                    (
                        drug.clone(),
                        readout.clone(),
                        through.clone(),
                        remove_parsed,
                    )
                } else {
                    let candidates = build_candidates(&store_path, &cli.edges)?;
                    let mut drugs = Vec::new();
                    for d in drug {
                        let (name, rec) = resolve_input_strict(&candidates, d, Kind::Drug, *json)?;
                        if let Some(r) = rec {
                            resolutions.push(r);
                        }
                        drugs.push(name);
                    }
                    let mut readouts = Vec::new();
                    for r in readout {
                        let (name, rec) = resolve_input_strict(&candidates, r, Kind::Gene, *json)?;
                        if let Some(rec) = rec {
                            resolutions.push(rec);
                        }
                        readouts.push(name);
                    }
                    let mut throughs = Vec::new();
                    for t in through {
                        let (name, rec) = resolve_input_strict(&candidates, t, Kind::Gene, *json)?;
                        if let Some(rec) = rec {
                            resolutions.push(rec);
                        }
                        throughs.push(name);
                    }
                    let rem = match remove_parsed {
                        Some((f, t)) => {
                            let (rf, rec1) =
                                resolve_input_strict(&candidates, &f, Kind::Gene, *json)?;
                            if let Some(rec) = rec1 {
                                resolutions.push(rec);
                            }
                            let (rt, rec2) =
                                resolve_input_strict(&candidates, &t, Kind::Gene, *json)?;
                            if let Some(rec) = rec2 {
                                resolutions.push(rec);
                            }
                            Some((rf, rt))
                        }
                        None => None,
                    };
                    (drugs, readouts, throughs, rem)
                };

            let direction_val: Option<i8> = direction
                .as_deref()
                .map(|s| s.parse().expect("clap restricts --direction to -1 or 1"));
            let pairs: Vec<(&String, &String)> = drugs
                .iter()
                .flat_map(|d| readouts.iter().map(move |r| (d, r)))
                .collect();

            // Open read-only whenever no claim writes will occur!
            let needs_write = !*no_write && !throughs.is_empty();
            let db = if needs_write {
                if !store_path.exists() {
                    return Err(format!(
                        "Relate store not found at '{}'. Pass --store <PATH> or set BRAKECHECK_STORE.",
                        store_path.display()
                    )
                    .into());
                }
                store::open_store_with_retry(&store_path, Duration::from_secs(2))?
            } else {
                store::open_store_read_only(&store_path)?
            };
            let mut conn = db.connect()?;
            let (adj, _weights) = ladder::load_graph_from_store(&mut conn)?;

            // Warnings live in Relate (`:HAS_WARNING`); only fall back to sidecar JSON
            // when querying a minimal store built with `--no-enrich`.
            let has_store_warnings = queries::store_stats(&mut conn)
                .map(|s| s.warnings > 0)
                .unwrap_or(false);
            let warnings_fallback = if has_store_warnings {
                None
            } else {
                warnings::load_warnings_map(&cli.edges)?.map(|(_, _, m)| m)
            };

            if pairs.len() == 1 {
                let (d, r) = pairs[0];
                let opts = CheckOptions {
                    drug: d.clone(),
                    readout: r.clone(),
                    direction: direction_val,
                    through: throughs,
                    remove_edge: remove_resolved,
                    write_back: needs_write,
                    resolutions,
                };
                let report = check::run_check(&mut conn, &adj, warnings_fallback.as_ref(), &opts)?;
                if *json {
                    println!("{}", serde_json::to_string_pretty(&report)?);
                } else {
                    print_check_report(&report);
                }
                Ok(())
            } else {
                let mut reports: Vec<CheckReport> = Vec::new();
                let mut failures = 0usize;
                for (d, r) in &pairs {
                    let opts = CheckOptions {
                        drug: (*d).clone(),
                        readout: (*r).clone(),
                        direction: direction_val,
                        through: throughs.clone(),
                        remove_edge: remove_resolved.clone(),
                        write_back: needs_write,
                        resolutions: resolutions.clone(),
                    };
                    match check::run_check(&mut conn, &adj, warnings_fallback.as_ref(), &opts) {
                        Ok(report) => {
                            if *json {
                                reports.push(report);
                            } else {
                                print_check_report(&report);
                            }
                        }
                        Err(e) => {
                            eprintln!("error: check {d} / {r}: {e}");
                            failures += 1;
                        }
                    }
                }
                if *json {
                    let payload = serde_json::json!({
                        "reports": reports,
                        "failures": failures,
                        "disclaimer": brakecheck::DISCLAIMER,
                    });
                    println!("{}", serde_json::to_string_pretty(&payload)?);
                }
                if failures > 0 {
                    Err(format!("{failures} of {} check pairs failed", pairs.len()).into())
                } else {
                    Ok(())
                }
            }
        }
        Command::Claims {
            drug,
            gene,
            readout,
            verdict,
            json,
        } => cmd_claims(
            &store_path,
            &cli.edges,
            drug.as_deref(),
            gene.as_deref(),
            readout.as_deref(),
            verdict.as_deref(),
            *json,
        ),
        Command::Query { cypher, json } => cmd_query(&store_path, cypher, *json),
        Command::Find { query, kind, json } => {
            let kind_filter = if kind == "any" {
                None
            } else {
                Some(Kind::parse(kind).expect("clap restricts --kind"))
            };
            cmd_find(&store_path, &cli.edges, query, kind_filter, *json)
        }
        Command::Influence {
            readout,
            max_hops,
            out,
            no_drugs,
            tissue,
            json,
        } => {
            if !(1..=12).contains(max_hops) {
                return Err(format!("--max-hops must be between 1 and 12 (got {max_hops})").into());
            }
            let resolved_readouts: Vec<(String, Vec<ResolutionRecord>)> =
                if fast_exact_check(&store_path, &[], readout)? {
                    readout.iter().map(|r| (r.clone(), Vec::new())).collect()
                } else {
                    let candidates = influence_candidates(&store_path, &cli.edges)?;
                    let mut out_vec = Vec::new();
                    for r in readout {
                        let (name, rec) = resolve_input_strict(&candidates, r, Kind::Gene, *json)?;
                        let recs = rec.into_iter().collect();
                        out_vec.push((name, recs));
                    }
                    out_vec
                };
            if resolved_readouts.len() == 1 {
                let (r, recs) = &resolved_readouts[0];
                let summary = cmd_influence(
                    &store_path,
                    &cli.edges,
                    r,
                    recs.clone(),
                    *max_hops,
                    out.as_deref(),
                    *no_drugs,
                    tissue.as_deref(),
                    *json,
                )?;
                if *json {
                    println!("{}", serde_json::to_string_pretty(&summary)?);
                }
                Ok(())
            } else {
                let mut reports = Vec::new();
                let mut failures = 0usize;
                for (r, recs) in &resolved_readouts {
                    match cmd_influence(
                        &store_path,
                        &cli.edges,
                        r,
                        recs.clone(),
                        *max_hops,
                        out.as_deref(),
                        *no_drugs,
                        tissue.as_deref(),
                        *json,
                    ) {
                        Ok(summary) => {
                            if *json {
                                reports.push(summary);
                            }
                        }
                        Err(e) => {
                            eprintln!("error: influence {r}: {e}");
                            failures += 1;
                        }
                    }
                }
                if *json {
                    let payload = serde_json::json!({
                        "reports": reports,
                        "failures": failures,
                        "disclaimer": brakecheck::DISCLAIMER,
                    });
                    println!("{}", serde_json::to_string_pretty(&payload)?);
                }
                if failures > 0 {
                    Err(format!(
                        "{failures} of {} influence readouts failed",
                        resolved_readouts.len()
                    )
                    .into())
                } else {
                    Ok(())
                }
            }
        }
        Command::Mcp { read_only } => mcp::run_mcp(&store_path, *read_only),
    };
    if result.is_ok() && emit_disclaimer {
        print_disclaimer();
    }
    result
}

/// Restore POSIX default `SIGPIPE` disposition so piping output into
/// `head` / `less` exits cleanly instead of panicking in `println!`.
#[cfg(unix)]
fn reset_sigpipe() {
    extern "C" {
        fn signal(sig: i32, handler: usize) -> usize;
    }
    const SIGPIPE: i32 = 13;
    const SIG_DFL: usize = 0;
    unsafe {
        signal(SIGPIPE, SIG_DFL);
    }
}

#[cfg(not(unix))]
fn reset_sigpipe() {}

fn main() -> ExitCode {
    reset_sigpipe();
    match run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("error: {e}");
            ExitCode::FAILURE
        }
    }
}
