//! BrakeCheck command line.
//!
//! Subcommands:
//!   fetch     — download the public sources (OmniPath TSV per the
//!               INGEST.md recipe, Open Targets drug links) and file
//!               them as data files.
//!   load      — build the indexed Relate directory store from the
//!               filed edge list, then add the drug layer.
//!   check     — run Q1 (path), Q2 (pushback), Q3 (claim check with
//!               transactional write-back to Claim + Paper nodes),
//!               Pearl's ladder (rungs 2 & 3), and FDA safety warning
//!               lookup for one or more drug x readout pairs.
//!   find      — look a name up through the shared resolver
//!               (brakecheck::resolve): exact, alias, prefix,
//!               substring, near-spelling.
//!   query     — free-form mode: run one Cypher query against the
//!               Relate store and print its rows.
//!   influence — the inverse problem: every gene that can reach a
//!               readout (its pre-image), by sign and distance, plus
//!               the store drugs whose targets sit in that set,
//!               written to a timestamped folder with a SHA-256
//!               manifest and reproduction script.
//!
//! Every non-JSON command ends with the one shared line,
//! `brakecheck::DISCLAIMER`, printed by the run wrapper below;
//! JSON responses carry the same string in their `disclaimer` field.

use std::collections::{BTreeSet, HashSet};
use std::path::{Path, PathBuf};
use std::process::ExitCode;

use brakecheck::check::{self, CheckOptions, CheckReport};
use brakecheck::ladder;
use brakecheck::omnipath::{self, EdgeFile};
use brakecheck::opentargets;
use brakecheck::queries;
use brakecheck::resolve::{self, Candidate, Kind, Tier, UniqueResolution};
use brakecheck::store::{self, format_value, rows_as_maps, value_to_json};
use brakecheck::warnings::{self, DrugWarning, WarningsMap};
use brakecheck::Result;
use clap::{Parser, Subcommand};
use relate::Database;

#[derive(Parser)]
#[command(name = "brakecheck", version, about = "BrakeCheck: what connects, and what fights back.")]
struct Cli {
    /// Relate directory store.
    #[arg(long, global = true, default_value = "store")]
    store: PathBuf,
    /// Signed edge file (the ladder reads it; load builds from it).
    #[arg(long, global = true, default_value = "data/edges.json")]
    edges: PathBuf,
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Download OmniPath + Open Targets into data files.
    Fetch {
        /// Directory the data files are written to.
        #[arg(long, default_value = "data")]
        out_dir: PathBuf,
    },
    /// Build the indexed store from the edge list and add the drug layer.
    Load {
        /// Filed Open Targets mechanisms file (defaults to the full 7,464-drug layer).
        #[arg(long, default_value = "data/opentargets_mechanisms_full.json")]
        mechanisms: PathBuf,
        /// Filed Open Targets diseases file (defaults to opentargets_diseases_full.json
        /// when loading *_full.json mechanisms, else opentargets_diseases.json).
        #[arg(long)]
        diseases: Option<PathBuf>,
    },
    /// Check a drug against a disease readout (Q1–Q3 + causal ladder + safety warnings).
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
        /// Defaults to the drug's Open Targets action sign in the store (falling back to -1).
        #[arg(long, value_parser = ["-1", "1"])]
        direction: Option<String>,
        /// Optional directed edge FROM:TO to delete in Rung 3 counterfactual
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
    /// Run one Cypher query against the store and print its rows.
    Query {
        #[arg(long)]
        cypher: String,
        /// Emit structured JSON output instead of human-readable rows.
        #[arg(long)]
        json: bool,
    },
    /// Look a drug, gene or disease name up in the store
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
    /// Find every gene that can reach a readout (the inverse problem).
    /// --readout may repeat; each readout gets its own folder.
    Influence {
        #[arg(long, default_value = "STAT6")]
        readout: Vec<String>,
        /// Longest path counted, in hops (the ladder's cap).
        #[arg(long, default_value_t = ladder::MAX_HOPS)]
        max_hops: usize,
        /// Directory the timestamped output folder is created in
        /// (default: the current directory).
        #[arg(long)]
        out: Option<PathBuf>,
        /// Skip the drug layer: gene routes only, no drug artifacts.
        #[arg(long)]
        no_drugs: bool,
        /// Restrict the whole run to genes expressed in this
        /// tissue (needs the tissue sidecar next to the edge file).
        #[arg(long)]
        tissue: Option<String>,
    },
}

/// The candidate set for name resolution: every Drug, Gene
/// and Disease in the store, enriched with the aliases
/// sidecar when one sits next to the edge file.
fn build_candidates(store_path: &Path, edges_path: &Path) -> Result<Vec<Candidate>> {
    let aliases = resolve::load_aliases(edges_path)?;
    let db = store::open_store_read_only(store_path)?;
    let mut conn = db.connect()?;
    resolve::candidates_from_store(&mut conn, aliases.as_ref())
}

/// Candidate set for `influence`, whose readout is a gene:
/// the store's candidates when the store opens, else the
/// edge file's gene symbols alone (influence can run
/// store-free in --no-drugs mode, and resolution must not
/// be what breaks that).
fn influence_candidates(store_path: &Path, edges_path: &Path) -> Result<Vec<Candidate>> {
    let aliases = resolve::load_aliases(edges_path)?;
    if let Ok(db) = store::open_store_read_only(store_path) {
        let mut conn = db.connect()?;
        if let Ok(cands) = resolve::candidates_from_store(&mut conn, aliases.as_ref()) {
            return Ok(cands);
        }
    }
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

/// Fast-path exact match check against the store before loading the
/// 35 MB aliases sidecar: if every requested canonical name already
/// exists verbatim in the store, skip parsing aliases completely.
fn fast_exact_check(
    store_path: &Path,
    drugs: &[String],
    genes: &[String],
) -> Result<bool> {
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

/// Resolve one user input against the expected kind, through
/// the shared resolver. Exact hits pass silently; a unique
/// non-exact hit prints its resolution line (unless `quiet`) and
/// proceeds; ambiguity or a miss is an error naming the candidates.
fn resolve_input(
    candidates: &[Candidate],
    input: &str,
    kind: Kind,
    quiet: bool,
) -> Result<String> {
    match resolve::resolve_unique(input, candidates, kind) {
        UniqueResolution::Exact(m) => Ok(m.name),
        UniqueResolution::Resolved(m) => {
            if !quiet {
                if let Some(alias) = &m.via_alias {
                    if m.tier != Tier::Prefix && m.tier != Tier::Fuzzy {
                        println!(
                            "resolved '{input}' to {} ({}, via alias: {alias})",
                            m.name,
                            kind.as_str()
                        );
                        return Ok(m.name);
                    }
                }
                println!("resolved '{input}' to {} ({})", m.name, kind.as_str());
            }
            Ok(m.name)
        }
        UniqueResolution::Ambiguous(matches) => Err(format!(
            "'{input}' is ambiguous for a {} — candidates:\n{}",
            kind.as_str(),
            format_matches(&matches)
        )
        .into()),
        UniqueResolution::NoMatch => {
            let all = resolve::resolve(input, candidates);
            if !all.is_empty() {
                let shown = &all[..all.len().min(10)];
                Err(format!(
                    "no {} matches '{input}'; the store's closest matches are another kind:\n{}",
                    kind.as_str(),
                    format_matches(shown)
                )
                .into())
            } else {
                let near = resolve::closest(input, candidates, 3);
                Err(format!(
                    "no {} matches '{input}'; closest in the store:\n{}",
                    kind.as_str(),
                    format_matches(&near)
                )
                .into())
            }
        }
    }
}

/// `find`: the thin CLI wrapper over resolve(). Strong hits
/// (exact / alias / prefix / substring) print and exit 0;
/// fuzzy-only or nothing prints the closest candidates under
/// a "no exact match; closest:" heading and exits non-zero.
fn cmd_find(
    store_path: &Path,
    edges_path: &Path,
    query: &str,
    kind_filter: Option<Kind>,
    as_json: bool,
) -> Result<()> {
    let candidates = build_candidates(store_path, edges_path)?;
    let pool: Vec<Candidate> = match kind_filter {
        Some(k) => candidates
            .into_iter()
            .filter(|c| c.kind == k)
            .collect(),
        None => candidates,
    };
    let matches = resolve::resolve(query, &pool);
    let strong: Vec<&resolve::Match> =
        matches.iter().filter(|m| m.tier != Tier::Fuzzy).collect();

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

fn cmd_fetch(out_dir: &Path) -> Result<()> {
    std::fs::create_dir_all(out_dir)?;

    let tsv = omnipath::download_tsv()?;
    let raw_path = out_dir.join("omnipath_raw.tsv");
    std::fs::write(&raw_path, &tsv)?;
    println!("omnipath raw TSV -> {} ({} bytes)", raw_path.display(), tsv.len());

    let edge_file = omnipath::ingest_tsv(&tsv)?;
    let edges_path = out_dir.join("edges.json");
    std::fs::write(&edges_path, edge_file.to_json()?)?;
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
    let diseases_path = out_dir.join("opentargets_diseases.json");
    std::fs::write(&diseases_path, serde_json::to_string_pretty(&diseases)?)?;
    let mechs_path = out_dir.join("opentargets_drug_mechanisms.json");
    std::fs::write(&mechs_path, serde_json::to_string_pretty(&mechs)?)?;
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
    let counts = store::add_drugs(&mut conn, &mechs, &diseases)?;
    println!("Drug {}", counts.drugs);
    println!("Disease {}", counts.diseases);
    println!("TARGETS {}", counts.targets);
    println!("USED_FOR {}", counts.used_for);
    println!(
        "bare Gene nodes created for out-of-network targets: {}",
        counts.bare_genes
    );
    println!(
        "store check: {} Gene nodes, {} edges total",
        counts.genes, counts.edges
    );
    Ok(())
}

fn parse_remove_edge(spec: &str) -> Result<(String, String)> {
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

/// Deduplicate symmetric feedback pairs `(a, b)` / `(b, a)` into clean
/// `"A <-> B"` labels while preserving first-seen order.
fn format_feedback_loops(loops: &[(String, String)]) -> String {
    let mut seen: BTreeSet<(String, String)> = BTreeSet::new();
    let mut labels: Vec<String> = Vec::new();
    for (a, b) in loops {
        let key = if a <= b {
            (a.clone(), b.clone())
        } else {
            (b.clone(), a.clone())
        };
        if seen.insert(key) {
            labels.push(format!("{a} <-> {b}"));
        }
    }
    labels.join(", ")
}

fn print_check_report(report: &CheckReport) {
    println!(
        "=== BrakeCheck demo: {} / readout {} ===\n",
        report.drug, report.readout
    );

    if let Some(badge) = WarningsMap::severity_badge(&report.warnings) {
        println!("SAFETY WARNING [{badge}] (Open Targets drug_warning sidecar):");
        for w in report.warnings.iter().take(5) {
            println!("    - {}", w.format_short());
        }
        if report.warnings.len() > 5 {
            println!("    - ... and {} more warning entries", report.warnings.len() - 5);
        }
        println!();
    }

    // Drug context from the store: target action(s) + approved disease indications.
    if !report.target_actions.is_empty() || !report.indications.is_empty() {
        let mut ctx_parts: Vec<String> = Vec::new();
        if let Some(ta) = report
            .target_actions
            .iter()
            .find(|a| a.target == report.ladder.target)
            .or_else(|| report.target_actions.first())
        {
            let act = ta.action.as_deref().unwrap_or("action not filed");
            ctx_parts.push(format!("target {} ({act})", ta.target));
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

    // --- Q1: the path ------------------------------------------------
    println!("Q1 THE PATH - how does the drug's target reach the readout?");
    println!("    {}", report.path.format());
    if report.path.is_direct() {
        println!("    (0 hops: drug directly targets the readout itself)\n");
    } else {
        let n = report.path.hop_count();
        let unit = if n == 1 { "hop" } else { "hops" };
        println!("    ({n} {unit}, paper on every hop)\n");
    }

    // --- Q2: the pushback --------------------------------------------
    println!("Q2 THE PUSHBACK - what fights this path?");
    println!(
        "    {} INHIBITS edges touch the path nodes; {} land directly on a path node:",
        report.brakes.len(),
        report.brakes_landing_on_path.len()
    );
    for b in report.brakes_landing_on_path.iter().take(10) {
        println!("    {} -INHIBITS[{}]-> {}", b.from_gene, b.paper, b.to_gene);
    }
    if report.feedback_loops.is_empty() {
        println!("    feedback loops between path nodes: none\n");
    } else {
        println!(
            "    feedback loops between path nodes: {}\n",
            format_feedback_loops(&report.feedback_loops)
        );
    }

    // --- Q3: the claim check ------------------------------------------
    println!("Q3 THE CLAIM CHECK - does the graph agree with a stated mechanism?");
    let hops = |o: Option<usize>| match o {
        Some(n) => n.to_string(),
        None => "None".to_string(),
    };
    if report.claims.is_empty() {
        println!(
            "    (direct {} route has no intermediate gene; pass --through <GENE> to test a mechanism claim)",
            if report.path.is_direct() { "0-hop" } else { "1-hop" }
        );
    } else {
        for c in &report.claims {
            let note = match c.written_back {
                Some(true) => "recorded in the graph",
                Some(false) => "already recorded in the graph",
                None => "not written back; --no-write",
            };
            println!(
                "    claim: '{}' -> {} ({note}; direct {} hops, through {} {} hops)",
                c.text,
                c.verdict,
                hops(c.direct_hops),
                c.through,
                hops(c.through_hops),
            );
        }
    }
    println!();

    // --- Ladder: rungs 2 and 3 ----------------------------------------
    let l = &report.ladder;
    let verb = if l.direction == -1 { "block" } else { "switch on" };
    println!("LADDER - what if we {verb} {}? (Pearl's rungs 2 and 3)", l.target);
    println!(
        "    Rung 2 (doing): {verb} {} -> {} goes {}",
        l.target,
        report.readout,
        l.rung2.prediction.to_uppercase()
    );
    for (sign, witness) in &l.rung2.witnesses {
        println!(
            "      via {} (sign {}1)",
            ladder::format_signed_witness(&l.target, witness),
            if *sign > 0 { "+" } else { "-" }
        );
    }
    if l.rung2_plus_one.prediction != l.rung2.prediction {
        println!(
            "    Look one hop further out and it turns {} -- a longer detour pushes the other way. The prediction holds only where the paths agree.",
            l.rung2_plus_one.prediction.to_uppercase()
        );
    } else {
        println!(
            "    One hop further out the call is still {}.",
            l.rung2_plus_one.prediction.to_uppercase()
        );
    }
    if let Some(c) = &l.rung3 {
        println!(
            "    Rung 3 (imagining): delete {} -> {} and the call is {}",
            c.removed_edge.0,
            c.removed_edge.1,
            c.verdict.to_uppercase()
        );
        if c.verdict == "unchanged" {
            for witness in c.after.witnesses.values() {
                println!(
                    "      a backup route carries it: {}",
                    ladder::format_signed_witness(&l.target, witness)
                );
            }
        }
    } else {
        println!("    Rung 3 (imagining): skipped (direct 0-hop target; pass --remove-edge FROM:TO to test a specific edge)");
    }
    println!("DEMO OK");
}

/// Current UTC time as YYYYMMDD-HHMMSS, from the system clock
/// (civil-date conversion after Howard Hinnant's algorithm; no
/// date crate needed for one stamp).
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

/// Source commit captured by build.rs at build time; None when
/// the build ran outside a git checkout.
const GIT_HASH: Option<&str> = option_env!("BRAKECHECK_GIT_HASH");

/// Identify which filed mechanisms file matches the opened store's
/// drug count so `reproduce.sh` pins the exact file that built it.
fn detect_drug_source(
    edges_path: &Path,
    store_drug_count: usize,
) -> Option<brakecheck::report::DrugSource> {
    let dir = edges_path.parent().unwrap_or(Path::new(""));
    let full_candidate = dir.join("opentargets_mechanisms_full.json");
    let demo_candidate = dir.join("opentargets_drug_mechanisms.json");

    // Full layer holds thousands of drugs; demo layer holds 7.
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

/// The inverse problem: who can reach the readout, and which
/// store drugs touch that set?
#[allow(clippy::too_many_arguments)]
fn cmd_influence(
    store_path: &Path,
    edges_path: &Path,
    readout: &str,
    max_hops: usize,
    out_dir: Option<&Path>,
    no_drugs: bool,
    tissue_name: Option<&str>,
) -> Result<()> {
    use brakecheck::manifest::{
        EdgesInput, Inputs, Manifest, RunInfo, StoreInput, TissueInput, ToolInfo, WarningsInput,
    };
    use brakecheck::report::{Provenance, TissueStamp};

    let command_line = std::env::args().collect::<Vec<_>>().join(" ");

    // Edges: read the bytes once. The manifest hashes exactly
    // these bytes, and the graph is parsed from them.
    let edges_bytes = std::fs::read(edges_path)?;
    let edges_sha256 = brakecheck::manifest::sha256_hex(&edges_bytes);
    let edge_file = EdgeFile::from_json(&String::from_utf8(edges_bytes)?)?;
    let full_adj = ladder::graph_from_file(&edge_file);

    // Tissue sidecar (optional) and the optional tissue filter.
    let sidecar = brakecheck::tissue::load_sidecar(edges_path)?;
    let tissue_map = sidecar.as_ref().map(|(_, _, m)| m);
    let mut tissue_filter: Option<String> = None;
    let adj = match tissue_name {
        Some(name) => {
            let Some((_, _, map)) = &sidecar else {
                return Err(format!(
                    "--tissue {name}: the tissue sidecar {} is not present, so the run cannot be filtered by tissue",
                    brakecheck::tissue::sidecar_path(edges_path).display()
                )
                .into());
            };
            let Some(canonical) = map.canonical_tissue(name) else {
                return Err(format!(
                    "--tissue {name}: no such tissue in the sidecar (it has: {})",
                    map.all_tissues().join(", ")
                )
                .into());
            };
            let keep = map.genes_in_tissue(&canonical);
            tissue_filter = Some(canonical);
            ladder::filter_genes(&full_adj, &|g: &str| keep.contains(g))
        }
        None => full_adj,
    };
    let pre = ladder::preimage(&adj, readout, max_hops);

    // Warnings sidecar: parsed for both manifest hashing and drug safety annotations.
    let warnings_loaded = warnings::load_warnings_map(edges_path)?;

    // Drug layer from the store (read-only), unless --no-drugs.
    let (drug_paths, actions, store_info, drug_warnings_by_name) = if no_drugs {
        (None, None, None, None)
    } else {
        let db = store::open_store_read_only(store_path)?;
        let mut conn = db.connect()?;
        let (drugs, diseases) = queries::drug_layer_counts(&mut conn)?;
        let actions = queries::all_drug_target_actions(&mut conn)?;
        let paths = brakecheck::report::build_drug_paths(&pre, &actions);
        let by_name = if let Some((_, _, wm)) = &warnings_loaded {
            let ids = queries::all_drug_ids(&mut conn)?;
            Some(wm.by_drug_name(&ids))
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

    let drug_source = store_info.and_then(|(drugs, _)| detect_drug_source(edges_path, drugs));

    let stamp = utc_stamp();
    let prov = Provenance {
        generated_stamp: stamp.clone(),
        tool: format!("{} {}", env!("CARGO_PKG_NAME"), env!("CARGO_PKG_VERSION")),
        edge_count: edge_file.counts.edges_after_dedup,
        gene_count: edge_file.counts.genes,
        drug_layer: store_info,
        tool_version: env!("CARGO_PKG_VERSION").to_string(),
        git_commit: GIT_HASH.map(str::to_string),
        edges_sha256: edges_sha256.clone(),
        drug_source,
        tissue: match (&sidecar, &tissue_filter) {
            (None, _) => TissueStamp::Absent,
            (Some((_, _, map)), filter) => TissueStamp::Present {
                genes: map.gene_count(),
                tissues: map.tissue_count(),
                filter: filter.clone(),
            },
        },
    };

    let base = out_dir.map(Path::to_path_buf).unwrap_or_else(|| PathBuf::from("."));
    let folder = base.join(format!("influence-{readout}-{stamp}"));
    let written = brakecheck::report::write_artifacts_with_warnings(
        &folder,
        &pre,
        drug_paths.as_deref(),
        max_hops,
        &prov,
        tissue_map,
        drug_warnings_by_name.as_ref(),
    )?;

    // The manifest goes in LAST, over the artifacts just written.
    let artifacts = brakecheck::manifest::hash_artifacts(&folder, &written)?;
    let manifest = Manifest {
        tool: ToolInfo {
            name: env!("CARGO_PKG_NAME").to_string(),
            version: env!("CARGO_PKG_VERSION").to_string(),
            git_commit: GIT_HASH.map(str::to_string),
        },
        run: RunInfo {
            timestamp: stamp.clone(),
            readout: readout.to_string(),
            max_hops,
            tissue: tissue_filter.clone(),
            no_drugs,
            command_line,
        },
        inputs: Inputs {
            edges: EdgesInput {
                path: edges_path.display().to_string(),
                sha256: edges_sha256,
                edges: edge_file.counts.edges_after_dedup,
                genes: edge_file.counts.genes,
            },
            store: store_info.map(|(drugs, diseases)| StoreInput {
                path: store_path.display().to_string(),
                drugs,
                diseases,
            }),
            mechanisms: None,
            tissue_sidecar: sidecar.as_ref().map(|(path, bytes, map)| TissueInput {
                path: path.display().to_string(),
                sha256: brakecheck::manifest::sha256_hex(bytes),
                genes: map.gene_count(),
                tissues: map.tissue_count(),
            }),
            warnings_sidecar: warnings_loaded.as_ref().map(|(path, bytes, wm)| WarningsInput {
                path: path.display().to_string(),
                sha256: brakecheck::manifest::sha256_hex(bytes),
                drugs_with_warnings: wm.drug_count(),
                warnings: wm.warning_count(),
            }),
        },
        artifacts,
    };
    brakecheck::manifest::write_manifest(&folder, &manifest)?;

    println!("=== BrakeCheck influence: who can reach {readout}? ===\n");
    println!(
        "INFLUENCE - the pre-image of {readout}: every gene with a signed path to {readout}, up to {max_hops} hops"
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
        let n_direct: BTreeSet<&str> = paths
            .iter()
            .filter(|p| p.target_distance == 0)
            .map(|p| p.drug.as_str())
            .collect();
        let n_pairs: BTreeSet<(&str, &str)> =
            paths.iter().map(|p| (p.drug.as_str(), p.target.as_str())).collect();
        println!(
            "    drugs touching the set: {} drugs ({} direct), {} drug targets, {} drug paths",
            n_drugs.len(),
            n_direct.len(),
            n_pairs.len(),
            paths.len()
        );
        if let Some(wmap) = &drug_warnings_by_name {
            let withdrawn = n_drugs
                .iter()
                .filter(|d| {
                    wmap.get(**d)
                        .is_some_and(|ws| ws.iter().any(DrugWarning::is_withdrawn))
                })
                .count();
            let blackbox = n_drugs
                .iter()
                .filter(|d| {
                    wmap.get(**d)
                        .is_some_and(|ws| ws.iter().any(DrugWarning::is_black_box))
                })
                .count();
            if withdrawn > 0 || blackbox > 0 {
                println!(
                    "    safety warnings among hitting drugs: {withdrawn} withdrawn, {blackbox} black-box warned (flagged in drugs.md)"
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
        println!(
            "    tissue filter: {name} (the pre-image holds only genes expressed in {name})"
        );
    } else if sidecar.is_none() {
        println!("    tissue data: no sidecar present next to the edge file");
    }
    println!(
        "    full report written to {} ({} + manifest.json)",
        folder.display(),
        written.join(", ")
    );
    Ok(())
}

/// Detect whether a Cypher query is likely read-only so we avoid
/// acquiring a write lock or touching WAL files on pure reads.
fn is_read_only_cypher(cypher: &str) -> bool {
    let upper = cypher.to_ascii_uppercase();
    let write_tokens = [
        "CREATE ", "CREATE(", "MERGE ", "MERGE(", "DELETE ", "DETACH ", "SET ", "REMOVE ",
        "DROP ", "LOAD ",
    ];
    !write_tokens.iter().any(|tok| upper.contains(tok))
}

fn cmd_query(store_path: &Path, cypher: &str, as_json: bool) -> Result<()> {
    let db: Database = if is_read_only_cypher(cypher) && store_path.exists() {
        store::open_store_read_only(store_path)?
    } else {
        store::open_store(store_path)?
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
            "disclaimer": brakecheck::DISCLAIMER,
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

/// The one shared closing line, printed as the last output of
/// every human-readable command.
fn print_disclaimer() {
    println!("\n{}", brakecheck::DISCLAIMER);
}

fn run() -> Result<()> {
    let cli = Cli::parse();
    let json_mode = matches!(
        &cli.command,
        Command::Check { json: true, .. }
            | Command::Find { json: true, .. }
            | Command::Query { json: true, .. }
    );

    let result = match &cli.command {
        Command::Fetch { out_dir } => cmd_fetch(out_dir),
        Command::Load { mechanisms, diseases } => {
            cmd_load(&cli.store, &cli.edges, mechanisms, diseases.as_deref())
        }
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

            // Fast-path exact match check avoids parsing 35 MB aliases JSON on canonical inputs.
            let (drugs, readouts, throughs, remove_resolved) =
                if fast_exact_check(&cli.store, drug, &all_genes)? {
                    (drug.clone(), readout.clone(), through.clone(), remove_parsed)
                } else {
                    let candidates = build_candidates(&cli.store, &cli.edges)?;
                    let mut drugs = Vec::new();
                    for d in drug {
                        drugs.push(resolve_input(&candidates, d, Kind::Drug, *json)?);
                    }
                    let mut readouts = Vec::new();
                    for r in readout {
                        readouts.push(resolve_input(&candidates, r, Kind::Gene, *json)?);
                    }
                    let mut throughs = Vec::new();
                    for t in through {
                        throughs.push(resolve_input(&candidates, t, Kind::Gene, *json)?);
                    }
                    let rem = match remove_parsed {
                        Some((f, t)) => Some((
                            resolve_input(&candidates, &f, Kind::Gene, *json)?,
                            resolve_input(&candidates, &t, Kind::Gene, *json)?,
                        )),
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

            // Open store, edge graph, and optional warnings map ONCE for all pairs!
            let db = if *no_write {
                store::open_store_read_only(&cli.store)?
            } else {
                store::open_store(&cli.store)?
            };
            let mut conn = db.connect()?;
            let adj = ladder::load_graph(&cli.edges)?;
            let warnings_map = warnings::load_warnings_map(&cli.edges)?.map(|(_, _, m)| m);

            if pairs.len() == 1 {
                let (d, r) = pairs[0];
                let opts = CheckOptions {
                    drug: d.clone(),
                    readout: r.clone(),
                    direction: direction_val,
                    through: throughs,
                    remove_edge: remove_resolved,
                    write_back: !no_write,
                };
                let report = check::run_check(&mut conn, &adj, warnings_map.as_ref(), &opts)?;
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
                        write_back: !no_write,
                    };
                    match check::run_check(&mut conn, &adj, warnings_map.as_ref(), &opts) {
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
        Command::Query { cypher, json } => cmd_query(&cli.store, cypher, *json),
        Command::Find { query, kind, json } => {
            let kind_filter = if kind == "any" {
                None
            } else {
                Some(Kind::parse(kind).expect("clap restricts --kind"))
            };
            cmd_find(&cli.store, &cli.edges, query, kind_filter, *json)
        }
        Command::Influence { readout, max_hops, out, no_drugs, tissue } => {
            let readouts = if fast_exact_check(&cli.store, &[], readout)? {
                readout.clone()
            } else {
                let candidates = influence_candidates(&cli.store, &cli.edges)?;
                let mut resolved: Vec<String> = Vec::new();
                for r in readout {
                    resolved.push(resolve_input(&candidates, r, Kind::Gene, false)?);
                }
                resolved
            };
            if readouts.len() == 1 {
                cmd_influence(
                    &cli.store,
                    &cli.edges,
                    &readouts[0],
                    *max_hops,
                    out.as_deref(),
                    *no_drugs,
                    tissue.as_deref(),
                )
            } else {
                let mut failures = 0usize;
                for r in &readouts {
                    if let Err(e) = cmd_influence(
                        &cli.store,
                        &cli.edges,
                        r,
                        *max_hops,
                        out.as_deref(),
                        *no_drugs,
                        tissue.as_deref(),
                    ) {
                        eprintln!("error: influence {r}: {e}");
                        failures += 1;
                    }
                }
                if failures > 0 {
                    Err(format!(
                        "{failures} of {} influence readouts failed",
                        readouts.len()
                    )
                    .into())
                } else {
                    Ok(())
                }
            }
        }
    };
    if result.is_ok() && !json_mode {
        print_disclaimer();
    }
    result
}

fn main() -> ExitCode {
    match run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("error: {e}");
            ExitCode::FAILURE
        }
    }
}
