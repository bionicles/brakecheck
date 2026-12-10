//! BrakeCheck command line (Rust port of demo.py + the loader scripts).
//!
//! Subcommands:
//!   fetch  — download the public sources (OmniPath TSV per the
//!            INGEST.md recipe, Open Targets drug links) and file
//!            them as data files.
//!   load   — build the Relate directory store from the filed edge
//!            list, then add the drug layer.
//!   check  — the scripted demo (Q1–Q3 + ladder) for one drug /
//!            readout pair, with the Python demo's assertions.
//!            --drug and --readout repeat: every pair runs.
//!   find   — look a name up: the thin CLI wrapper over the
//!            shared resolver (brakecheck::resolve), which every
//!            other command also calls when an input misses, so
//!            trade names, previous symbols and typos resolve
//!            the same way everywhere.
//!   query  — free-form mode: run one Cypher query and print its rows.
//!   influence — the inverse problem: every gene that can reach a
//!            readout (its pre-image), by sign and distance, plus
//!            the store drugs whose targets are in that set. The
//!            full result goes to a timestamped folder (report.md,
//!            drugs.md, summary.txt, the TSVs, the pictures, and a
//!            manifest.json written last); the terminal prints
//!            counts and the folder path.
//!
//! Every command ends with the one shared line,
//! brakecheck::DISCLAIMER, printed by the run wrapper below.

use std::path::{Path, PathBuf};
use std::process::ExitCode;

use brakecheck::ladder;
use brakecheck::omnipath::{self, EdgeFile};
use brakecheck::opentargets;
use brakecheck::queries::{self, Verdict};
use brakecheck::resolve::{self, Candidate, Kind, Tier, UniqueResolution};
use brakecheck::store::{self, format_value, rows_as_maps};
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
    /// Build the store from the edge list and add the drug layer.
    Load {
        /// Filed Open Targets mechanisms file.
        #[arg(long, default_value = "data/opentargets_drug_mechanisms.json")]
        mechanisms: PathBuf,
        /// Filed Open Targets diseases file (default: the
        /// opentargets_diseases.json sibling of the mechanisms file).
        #[arg(long)]
        diseases: Option<PathBuf>,
    },
    /// Run the scripted demo for one drug / readout pair.
    /// --drug and --readout may repeat; every drug x readout
    /// pair runs, each with the full demo behavior.
    Check {
        #[arg(long, default_value = "DUPILUMAB")]
        drug: Vec<String>,
        #[arg(long, default_value = "STAT6")]
        readout: Vec<String>,
        /// -1: the drug blocks its target (default); 1: it switches it on.
        #[arg(long, default_value = "-1", value_parser = ["-1", "1"])]
        direction: String,
        /// Print the claim verdicts without writing them back.
        #[arg(long)]
        no_write: bool,
    },
    /// Run one Cypher query against the store and print its rows.
    Query {
        #[arg(long)]
        cypher: String,
    },
    /// Look a drug, gene or disease name up in the store
    /// (synonyms, trade names, previous symbols, near-spellings).
    Find {
        /// The name (or fragment, or near-spelling) to look up.
        query: String,
        /// Restrict to one kind of node.
        #[arg(long, default_value = "any", value_parser = ["any", "drug", "gene", "disease"])]
        kind: String,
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

fn ensure(cond: bool, msg: String) -> Result<()> {
    if cond {
        Ok(())
    } else {
        Err(msg.into())
    }
}

/// The candidate set for name resolution: every Drug, Gene
/// and Disease in the store, enriched with the aliases
/// sidecar when one sits next to the edge file.
fn build_candidates(store_path: &Path, edges_path: &Path) -> Result<Vec<Candidate>> {
    let aliases = resolve::load_aliases(edges_path)?;
    let db = store::open_store(store_path)?;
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
    let mut symbols: Vec<String> = Vec::new();
    for e in &edge_file.edges {
        for s in [&e.source, &e.target] {
            if !symbols.contains(s) {
                symbols.push(s.clone());
            }
        }
    }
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
/// the shared resolver. Exact hits pass silently (the demo's
/// output is unchanged); a unique non-exact hit prints its
/// resolution line and proceeds; ambiguity or a miss is an
/// error that names the candidates and runs nothing.
fn resolve_input(candidates: &[Candidate], input: &str, kind: Kind) -> Result<String> {
    match resolve::resolve_unique(input, candidates, kind) {
        UniqueResolution::Exact(m) => Ok(m.name),
        UniqueResolution::Resolved(m) => {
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
) -> Result<()> {
    let candidates = build_candidates(store_path, edges_path)?;
    let pool: Vec<Candidate> = match kind_filter {
        Some(k) => candidates
            .into_iter()
            .filter(|c| c.kind == k)
            .collect(),
        None => candidates,
    };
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
    let matches = resolve::resolve(query, &pool);
    let strong: Vec<&resolve::Match> =
        matches.iter().filter(|m| m.tier != Tier::Fuzzy).collect();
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
        .unwrap_or_else(|| mechanisms_path.with_file_name("opentargets_diseases.json"));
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

/// The scripted demo, mirroring demo.py's run_demo print for print,
/// with the same assertions (a failed assertion exits non-zero).
fn cmd_check(
    store_path: &Path,
    edges_path: &Path,
    drug: &str,
    readout: &str,
    direction: i8,
    write_back: bool,
) -> Result<()> {
    let db = store::open_store(store_path)?;
    let mut conn = db.connect()?;
    let adj = ladder::load_graph(edges_path)?;

    println!("=== BrakeCheck demo: {drug} / readout {readout} ===\n");

    // --- Q1: the path ------------------------------------------------
    println!("Q1 THE PATH - how does the drug's target reach the readout?");
    let p = queries::q1_path(&mut conn, drug, readout)?
        .ok_or("no path found from drug target to readout")?;
    println!("    {}", p.format());
    ensure(
        p.papers.iter().all(|paper| !paper.is_empty()),
        "a hop has no paper".to_string(),
    )?;
    println!("    ({} hops, paper on every hop)\n", p.hop_count());

    // --- Q2: the pushback --------------------------------------------
    println!("Q2 THE PUSHBACK - what fights this path?");
    let (brakes, loops) = queries::q2_pushback(&mut conn, &p.hops)?;
    let into: Vec<_> = brakes
        .iter()
        .filter(|b| p.hops.contains(&b.to_gene))
        .collect();
    println!(
        "    {} INHIBITS edges touch the path nodes; {} land directly on a path node:",
        brakes.len(),
        into.len()
    );
    for b in into.iter().take(10) {
        println!("    {} -INHIBITS[{}]-> {}", b.from_gene, b.paper, b.to_gene);
    }
    if loops.is_empty() {
        println!("    feedback loops between path nodes: none\n");
    } else {
        println!("    feedback loops between path nodes: {loops:?}\n");
    }

    // --- Q3: the claim check ------------------------------------------
    println!("Q3 THE CLAIM CHECK - does the graph agree with a stated mechanism?");
    let on_path = p.hops[1].clone(); // a gene on the printed path: must be supported
    let (verdict, detail) = queries::q3_claim_check(&mut conn, drug, readout, &on_path)?;
    ensure(
        verdict == Verdict::Supported,
        format!("on-path claim through {on_path} gave {verdict}, expected supported"),
    )?;
    print_claim(
        &mut conn, drug, readout, &on_path, verdict,
        detail.direct_hops, detail.through_hops, write_back,
    )?;

    // A gene with only a long detour through it: must be contradicted.
    // GATA3 is the filed counterexample for the demo pair (7 hops via
    // GATA3 against a 2-hop direct route); for other pairs the check
    // is skipped, as in demo.py.
    if (drug, readout) == ("DUPILUMAB", "STAT6") {
        let off_path = "GATA3";
        let (verdict2, detail2) = queries::q3_claim_check(&mut conn, drug, readout, off_path)?;
        ensure(
            verdict2 == Verdict::Contradicted,
            format!("off-path claim through {off_path} gave {verdict2}, expected contradicted"),
        )?;
        print_claim(
            &mut conn, drug, readout, off_path, verdict2,
            detail2.direct_hops, detail2.through_hops, write_back,
        )?;
    }
    println!();

    // --- Ladder: rungs 2 and 3 ----------------------------------------
    let targets = queries::drug_targets(&mut conn, drug)?;
    ensure(!targets.is_empty(), format!("drug {drug} has no TARGETS edge in the store"))?;
    let target = targets[0].clone();
    let horizon = detail.direct_hops.unwrap() + queries::SLACK; // near-shortest, same rule as Q3
    let verb = if direction == -1 { "block" } else { "switch on" };
    println!("LADDER - what if we {verb} {target}? (Pearl's rungs 2 and 3)");
    let r = ladder::rung2_predict(&adj, &target, direction, readout, horizon);
    println!(
        "    Rung 2 (doing): {verb} {target} -> {readout} goes {}",
        r.prediction.to_uppercase()
    );
    for (sign, witness) in &r.witnesses {
        println!(
            "      via {} (sign {}1)",
            ladder::format_witness(&target, witness),
            if *sign > 0 { "+" } else { "-" }
        );
    }
    let r_far = ladder::rung2_predict(&adj, &target, direction, readout, horizon + 1);
    if r_far.prediction != r.prediction {
        println!(
            "    Look one hop further out and it turns {} -- a longer detour pushes the other way. The prediction holds only where the paths agree.",
            r_far.prediction.to_uppercase()
        );
    } else {
        println!(
            "    One hop further out the call is still {}.",
            r_far.prediction.to_uppercase()
        );
    }
    let last_hop = (
        p.hops[p.hops.len() - 2].clone(),
        p.hops[p.hops.len() - 1].clone(),
    );
    let c = ladder::rung3_counterfactual(
        &adj, &target, direction, readout,
        (&last_hop.0, &last_hop.1), horizon,
    );
    println!(
        "    Rung 3 (imagining): delete {} -> {} and the call is {}",
        last_hop.0,
        last_hop.1,
        c.verdict.to_uppercase()
    );
    if c.verdict == "unchanged" {
        for witness in c.after.witnesses.values() {
            println!(
                "      a backup route carries it: {}",
                ladder::format_witness(&target, witness)
            );
        }
    }
    println!("DEMO OK");
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn print_claim(
    conn: &mut relate::Connection,
    drug: &str,
    readout: &str,
    through: &str,
    verdict: Verdict,
    direct_hops: Option<usize>,
    through_hops: Option<usize>,
    write_back: bool,
) -> Result<()> {
    let hops = |o: Option<usize>| match o {
        Some(n) => n.to_string(),
        None => "None".to_string(),
    };
    if write_back {
        let (text, _recorded, created) =
            queries::record_claim(conn, drug, readout, through, verdict)?;
        let note = if created { "recorded in the graph" } else { "already recorded in the graph" };
        println!(
            "    claim: '{text}' -> {verdict} ({note}; direct {} hops, through {through} {} hops)",
            hops(direct_hops),
            hops(through_hops)
        );
    } else {
        println!(
            "    claim: '{drug} works through {through} to reach {readout}' -> {verdict} (not written back; --no-write; direct {} hops, through {through} {} hops)",
            hops(direct_hops),
            hops(through_hops)
        );
    }
    Ok(())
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
/// the build ran outside a git checkout (the manifest then
/// records null, per its degrade rule).
const GIT_HASH: Option<&str> = option_env!("BRAKECHECK_GIT_HASH");

/// The inverse problem: who can reach the readout, and which
/// store drugs touch that set? The traversal runs on the edge
/// file (ladder::preimage), the drug layer comes from the store,
/// the same split as `check`. The complete result is written to
/// a timestamped folder (report::write_artifacts, then the
/// manifest last); the terminal gets the short summary: counts
/// and the folder path.
///
/// `--tissue NAME` restricts the whole run to genes expressed
/// in that tissue (the sidecar next to the edge file decides
/// membership); `--no-drugs` skips the drug layer entirely.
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

    // Warnings sidecar: read when present so the manifest can
    // hash and count what was on disk for this run.
    let warnings = brakecheck::tissue::load_warnings(edges_path)?;

    // Drug layer from the store, unless --no-drugs.
    let (drug_paths, actions, store_info) = if no_drugs {
        (None, None, None)
    } else {
        let db = store::open_store(store_path)?;
        let mut conn = db.connect()?;
        let (drugs, diseases) = queries::drug_layer_counts(&mut conn)?;
        let actions = queries::all_drug_target_actions(&mut conn)?;
        let paths = brakecheck::report::build_drug_paths(&pre, &actions);
        (
            Some(paths),
            Some(actions),
            Some((drugs as usize, diseases as usize)),
        )
    };

    // Identify the drug layer's source for the reproduce.sh
    // pins: the store does not record what built it, so the
    // best available identifier is the filed mechanisms file
    // beside the edge file, hashed as it stands at run time.
    // (load's default in the repo layout is exactly this file,
    // so it is also the file a reproduction would rebuild from.)
    let drug_source = if store_info.is_some() {
        let dir = edges_path.parent().unwrap_or(Path::new(""));
        let candidate = dir.join("opentargets_drug_mechanisms.json");
        std::fs::read(&candidate).ok().map(|bytes| {
            brakecheck::report::DrugSource::MechanismsFile {
                sha256: brakecheck::manifest::sha256_hex(&bytes),
            }
        })
    } else {
        None
    };

    // One set of measured values, two renderings: the human
    // provenance stamp (Provenance) and the machine manifest.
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
    let written = brakecheck::report::write_artifacts(
        &folder,
        &pre,
        drug_paths.as_deref(),
        max_hops,
        &prov,
        tissue_map,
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
            // The influence run reads its drug layer from the
            // store, not from the mechanisms file, so there is
            // no mechanisms input to hash for this run.
            mechanisms: None,
            tissue_sidecar: sidecar.as_ref().map(|(path, bytes, map)| TissueInput {
                path: path.display().to_string(),
                sha256: brakecheck::manifest::sha256_hex(bytes),
                genes: map.gene_count(),
                tissues: map.tissue_count(),
            }),
            warnings_sidecar: warnings.as_ref().map(|w| WarningsInput {
                path: w.path.display().to_string(),
                sha256: brakecheck::manifest::sha256_hex(&w.bytes),
                drugs_with_warnings: w.drugs_with_warnings,
                warnings: w.warnings,
            }),
        },
        artifacts,
    };
    brakecheck::manifest::write_manifest(&folder, &manifest)?;

    println!("=== BrakeCheck influence: who can reach {readout}? ===\n");
    println!(
        "INFLUENCE - the pre-image of {readout}: every gene with a signed path to {readout}, up to {max_hops} hops"
    );

    // Counts per distance; a gene's sign class is its class over
    // all distances up to the cap, grouped by its shortest distance.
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
        let n_drugs: std::collections::BTreeSet<&str> =
            paths.iter().map(|p| p.drug.as_str()).collect();
        let n_direct: std::collections::BTreeSet<&str> = paths
            .iter()
            .filter(|p| p.target_distance == 0)
            .map(|p| p.drug.as_str())
            .collect();
        let n_pairs: std::collections::BTreeSet<(&str, &str)> =
            paths.iter().map(|p| (p.drug.as_str(), p.target.as_str())).collect();
        println!(
            "    drugs touching the set: {} drugs ({} direct), {} drug targets, {} drug paths",
            n_drugs.len(),
            n_direct.len(),
            n_pairs.len(),
            paths.len()
        );
        let drugs_seen: std::collections::BTreeSet<&str> =
            actions.iter().map(|a| a.drug.as_str()).collect();
        let missing: Vec<&&str> = drugs_seen.iter().filter(|d| !n_drugs.contains(**d)).collect();
        if !missing.is_empty() {
            println!(
                "    drugs whose targets do not reach {readout} within {max_hops} hops: {}",
                missing.iter().map(|s| **s).collect::<Vec<_>>().join(", ")
            );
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

fn cmd_query(store_path: &Path, cypher: &str) -> Result<()> {
    let db: Database = store::open_store(store_path)?;
    let mut conn = db.connect()?;
    let res = conn.query(cypher)?;
    let cols = res.header.columns.clone();
    let rows = rows_as_maps(&res);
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
/// every command. The text lives once, in brakecheck::DISCLAIMER.
fn print_disclaimer() {
    println!("\n{}", brakecheck::DISCLAIMER);
}

fn run() -> Result<()> {
    let cli = Cli::parse();
    let result = match &cli.command {
        Command::Fetch { out_dir } => cmd_fetch(out_dir),
        Command::Load { mechanisms, diseases } => {
            cmd_load(&cli.store, &cli.edges, mechanisms, diseases.as_deref())
        }
        Command::Check { drug, readout, direction, no_write } => {
            // Every input resolves through the shared resolver
            // first; all pairs are resolved before any pair runs,
            // so an ambiguous input runs nothing.
            let candidates = build_candidates(&cli.store, &cli.edges)?;
            let mut drugs: Vec<String> = Vec::new();
            for d in drug {
                drugs.push(resolve_input(&candidates, d, Kind::Drug)?);
            }
            let mut readouts: Vec<String> = Vec::new();
            for r in readout {
                readouts.push(resolve_input(&candidates, r, Kind::Gene)?);
            }
            let direction: i8 = direction.parse().unwrap();
            let pairs: Vec<(&String, &String)> = drugs
                .iter()
                .flat_map(|d| readouts.iter().map(move |r| (d, r)))
                .collect();
            if pairs.len() == 1 {
                let (d, r) = pairs[0];
                cmd_check(&cli.store, &cli.edges, d, r, direction, !no_write)
            } else {
                let mut failures = 0usize;
                for (d, r) in &pairs {
                    if let Err(e) =
                        cmd_check(&cli.store, &cli.edges, d, r, direction, !no_write)
                    {
                        eprintln!("error: check {d} / {r}: {e}");
                        failures += 1;
                    }
                }
                if failures > 0 {
                    Err(format!("{failures} of {} check pairs failed", pairs.len()).into())
                } else {
                    Ok(())
                }
            }
        }
        Command::Query { cypher } => cmd_query(&cli.store, cypher),
        Command::Find { query, kind } => {
            let kind_filter = if kind == "any" {
                None
            } else {
                Some(Kind::parse(kind).expect("clap restricts --kind"))
            };
            cmd_find(&cli.store, &cli.edges, query, kind_filter)
        }
        Command::Influence { readout, max_hops, out, no_drugs, tissue } => {
            let candidates = influence_candidates(&cli.store, &cli.edges)?;
            let mut readouts: Vec<String> = Vec::new();
            for r in readout {
                readouts.push(resolve_input(&candidates, r, Kind::Gene)?);
            }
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
    if result.is_ok() {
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
