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
//!   query  — free-form mode: run one Cypher query and print its rows.
//!
//! These are predictions from the published graph, not clinical claims.

use std::path::{Path, PathBuf};
use std::process::ExitCode;

use brakecheck::ladder;
use brakecheck::omnipath::{self, EdgeFile};
use brakecheck::opentargets;
use brakecheck::queries::{self, Verdict};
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
    #[arg(long, global = true, default_value = "../data/edges.json")]
    edges: PathBuf,
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Download OmniPath + Open Targets into data files.
    Fetch {
        /// Directory the data files are written to.
        #[arg(long, default_value = "../data")]
        out_dir: PathBuf,
    },
    /// Build the store from the edge list and add the drug layer.
    Load {
        /// Filed Open Targets mechanisms file.
        #[arg(long, default_value = "../data/opentargets_drug_mechanisms.json")]
        mechanisms: PathBuf,
    },
    /// Run the scripted demo for one drug / readout pair.
    Check {
        #[arg(long, default_value = "DUPILUMAB")]
        drug: String,
        #[arg(long, default_value = "STAT6")]
        readout: String,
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
}

fn ensure(cond: bool, msg: String) -> Result<()> {
    if cond {
        Ok(())
    } else {
        Err(msg.into())
    }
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

fn cmd_load(store_path: &Path, edges_path: &Path, mechanisms_path: &Path) -> Result<()> {
    let edge_file = EdgeFile::load(edges_path)?;
    let counts = store::load_store(store_path, &edge_file)?;
    println!("genes loaded: {}", counts.genes);
    println!("edges loaded: {}", counts.edges);

    let mechs = opentargets::load_mechanisms(mechanisms_path)?;
    let db = store::open_store(store_path)?;
    let mut conn = db.connect()?;
    let counts = store::add_drugs(&mut conn, &mechs)?;
    println!("Drug {}", counts.drugs);
    println!("Disease {}", counts.diseases);
    println!("TARGETS {}", counts.targets);
    println!("USED_FOR {}", counts.used_for);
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
            "    Honest caveat: look one hop further out and it turns {} -- a longer detour pushes the other way. The prediction holds only where the paths agree.",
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
    println!("\nThese are predictions from the published graph, not clinical claims.\n");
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

fn run() -> Result<()> {
    let cli = Cli::parse();
    match &cli.command {
        Command::Fetch { out_dir } => cmd_fetch(out_dir),
        Command::Load { mechanisms } => cmd_load(&cli.store, &cli.edges, mechanisms),
        Command::Check { drug, readout, direction, no_write } => cmd_check(
            &cli.store,
            &cli.edges,
            drug,
            readout,
            direction.parse::<i8>().unwrap(),
            !no_write,
        ),
        Command::Query { cypher } => cmd_query(&cli.store, cypher),
    }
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
