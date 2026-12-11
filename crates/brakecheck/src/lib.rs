//! # BrakeCheck
//!
//! **What connects, and what fights back.**
//!
//! BrakeCheck embeds [Relate](https://neo4j.com/) (Neo4j's embeddable
//! graph database) in-process over a literature-backed signed human
//! gene-signaling network (OmniPath) and drug/target/indication/safety
//! layers (Open Targets).
//!
//! ## Modules
//!
//! - [`check`]       — high-level facade ([`check::run_check`]) combining Q1–Q3,
//!   Pearl's ladder, approved indications, and FDA safety warnings into a
//!   JSON-serializable [`check::CheckReport`].
//! - [`store`]       — build, index, and open the persistent Relate directory
//!   store and attach the Open Targets drug layer.
//! - [`queries`]     — Cypher graph traversals: Q1 shortest signed path,
//!   Q2 inhibitory pushback & feedback loops, Q3 claim verification with
//!   transactional write-back to `(:Claim)` and evidence `(:Paper)` nodes.
//! - [`ladder`]      — Pearl's rungs 2 (intervention) and 3 (edge-deletion
//!   counterfactual), plus the inverse pre-image (`preimage`).
//! - [`resolve`]     — deterministic multi-tier name resolver (exact, alias,
//!   prefix, substring, fuzzy Levenshtein) with cross-entity collision filtering.
//! - [`warnings`]    — FDA Black Box Warnings and market-withdrawal lookup from
//!   Open Targets `drug_warning`.
//! - [`tissue`]      — GTEx bulk RNA-seq tissue expression sidecar (including
//!   subunit-intersection expression for OmniPath protein complexes).
//! - [`report`]      — influence folder artifact writers (`report.md`, `drugs.md`,
//!   TSVs, inline-SVG HTML pictures, Graphviz DOT, `summary.txt`, `reproduce.sh`).
//! - [`manifest`]    — SHA-256 run provenance manifest (`manifest.json`).
//! - [`omnipath`]    — OmniPath TSV downloader, strict sign/PMID filter, and dedup.
//! - [`opentargets`] — Open Targets Platform GraphQL client and file loaders.
//!
//! ## Quick library integration example
//!
//! ```no_run
//! use std::path::Path;
//! use brakecheck::{check, ladder, store, warnings};
//!
//! # fn main() -> brakecheck::Result<()> {
//! let db = store::open_store_read_only(Path::new("store"))?;
//! let mut conn = db.connect()?;
//! let adj = ladder::load_graph(Path::new("data/edges.json"))?;
//! let warn_map = warnings::load_warnings_map(Path::new("data/edges.json"))?
//!     .map(|(_, _, m)| m);
//!
//! let mut opts = check::CheckOptions::new("DUPILUMAB", "STAT6");
//! opts.write_back = false;
//! let report = check::run_check(&mut conn, &adj, warn_map.as_ref(), &opts)?;
//! println!("Path: {}", report.path.format());
//! println!("Rung 2: {}", report.ladder.rung2.prediction);
//! println!("{}", report.disclaimer);
//! # Ok(())
//! # }
//! ```
//!
//! ## Sign-algebra quick example (in-memory, no store needed)
//!
//! ```
//! use std::collections::HashMap;
//! use brakecheck::ladder::{self, Adj};
//!
//! let mut adj: Adj = HashMap::new();
//! adj.insert("IL4R".into(), vec![("JAK2".into(), 1, "PMID:8609418".into())]);
//! adj.insert("JAK2".into(), vec![("STAT6".into(), 1, "PMID:10776786".into())]);
//!
//! // Blocking IL4R (-1) predicts STAT6 goes down (-1).
//! let pred = ladder::rung2_predict(&adj, "IL4R", -1, "STAT6", 3);
//! assert_eq!(pred.prediction, "down");
//!
//! // Deleting JAK2 -> STAT6 makes the path vanish.
//! let cf = ladder::rung3_counterfactual(&adj, "IL4R", -1, "STAT6", ("JAK2", "STAT6"), 3);
//! assert_eq!(cf.verdict, "path vanishes");
//! ```
//!
//! All data comes strictly from public sources documented in `INGEST.md`.

pub mod check;
pub mod ladder;
pub mod manifest;
pub mod omnipath;
pub mod opentargets;
pub mod queries;
pub mod report;
pub mod resolve;
pub mod store;
pub mod tissue;
pub mod warnings;

/// The one disclaimer line for the whole tool. Every command
/// prints it as its last output line (the CLI's run wrapper does
/// this), and the generated report files (`report.md`, `drugs.md`,
/// `summary.txt`) carry it as a footer, always from this constant
/// so the wording exists exactly once in the codebase.
pub const DISCLAIMER: &str =
    "These are predictions from the published graph, not clinical claims.";

/// Error type for the whole library: a boxed std error, so the Relate
/// engine error, JSON errors and HTTP errors all flow through one
/// `?`-friendly channel.
pub type BoxError = Box<dyn std::error::Error + Send + Sync>;
pub type Result<T> = std::result::Result<T, BoxError>;

/// An HTTP agent that honours standard proxy environment variables.
pub(crate) fn http_agent() -> ureq::Agent {
    let mut config = ureq::Agent::config_builder();
    if let Some(proxy) = ureq::Proxy::try_from_env() {
        config = config.proxy(Some(proxy));
    }
    ureq::Agent::new_with_config(config.build())
}
