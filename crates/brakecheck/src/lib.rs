//! # BrakeCheck
//!
//! **What connects, and what fights back.**
//!
//! BrakeCheck embeds [Relate](https://relatedb.ai) (Neo4j's embeddable
//! graph database, [github.com/relatedb/relate](https://github.com/relatedb/relate))
//! in-process over a literature-backed signed human gene-signaling
//! network (OmniPath) and drug/target/indication/safety/tissue layers
//! (Open Targets + GTEx).
//!
//! ## Modules
//!
//! - [`check`]       — high-level facade ([`check::run_check`]) combining Q1–Q3,
//!   prior graph-memory recall, qualitative sign propagation & edge-deletion
//!   sensitivity, approved indications, and qualified FDA safety warnings into a
//!   JSON-serializable [`check::CheckReport`].
//! - [`store`]       — build, index (uniqueness constraints, range indexes, and
//!   fulltext search), and open the persistent Relate directory store with
//!   Open Targets drug, warning, tissue, and alias layers.
//! - [`queries`]     — Cypher graph traversals: Q1 shortest signed path,
//!   Q2 inbound/outbound inhibitory pushback & bounded short feedback loops,
//!   Q3 mechanism claim verification with transactional write-back to `(:Claim)`
//!   and evidence `(:Paper)` nodes plus graph-memory recall (`recall_claims`),
//!   and Relate-backed warnings/tissue/stats queries.
//! - [`ladder`]      — qualitative sign propagation, edge-deletion sensitivity,
//!   and the inverse pre-image (`preimage`), loaded directly from Relate via
//!   [`ladder::load_graph_from_store`].
//! - [`resolve`]     — deterministic multi-tier name resolver (exact, exact
//!   alias, prefix, substring, fuzzy Levenshtein) plus Relate fulltext search
//!   (`fulltext_query`) that never silently swaps a missing drug or gene.
//! - [`warnings`]    — FDA Black Box Warnings and regionally qualified market
//!   withdrawal lookup from Open Targets `drug_warning`.
//! - [`tissue`]      — GTEx bulk RNA-seq tissue expression (including
//!   subunit-intersection expression for OmniPath protein complexes).
//! - [`report`]      — ranked `influence` candidate summaries (`summarize_influence`)
//!   and artifact writers (`report.md`, `drugs.md`, TSVs, inline-SVG HTML
//!   pictures, Graphviz DOT, `summary.txt`, `reproduce.sh`).
//! - [`manifest`]    — SHA-256 run provenance manifest (`manifest.json`).
//! - [`omnipath`]    — OmniPath TSV downloader, strict sign/PMID filter
//!   (rejecting bogus/glued PMIDs), and dedup.
//! - [`opentargets`] — Open Targets Platform GraphQL client and file loaders.
//!
//! ## Quick library integration example
//!
//! ```no_run
//! use std::path::Path;
//! use brakecheck::{check, ladder, store};
//!
//! # fn main() -> brakecheck::Result<()> {
//! let db = store::open_store_read_only(Path::new("store"))?;
//! let mut conn = db.connect()?;
//! let (adj, _weights) = ladder::load_graph_from_store(&mut conn)?;
//!
//! let mut opts = check::CheckOptions::new("DUPILUMAB", "STAT6");
//! opts.write_back = false;
//! let report = check::run_check(&mut conn, &adj, None, &opts)?;
//! if let Some(path) = report.path { println!("Path: {}", path.format()); }
//! if let Some(l) = &report.ladder {
//!     if let Some(r2) = &l.rung2 {
//!         println!("Sign propagation: {}", r2.prediction);
//!     }
//! }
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
mod conduit;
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

/// The one disclaimer line for the whole tool. Prediction-emitting
/// commands (`check`, `influence`, `claims`) print it as their closing
/// line, JSON payloads carry it in `disclaimer`, and generated report
/// files (`report.md`, `drugs.md`, `summary.txt`) carry it as a footer,
/// always from this constant so the wording exists once in the codebase.
pub const DISCLAIMER: &str = "These are predictions from the published graph, not clinical claims.";

/// Error type for the whole library: a boxed std error, so the Relate
/// engine error, JSON errors and HTTP errors all flow through one
/// `?`-friendly channel.
pub type BoxError = Box<dyn std::error::Error + Send + Sync>;
pub type Result<T> = std::result::Result<T, BoxError>;

/// An HTTP agent with a 120-second global timeout that honours
/// standard proxy environment variables.
pub(crate) fn http_agent() -> ureq::Agent {
    let mut config =
        ureq::Agent::config_builder().timeout_global(Some(std::time::Duration::from_secs(120)));
    if let Some(proxy) = ureq::Proxy::try_from_env() {
        config = config.proxy(Some(proxy));
    }
    ureq::Agent::new_with_config(config.build())
}
