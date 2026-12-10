//! BrakeCheck library (Rust port of the Python prototype in
//! `~/workspace/relate-hackathon/`).
//!
//! A signed gene-relationship network loaded into Relate (Neo4j's
//! embeddable graph database), three questions answered by Cypher
//! traversal, and a causation ladder on top. Modules mirror the
//! Python split one to one:
//!
//! - `omnipath`    <- ingest.py      (OmniPath TSV -> deduped edge list)
//! - `opentargets` <- drug_links.py  (Open Targets drug/disease pull)
//! - `store`       <- load_store.py + add_drugs.py (edge list -> store)
//! - `queries`     <- queries.py     (Q1 path, Q2 pushback, Q3 claim check)
//! - `ladder`      <- ladder.py      (Pearl rungs 2 and 3 over the edge file,
//!   plus the inverse problem: a readout's pre-image, used by the
//!   `influence` command)
//!
//! Data comes only from the public sources named in INGEST.md.

pub mod ladder;
pub mod manifest;
pub mod omnipath;
pub mod opentargets;
pub mod queries;
pub mod report;
pub mod resolve;
pub mod store;
pub mod tissue;

/// The one disclaimer line for the whole tool. Every command
/// prints it as its last output line (the CLI's run wrapper does
/// this), and the generated report files (report.md, drugs.md,
/// summary.txt) carry it as a footer, always from this constant
/// so the wording exists exactly once in the codebase. The text
/// is the sentence the demo has always printed, verbatim.
pub const DISCLAIMER: &str =
    "These are predictions from the published graph, not clinical claims.";

/// Error type for the whole library: a boxed std error, so the Relate
/// engine error, JSON errors and HTTP errors all flow through one
/// `?`-friendly channel.
pub type BoxError = Box<dyn std::error::Error + Send + Sync>;
pub type Result<T> = std::result::Result<T, BoxError>;

/// An HTTP agent that honours the standard proxy environment variables
/// (the sandbox routes egress through a proxy; a bare agent would not
/// find the public sources from here).
pub(crate) fn http_agent() -> ureq::Agent {
    let mut config = ureq::Agent::config_builder();
    if let Some(proxy) = ureq::Proxy::try_from_env() {
        config = config.proxy(Some(proxy));
    }
    ureq::Agent::new_with_config(config.build())
}
