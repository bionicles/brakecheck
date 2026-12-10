//! Ingest check: running the INGEST.md recipe over the filed raw
//! OmniPath TSV must reproduce the filed edges.json exactly — counts
//! and the deduped edge list, in order.

use std::path::PathBuf;

use brakecheck::omnipath::{self, EdgeFile};

fn data_dir() -> PathBuf {
    // Repo layout: data/ sits at the workspace root (../../data).
    // The development tree nests the workspace one level deeper
    // (../../../data). Use whichever holds the filed edge list.
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let repo = root.join("../../data");
    if repo.join("edges.json").exists() {
        repo
    } else {
        root.join("../../../data")
    }
}

#[test]
fn ingest_reproduces_filed_edge_list() {
    let dir = data_dir();
    let tsv = std::fs::read_to_string(dir.join("omnipath_raw.tsv")).expect("filed raw TSV");
    let filed = EdgeFile::load(&dir.join("edges.json")).expect("filed edges");

    let built = omnipath::ingest_tsv(&tsv).expect("ingest");
    assert_eq!(built.counts, filed.counts);
    assert_eq!(built.counts.rows_raw, 86189);
    assert_eq!(built.counts.rows_after_filter, 70854);
    assert_eq!(built.counts.edges_after_dedup, 70389);
    assert_eq!(built.counts.genes, 7093);
    assert_eq!(built.counts.activates, 63747);
    assert_eq!(built.counts.inhibits, 6642);
    assert_eq!(built.edges, filed.edges);
}
