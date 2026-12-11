//! Ingest check: running the INGEST.md recipe over the filed raw
//! OmniPath TSV must reproduce the filed edges.json exactly — counts,
//! clean PubMed IDs, and the deduped edge list, in order.

use std::path::PathBuf;

use brakecheck::omnipath::{self, EdgeFile};

fn data_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../data")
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

    // Every printed paper and every stored PMID must be a plausible PubMed ID
    // (no 1-3 digit fragments, no glued 14-16 digit pairs, no legacy MEDLINE UIs).
    for e in &filed.edges {
        let p = e.paper.strip_prefix("PMID:").expect("PMID prefix");
        let n: u64 = p.parse().expect("numeric printed PMID");
        assert!(
            (1_000..=45_000_000).contains(&n),
            "implausible printed PMID {} on {} -> {}",
            e.paper,
            e.source,
            e.target
        );
        for pmid in &e.pmids {
            let num: u64 = pmid.parse().expect("numeric pmid");
            assert!(
                (1_000..=45_000_000).contains(&num),
                "implausible PMID {pmid} on {} -> {}",
                e.source,
                e.target
            );
        }
    }
}
