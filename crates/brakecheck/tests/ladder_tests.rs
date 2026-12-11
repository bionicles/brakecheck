//! Qualitative sign propagation and edge-deletion sensitivity checks
//! against the real filed graph (`data/edges.json`) and Relate store.
//! Every expected value was measured directly from the graph.

use std::collections::{HashMap, HashSet};
use std::path::PathBuf;

use brakecheck::ladder::{self, Adj};
use brakecheck::store;

fn data_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../data")
}

fn shipped_store_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../store")
}

fn adj() -> Adj {
    ladder::load_graph(&data_dir().join("edges.json")).expect("load filed graph")
}

fn witness_genes(w: &ladder::Witness) -> Vec<String> {
    w.iter().map(|(g, _, _)| g.clone()).collect()
}

#[test]
fn graph_matches_filed_counts() {
    let adj = adj();
    let n_edges: usize = adj.values().map(|v| v.len()).sum();
    assert_eq!(n_edges, 70389);
}

#[test]
fn load_graph_from_store_matches_filed_edges() {
    let store_path = shipped_store_dir();
    if !store_path.exists() {
        return;
    }
    let db = store::open_store_read_only(&store_path).expect("open shipped store");
    let mut conn = db.connect().expect("connect");
    let (store_adj, weights) = ladder::load_graph_from_store(&mut conn).expect("load from store");
    let n_edges: usize = store_adj.values().map(|v| v.len()).sum();
    assert_eq!(n_edges, 70389);
    assert!(
        !weights.is_empty(),
        "edge source_count weights must be populated"
    );
    // JAK2 -> STAT6 (+1) is a well-curated multi-source edge.
    let sc = weights
        .get(&("JAK2".to_string(), "STAT6".to_string(), 1))
        .copied()
        .unwrap_or(0);
    assert!(
        sc >= 5,
        "expected high OmniPath source_count on JAK2->STAT6, got {sc}"
    );
}

#[test]
fn rung2_short_mechanism_says_down() {
    // Near-shortest horizon (direct route is 2 hops, SLACK 1 -> 3):
    // blocking IL4R predicts STAT6 down, via the same 2-hop path Q1 prints.
    let adj = adj();
    let r = ladder::rung2_predict(&adj, "IL4R", -1, "STAT6", 3);
    assert_eq!(r.prediction, "down");
    assert_eq!(r.signs, vec![-1]);
    assert_eq!(witness_genes(&r.witnesses[&-1]), vec!["JAK2", "STAT6"]);
}

#[test]
fn rung2_longer_horizon_turns_ambiguous() {
    // At 4 hops a detour disagrees: IL4R -> JAK1 -> STAT1 -| CREBBP ->
    // STAT6 predicts the opposite sign. The layer reports AMBIGUOUS
    // instead of picking a side.
    let adj = adj();
    let r = ladder::rung2_predict(&adj, "IL4R", -1, "STAT6", 4);
    assert_eq!(r.prediction, "ambiguous");
    assert_eq!(r.signs, vec![-1, 1]);
    assert_eq!(
        witness_genes(&r.witnesses[&1]),
        vec!["JAK1", "STAT1", "CREBBP", "STAT6"]
    );
}

#[test]
fn rung3_claim_survives_losing_its_main_edge() {
    // Delete JAK2 -> STAT6: the prediction at the near-shortest
    // horizon stays "down", because a backup route carries it:
    // IL4R -> IRS1 -| PTPN1 -| STAT6 (two inhibitions = net activation).
    let adj = adj();
    let c = ladder::rung3_counterfactual(&adj, "IL4R", -1, "STAT6", ("JAK2", "STAT6"), 3);
    assert_eq!(c.verdict, "unchanged");
    assert_eq!(c.after.prediction, "down");
    assert_eq!(
        witness_genes(&c.after.witnesses[&-1]),
        vec!["IRS1", "PTPN1", "STAT6"]
    );
    assert_eq!(
        ladder::format_signed_witness("IL4R", &c.after.witnesses[&-1]),
        "IL4R -> IRS1 -| PTPN1 -| STAT6"
    );
}

#[test]
fn preimage_witnesses_are_strictly_simple_paths() {
    // Regression: sign_bfs must never emit a non-simple walk that
    // visits the same gene twice (e.g. STING1 -> TBK1 -> RIPK1 -> TBK1 -> STAT6).
    let adj = adj();
    let pre = ladder::preimage(&adj, "STAT6", ladder::MAX_HOPS);
    for (gene, inf) in &pre.genes {
        for (sign, witness) in &inf.witnesses {
            let mut seen: HashSet<&str> = HashSet::new();
            seen.insert(gene.as_str());
            for (dst, _, _) in witness {
                assert!(
                    seen.insert(dst.as_str()),
                    "non-simple witness for {gene} (sign {sign}): {}",
                    ladder::format_signed_witness(gene, witness)
                );
            }
        }
    }
}

#[test]
fn rung3_verdicts_on_a_toy_graph() {
    // A -+-> B -+-> C, plus A -|-> C directly (A up pushes C both ways).
    let mut toy: Adj = HashMap::new();
    toy.insert(
        "A".to_string(),
        vec![
            ("B".to_string(), 1, "PMID:1".to_string()),
            ("C".to_string(), -1, "PMID:2".to_string()),
        ],
    );
    toy.insert(
        "B".to_string(),
        vec![("C".to_string(), 1, "PMID:3".to_string())],
    );

    let r = ladder::rung2_predict(&toy, "A", 1, "C", ladder::MAX_HOPS);
    assert_eq!(r.prediction, "ambiguous");

    let c = ladder::rung3_counterfactual(&toy, "A", 1, "C", ("A", "C"), ladder::MAX_HOPS);
    assert_eq!(c.verdict, "ambiguity resolves");
    assert_eq!(c.after.prediction, "up");

    let c2 = ladder::rung3_counterfactual(&toy, "A", 1, "C", ("B", "C"), ladder::MAX_HOPS);
    assert_eq!(c2.verdict, "ambiguity resolves");
    assert_eq!(c2.after.prediction, "down");

    let c3 = ladder::rung3_counterfactual(&toy, "A", 1, "C", ("A", "B"), ladder::MAX_HOPS);
    assert_eq!(c3.verdict, "ambiguity resolves");
    assert_eq!(c3.after.prediction, "down");

    let mut single: Adj = HashMap::new();
    single.insert(
        "A".to_string(),
        vec![("B".to_string(), 1, "PMID:1".to_string())],
    );
    single.insert(
        "B".to_string(),
        vec![("C".to_string(), 1, "PMID:3".to_string())],
    );
    let c4 = ladder::rung3_counterfactual(&single, "A", 1, "C", ("B", "C"), ladder::MAX_HOPS);
    assert_eq!(c4.verdict, "path vanishes");
    assert_eq!(c4.after.prediction, "no path");
}
