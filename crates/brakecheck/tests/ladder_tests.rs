//! Port of test_ladder.py: ladder checks against the real filed
//! graph (data/edges.json). Every expected value was measured from
//! the graph on 2026-12-03, not guessed. Read-only.

use std::collections::HashMap;
use std::path::PathBuf;

use brakecheck::ladder::{self, Adj};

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
fn rung2_short_mechanism_says_down() {
    // Near-shortest horizon (direct route is 2 hops, SLACK 1 -> 3):
    // blocking IL4R predicts STAT6 down, via the same 2-hop path Q1
    // prints.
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
    // instead of picking a side; that is the honest answer.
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
fn rung3_verdicts_on_a_toy_graph() {
    // Verdict logic, checked on a graph small enough to see by hand:
    // A -+-> B -+-> C, plus A -|-> C directly (A up pushes C both ways).
    let mut toy: Adj = HashMap::new();
    toy.insert(
        "A".to_string(),
        vec![
            ("B".to_string(), 1, "PMID:1".to_string()),
            ("C".to_string(), -1, "PMID:2".to_string()),
        ],
    );
    toy.insert("B".to_string(), vec![("C".to_string(), 1, "PMID:3".to_string())]);

    let r = ladder::rung2_predict(&toy, "A", 1, "C", ladder::MAX_HOPS);
    assert_eq!(r.prediction, "ambiguous");

    let c = ladder::rung3_counterfactual(&toy, "A", 1, "C", ("A", "C"), ladder::MAX_HOPS);
    assert_eq!(c.verdict, "ambiguity resolves");
    assert_eq!(c.after.prediction, "up");

    let c2 = ladder::rung3_counterfactual(&toy, "A", 1, "C", ("B", "C"), ladder::MAX_HOPS);
    assert_eq!(c2.verdict, "ambiguity resolves"); // only A -| C is left
    assert_eq!(c2.after.prediction, "down");

    let c3 = ladder::rung3_counterfactual(&toy, "A", 1, "C", ("A", "B"), ladder::MAX_HOPS);
    assert_eq!(c3.verdict, "ambiguity resolves"); // same: only A -| C left
    assert_eq!(c3.after.prediction, "down");

    // A graph with a single path: removing its only edge vanishes it.
    let mut single: Adj = HashMap::new();
    single.insert("A".to_string(), vec![("B".to_string(), 1, "PMID:1".to_string())]);
    single.insert("B".to_string(), vec![("C".to_string(), 1, "PMID:3".to_string())]);
    let c4 = ladder::rung3_counterfactual(&single, "A", 1, "C", ("B", "C"), ladder::MAX_HOPS);
    assert_eq!(c4.verdict, "path vanishes");
    assert_eq!(c4.after.prediction, "no path");
}
