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
    assert!(c4.edge_existed);
    assert_eq!(c4.after.prediction, "no path");

    // Deleting an edge that does not exist must report edge_not_found, never "unchanged".
    let c5 = ladder::rung3_counterfactual(&single, "A", 1, "C", ("C", "A"), ladder::MAX_HOPS);
    assert!(!c5.edge_existed);
    assert_eq!(c5.verdict, "edge_not_found");
}

#[test]
fn astra_fixture_forward_inverse_and_edge_order_exact() {
    // Regression fixture: O -> A, O -> B, A -> X, B -> X, X -| A, A -> R.
    // Two simple paths within 4 hops: O-A-R (+1, 2 hops) and O-B-X-A-R (-1, 4 hops).
    let build = |a_first: bool| {
        let mut g: Adj = HashMap::new();
        let o_edges = if a_first {
            vec![
                ("A".to_string(), 1, "PMID:1".to_string()),
                ("B".to_string(), 1, "PMID:2".to_string()),
            ]
        } else {
            vec![
                ("B".to_string(), 1, "PMID:2".to_string()),
                ("A".to_string(), 1, "PMID:1".to_string()),
            ]
        };
        g.insert("O".to_string(), o_edges);
        g.insert(
            "A".to_string(),
            vec![
                ("X".to_string(), 1, "PMID:3".to_string()),
                ("R".to_string(), 1, "PMID:6".to_string()),
            ],
        );
        g.insert(
            "B".to_string(),
            vec![("X".to_string(), 1, "PMID:4".to_string())],
        );
        g.insert(
            "X".to_string(),
            vec![("A".to_string(), -1, "PMID:5".to_string())],
        );
        g
    };

    for a_first in [true, false] {
        let g = build(a_first);
        let fwd = ladder::rung2_predict(&g, "O", 1, "R", 4);
        assert_eq!(
            fwd.signs,
            vec![-1, 1],
            "forward missed sign when a_first={a_first}: {fwd:?}"
        );
        assert_eq!(fwd.prediction, "ambiguous");
        assert_eq!(fwd.witnesses[&1].len(), 2);
        assert_eq!(fwd.witnesses[&-1].len(), 4);

        let pre = ladder::preimage(&g, "R", 4);
        let inf = &pre.genes["O"];
        assert_eq!(
            inf.signs,
            vec![-1, 1],
            "inverse missed sign when a_first={a_first}: {inf:?}"
        );
        assert_eq!(inf.distance, 2);
        assert_eq!(inf.witnesses[&1].len(), 2);
        assert_eq!(inf.witnesses[&-1].len(), 4);
    }

    // Graph fingerprint must be identical across edge insertion orders and change when an edge changes.
    let fp1 = ladder::fingerprint_graph(&build(true));
    let fp2 = ladder::fingerprint_graph(&build(false));
    assert_eq!(
        fp1, fp2,
        "graph fingerprint must be invariant to edge order"
    );
    let mut mutated = build(true);
    mutated.get_mut("X").unwrap()[0].1 = 1;
    assert_ne!(
        fp1,
        ladder::fingerprint_graph(&mutated),
        "graph fingerprint must change when an edge changes"
    );
}

/// Independent exhaustive simple-path oracle over the reversed graph (up to `max_hops`).
fn exhaustive_reverse_oracle(
    radj: &Adj,
    readout: &str,
    max_hops: usize,
) -> HashMap<String, HashMap<i8, usize>> {
    fn dfs<'a>(
        radj: &'a Adj,
        u: &'a str,
        sign: i8,
        depth: usize,
        max_hops: usize,
        on_path: &mut HashSet<&'a str>,
        best: &mut HashMap<String, HashMap<i8, usize>>,
    ) {
        if depth >= max_hops {
            return;
        }
        let Some(ins) = radj.get(u) else {
            return;
        };
        for (prev, edge_sign, _) in ins {
            if on_path.contains(prev.as_str()) {
                continue;
            }
            let ns = sign * *edge_sign;
            let nd = depth + 1;
            let entry = best.entry(prev.clone()).or_default();
            let cur_best = entry.entry(ns).or_insert(usize::MAX);
            if nd < *cur_best {
                *cur_best = nd;
            }
            if nd < max_hops {
                on_path.insert(prev.as_str());
                dfs(radj, prev.as_str(), ns, nd, max_hops, on_path, best);
                on_path.remove(prev.as_str());
            }
        }
    }
    let mut best: HashMap<String, HashMap<i8, usize>> = HashMap::new();
    let mut on_path: HashSet<&str> = HashSet::new();
    on_path.insert(readout);
    dfs(radj, readout, 1, 0, max_hops, &mut on_path, &mut best);
    best
}

#[test]
fn real_graph_192_readout_sample_matches_exhaustive_oracle_at_cap_4() {
    let adj = adj();
    let radj = ladder::reverse_adj(&adj);

    let mut all_genes: HashSet<&str> = HashSet::new();
    for (src, outs) in &adj {
        all_genes.insert(src.as_str());
        for (dst, _, _) in outs {
            all_genes.insert(dst.as_str());
        }
    }
    let mut sorted: Vec<&str> = all_genes.into_iter().collect();
    sorted.sort_unstable();

    let sample: Vec<&str> = sorted.into_iter().step_by(37).collect();
    assert_eq!(sample.len(), 192);

    for readout in sample {
        let pre = ladder::preimage(&adj, readout, 4);
        let oracle = exhaustive_reverse_oracle(&radj, readout, 4);
        assert_eq!(
            pre.genes.len(),
            oracle.len(),
            "gene count mismatch on readout {readout}"
        );
        for (gene, sign_dists) in &oracle {
            let inf = pre
                .genes
                .get(gene)
                .unwrap_or_else(|| panic!("missed gene {gene} for readout {readout}"));
            let mut expected_signs: Vec<i8> = sign_dists.keys().copied().collect();
            expected_signs.sort_unstable();
            assert_eq!(
                inf.signs, expected_signs,
                "sign mismatch for {gene} -> {readout}"
            );
            for (&s, &expected_d) in sign_dists {
                assert_eq!(
                    inf.witnesses[&s].len(),
                    expected_d,
                    "shortest distance mismatch for {gene} -> {readout} (sign {s})"
                );
            }
        }
    }
}

#[test]
fn rung3_nonexistent_edge_on_real_graph_reports_edge_not_found() {
    let adj = adj();
    let c = ladder::rung3_counterfactual(&adj, "IL4R", -1, "STAT6", ("STAT6", "IL4R"), 3);
    assert!(!c.edge_existed);
    assert_eq!(c.verdict, "edge_not_found");
}
