//! Port of test_queries.py: Q1/Q2/Q3 against a freshly loaded store
//! for the filed demo pair.
//!
//! Demo pair: Dupilumab (Open Targets name DUPILUMAB) in atopic
//! eczema, target IL4R, readout STAT6. Chosen per INGEST.md after the
//! load: (a) signed path of 2 hops IL4R -> JAK2 -> STAT6, (b) INHIBITS
//! edges touching path nodes, (c) a PMID on every hop.

use std::path::PathBuf;

use brakecheck::omnipath::EdgeFile;
use brakecheck::opentargets;
use brakecheck::queries::{self, Verdict};
use brakecheck::store::{self, rows_as_maps, value_as_str};

const DRUG: &str = "DUPILUMAB";
const READOUT: &str = "STAT6";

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
fn demo_pair_against_loaded_store() {
    let dir = data_dir();
    let edge_file = EdgeFile::load(&dir.join("edges.json")).expect("filed edges");
    let store_dir = std::env::temp_dir().join(format!("brakecheck-test-store-{}", std::process::id()));
    let counts = store::load_store(&store_dir, &edge_file).expect("load store");
    assert_eq!(counts.genes, 7093);
    assert_eq!(counts.edges, 70389);

    let mechs = opentargets::load_mechanisms(&dir.join("opentargets_drug_mechanisms.json"))
        .expect("filed mechanisms");
    let diseases = opentargets::load_diseases(&dir.join("opentargets_diseases.json"))
        .expect("filed diseases");
    let db = store::open_store(&store_dir).expect("open store");
    let mut conn = db.connect().expect("connect");
    let counts = store::add_drugs(&mut conn, &mechs, &diseases).expect("add drugs");
    assert_eq!(counts.drugs, 7);
    assert_eq!(counts.diseases, 2);
    assert_eq!(counts.targets, 9);
    assert_eq!(counts.used_for, 7);

    // Q1: the path.
    let p = queries::q1_path(&mut conn, DRUG, READOUT)
        .expect("q1")
        .expect("no path found");
    assert_eq!(
        p.format(),
        "IL4R -ACTIVATES[PMID:8609418]-> JAK2 -ACTIVATES[PMID:10776786]-> STAT6"
    );
    assert!(p.papers.iter().all(|paper| !paper.is_empty()), "a hop has no paper");

    // Q2: the pushback — 23 brakes touch the path, 14 land on it.
    let (brakes, _loops) = queries::q2_pushback(&mut conn, &p.hops).expect("q2");
    let into = brakes.iter().filter(|b| p.hops.contains(&b.to_gene)).count();
    assert_eq!(brakes.len(), 23);
    assert_eq!(into, 14);

    // Q3: the claim check, with write-back as in test_queries.py.
    let cases = [("JAK2", Verdict::Supported), ("GATA3", Verdict::Contradicted)];
    for (through, expected) in cases {
        let (verdict, detail) = queries::q3_claim_check(&mut conn, DRUG, READOUT, through).expect("q3");
        let _text = queries::q3_write_back(&mut conn, DRUG, READOUT, through, verdict).expect("write back");
        assert_eq!(verdict, expected, "through {through}");
        assert_eq!(detail.direct_hops, Some(2));
        if through == "JAK2" {
            assert_eq!(detail.through_hops, Some(2));
        } else {
            assert_eq!(detail.through_hops, Some(7));
        }
    }
    let (verdict, _) = queries::q3_claim_check(&mut conn, DRUG, "CCL17", "JAK2").expect("q3 ccl17");
    assert_eq!(verdict, Verdict::NoPath);

    // The write-backs are in the graph.
    let res = conn
        .query("MATCH (c:Claim)-[:ABOUT]->(d:Drug) RETURN c.text AS text, c.verdict AS verdict")
        .expect("claim scan");
    let rows = rows_as_maps(&res);
    assert_eq!(rows.len(), 2);
    let mut seen: Vec<(String, String)> = rows
        .iter()
        .map(|r| {
            (
                value_as_str(&r["text"]).unwrap_or("").to_string(),
                value_as_str(&r["verdict"]).unwrap_or("").to_string(),
            )
        })
        .collect();
    seen.sort();
    assert_eq!(
        seen,
        vec![
            (
                "DUPILUMAB works through GATA3 to reach STAT6".to_string(),
                "contradicted".to_string()
            ),
            (
                "DUPILUMAB works through JAK2 to reach STAT6".to_string(),
                "supported".to_string()
            ),
        ]
    );

    drop(conn);
    drop(db);
    let _ = std::fs::remove_dir_all(&store_dir);
}
