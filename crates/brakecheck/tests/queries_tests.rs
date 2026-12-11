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

    // The write-backs are in the graph, linked to BOTH (:Drug) and (:Paper) evidence nodes.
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

    // Evidence Paper nodes and SUPPORTED_BY / CONTRADICTED_BY edges exist in Relate.
    let pres = conn
        .query(
            "MATCH (c:Claim)-[r]->(p:Paper) \
             RETURN c.verdict AS verdict, type(r) AS rel, p.pmid AS pmid",
        )
        .expect("paper evidence scan");
    let mut paper_links: Vec<(String, String, String)> = rows_as_maps(&pres)
        .iter()
        .map(|r| {
            (
                value_as_str(&r["verdict"]).unwrap_or("").to_string(),
                value_as_str(&r["rel"]).unwrap_or("").to_string(),
                value_as_str(&r["pmid"]).unwrap_or("").to_string(),
            )
        })
        .collect();
    paper_links.sort();
    assert_eq!(
        paper_links,
        vec![
            ("contradicted".into(), "CONTRADICTED_BY".into(), "PMID:10776786".into()),
            ("contradicted".into(), "CONTRADICTED_BY".into(), "PMID:8609418".into()),
            ("supported".into(), "SUPPORTED_BY".into(), "PMID:10776786".into()),
            ("supported".into(), "SUPPORTED_BY".into(), "PMID:8609418".into()),
        ]
    );

    // RANGE indexes are installed and ONLINE.
    let ires = conn.query("SHOW INDEXES").expect("show indexes");
    let idx_names: Vec<String> = rows_as_maps(&ires)
        .iter()
        .filter_map(|r| value_as_str(&r["name"]).map(str::to_string))
        .collect();
    for expected_idx in [
        "gene_symbol_idx",
        "drug_id_idx",
        "drug_name_idx",
        "disease_id_idx",
        "claim_text_idx",
        "paper_pmid_idx",
    ] {
        assert!(
            idx_names.iter().any(|n| n == expected_idx),
            "missing index {expected_idx} in {idx_names:?}"
        );
    }

    // Multi-target shortest path: AFATINIB targets EGFR, ERBB2, ERBB4;
    // q1_path must pick the 1-hop EGFR -> STAT3 route, not a longer ERBB4 route.
    let af_path = queries::q1_path(&mut conn, "AFATINIB", "STAT3")
        .expect("afatinib q1")
        .expect("afatinib path");
    assert_eq!(af_path.hops, vec!["EGFR", "STAT3"]);
    assert_eq!(af_path.hop_count(), 1);

    // Direct 0-hop targeting (drug targets readout itself) must succeed without
    // triggering ShortestPathCommonEndNodes.
    let direct = queries::q1_path(&mut conn, "GEFITINIB", "EGFR")
        .expect("direct q1")
        .expect("direct path");
    assert!(direct.is_direct());
    assert_eq!(direct.hop_count(), 0);
    assert_eq!(direct.format(), "EGFR (direct target)");
    assert_eq!(queries::path_length(&mut conn, "STAT3", "STAT3").expect("self len"), Some(0));

    // High-level library facade check::run_check works end-to-end and serializes to JSON.
    let adj = brakecheck::ladder::graph_from_file(&edge_file);
    let warn_map = brakecheck::warnings::load_warnings_map(&dir.join("edges.json"))
        .expect("warnings")
        .map(|(_, _, m)| m);

    let mut dupi_opts = brakecheck::check::CheckOptions::new(DRUG, READOUT);
    dupi_opts.write_back = false;
    let dupi_rep = brakecheck::check::run_check(&mut conn, &adj, warn_map.as_ref(), &dupi_opts)
        .expect("run_check dupilumab");
    assert_eq!(dupi_rep.ladder.target, "IL4R");
    assert_eq!(dupi_rep.ladder.direction, -1);
    assert!(dupi_rep.ladder.direction_inferred);
    assert_eq!(dupi_rep.ladder.rung2.prediction, "down");
    assert_eq!(dupi_rep.indications, vec![("MONDO_0004980".into(), "atopic eczema".into())]);
    assert!(dupi_rep.warnings.is_empty());
    let json = serde_json::to_string(&dupi_rep).expect("serialize CheckReport");
    assert!(json.contains("DUPILUMAB") && json.contains(brakecheck::DISCLAIMER));

    // MOBOCERTINIB carries Black Box Warnings in the sidecar.
    let mut mobo_opts = brakecheck::check::CheckOptions::new("MOBOCERTINIB", "STAT6");
    mobo_opts.write_back = false;
    let mobo_rep = brakecheck::check::run_check(&mut conn, &adj, warn_map.as_ref(), &mobo_opts)
        .expect("run_check mobocertinib");
    assert!(!mobo_rep.warnings.is_empty(), "MOBOCERTINIB must surface drug warnings");

    // Multi-target 1-hop and 0-hop pairs succeed cleanly via run_check.
    let mut af_opts = brakecheck::check::CheckOptions::new("AFATINIB", "STAT3");
    af_opts.write_back = false;
    let af_rep = brakecheck::check::run_check(&mut conn, &adj, warn_map.as_ref(), &af_opts)
        .expect("run_check afatinib");
    assert_eq!(af_rep.ladder.target, "EGFR");
    assert_eq!(af_rep.path.hop_count(), 1);

    let mut gef_direct = brakecheck::check::CheckOptions::new("GEFITINIB", "EGFR");
    gef_direct.write_back = false;
    let gef_rep = brakecheck::check::run_check(&mut conn, &adj, warn_map.as_ref(), &gef_direct)
        .expect("run_check gefitinib direct");
    assert!(gef_rep.path.is_direct());
    assert!(gef_rep.ladder.rung3.is_none());

    drop(conn);
    drop(db);
    let _ = std::fs::remove_dir_all(&store_dir);
}
