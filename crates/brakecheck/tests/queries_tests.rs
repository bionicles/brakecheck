//! End-to-end Relate store and Cypher query tests: Q1–Q3, bounded
//! short feedback loops, transactional Claim write-back & graph-memory
//! recall, Relate uniqueness constraints, fulltext search, embedded
//! warnings/tissues/aliases, and read-only checks against the shipped store.

use std::path::PathBuf;

use brakecheck::check::{self, CheckOptions, DirectionSource};
use brakecheck::ladder;
use brakecheck::omnipath::EdgeFile;
use brakecheck::opentargets;
use brakecheck::queries::{self, Verdict};
use brakecheck::resolve;
use brakecheck::store::{self, rows_as_maps, value_as_str};
use brakecheck::warnings;

const DRUG: &str = "DUPILUMAB";
const READOUT: &str = "STAT6";

fn data_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../data")
}

fn shipped_store_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../store")
}

#[test]
fn demo_pair_against_loaded_store() {
    let dir = data_dir();
    let edge_file = EdgeFile::load(&dir.join("edges.json")).expect("filed edges");
    let store_dir =
        std::env::temp_dir().join(format!("brakecheck-test-store-{}", std::process::id()));
    let counts = store::load_store(&store_dir, &edge_file).expect("load store");
    assert_eq!(counts.genes, 7093);
    assert_eq!(counts.edges, 70389);

    let mechs = opentargets::load_mechanisms(&dir.join("opentargets_drug_mechanisms.json"))
        .expect("filed mechanisms");
    let diseases =
        opentargets::load_diseases(&dir.join("opentargets_diseases.json")).expect("filed diseases");
    let db = store::open_store(&store_dir).expect("open store");
    let mut conn = db.connect().expect("connect");
    let counts = store::add_drugs(&mut conn, &mechs, &diseases).expect("add drugs");
    assert_eq!(counts.drugs, 7);
    assert_eq!(counts.diseases, 2);
    assert_eq!(counts.targets, 9);
    assert_eq!(counts.used_for, 7);

    // Attach warnings into Relate and verify store-backed lookup.
    let warn_map = warnings::load_warnings_map(&dir.join("edges.json"))
        .expect("warnings")
        .map(|(_, _, m)| m);
    if let Some(wm) = &warn_map {
        let added = store::add_warnings(&mut conn, wm).expect("add warnings");
        assert!(added >= 1, "MOBOCERTINIB warning must attach inside Relate");
    }

    // Q1: the path.
    let p = queries::q1_path(&mut conn, DRUG, READOUT)
        .expect("q1")
        .expect("no path found");
    assert_eq!(
        p.format(),
        "IL4R -ACTIVATES[PMID:8609418]-> JAK2 -ACTIVATES[PMID:10776786]-> STAT6"
    );
    assert!(
        p.papers.iter().all(|paper| !paper.is_empty()),
        "a hop has no paper"
    );

    // Q2: inbound brakes + outbound inhibits + bounded short feedback loops (<= 3 hops).
    let (brakes, loops) =
        queries::q2_pushback_detailed(&mut conn, &p.hops, queries::FEEDBACK_MAX_HOPS)
            .expect("q2 detailed");
    let into = brakes
        .iter()
        .filter(|b| p.hops.contains(&b.to_gene))
        .count();
    assert_eq!(brakes.len(), 23);
    assert_eq!(into, 14);
    assert!(
        !loops.is_empty(),
        "IL4R -> JAK2 -> STAT6 must have bounded short feedback loops (<= 3 return hops)"
    );
    for fl in &loops {
        assert!(
            fl.return_rels.len() <= queries::FEEDBACK_MAX_HOPS,
            "feedback return path exceeded bound: {fl:?}"
        );
        assert!(fl.return_papers.iter().all(|p| !p.is_empty()));
    }

    // Q3: claim check verdicts — Supported, Detour, TrivialEndpoint, and NoPath.
    let cases = [("JAK2", Verdict::Supported), ("GATA3", Verdict::Detour)];
    for (through, expected) in cases {
        let (verdict, detail) =
            queries::q3_claim_check(&mut conn, DRUG, READOUT, through).expect("q3");
        let _text = queries::q3_write_back_with_detail(
            &mut conn,
            DRUG,
            READOUT,
            through,
            verdict,
            detail.direct_hops,
            detail.through_hops,
        )
        .expect("write back");
        assert_eq!(verdict, expected, "through {through}");
        assert_eq!(detail.direct_hops, Some(2));
        if through == "JAK2" {
            assert_eq!(detail.through_hops, Some(2));
        } else {
            assert_eq!(detail.through_hops, Some(7));
        }
    }
    let (triv_target, _) =
        queries::q3_claim_check(&mut conn, DRUG, READOUT, "IL4R").expect("q3 trivial target");
    assert_eq!(triv_target, Verdict::TrivialEndpoint);
    let (triv_readout, _) =
        queries::q3_claim_check(&mut conn, DRUG, READOUT, READOUT).expect("q3 trivial readout");
    assert_eq!(triv_readout, Verdict::TrivialEndpoint);

    let (verdict, _) = queries::q3_claim_check(&mut conn, DRUG, "CCL17", "JAK2").expect("q3 ccl17");
    assert_eq!(verdict, Verdict::NoPath);

    // Nonexistent conduit route must be NoConduitPath (NOT Detour) and attach ZERO papers.
    let (abat_verdict, abat_detail) =
        queries::q3_claim_check(&mut conn, DRUG, READOUT, "CCL17").expect("q3 absent conduit");
    assert_eq!(abat_verdict, Verdict::NoConduitPath);
    assert_eq!(abat_detail.direct_hops, Some(2));
    assert_eq!(abat_detail.through_hops, None);
    let _ = queries::q3_write_back_with_detail(
        &mut conn,
        DRUG,
        READOUT,
        "CCL17",
        abat_verdict,
        abat_detail.direct_hops,
        abat_detail.through_hops,
    )
    .expect("write no_conduit_path");
    let recalled_absent =
        queries::recall_claims(&mut conn, Some(DRUG), Some("CCL17"), Some(READOUT), None)
            .expect("recall absent conduit");
    assert_eq!(recalled_absent.len(), 1);
    assert_eq!(recalled_absent[0].verdict, "no_conduit_path");
    assert_eq!(recalled_absent[0].through_hops, None);
    assert!(
        recalled_absent[0].papers.is_empty(),
        "no_conduit_path must never attach direct-route papers: {:?}",
        recalled_absent[0].papers
    );

    // Graph memory recall returns all 3 claims with hop counts, timestamps, and Paper PMIDs.
    let recalled = queries::recall_claims(&mut conn, Some(DRUG), None, Some(READOUT), None)
        .expect("recall claims");
    assert_eq!(recalled.len(), 3);
    let gata = recalled
        .iter()
        .find(|c| c.through == "GATA3")
        .expect("GATA3 claim");
    assert_eq!(gata.verdict, "detour");
    assert_eq!(gata.direct_hops, Some(2));
    assert_eq!(gata.through_hops, Some(7));
    assert!(gata.recorded_at.is_some());
    assert!(gata.papers.contains(&"PMID:8609418".to_string()));

    let jak2 = recalled
        .iter()
        .find(|c| c.through == "JAK2")
        .expect("JAK2 claim");
    assert_eq!(jak2.verdict, "supported");
    assert_eq!(jak2.direct_hops, Some(2));
    assert_eq!(jak2.through_hops, Some(2));

    // Evidence Paper nodes use SUPPORTED_BY (for supported) and DIRECT_ROUTE_EVIDENCE (for detour).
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
            (
                "detour".into(),
                "DIRECT_ROUTE_EVIDENCE".into(),
                "PMID:10776786".into()
            ),
            (
                "detour".into(),
                "DIRECT_ROUTE_EVIDENCE".into(),
                "PMID:8609418".into()
            ),
            (
                "supported".into(),
                "SUPPORTED_BY".into(),
                "PMID:10776786".into()
            ),
            (
                "supported".into(),
                "SUPPORTED_BY".into(),
                "PMID:8609418".into()
            ),
        ]
    );

    // Uniqueness constraints and RANGE + FULLTEXT indexes are active and ONLINE.
    let cres = conn.query("SHOW CONSTRAINTS").expect("show constraints");
    let constraint_names: Vec<String> = rows_as_maps(&cres)
        .iter()
        .filter_map(|r| value_as_str(&r["name"]).map(str::to_string))
        .collect();
    for expected_c in [
        "gene_symbol_uniq",
        "drug_id_uniq",
        "disease_id_uniq",
        "paper_pmid_uniq",
        "tissue_name_uniq",
    ] {
        assert!(
            constraint_names.iter().any(|n| n == expected_c),
            "missing constraint {expected_c} in {constraint_names:?}"
        );
    }

    let ires = conn.query("SHOW INDEXES").expect("show indexes");
    let idx_names: Vec<String> = rows_as_maps(&ires)
        .iter()
        .filter_map(|r| value_as_str(&r["name"]).map(str::to_string))
        .collect();
    for expected_idx in ["drug_name_idx", "claim_text_idx", "entity_names"] {
        assert!(
            idx_names.iter().any(|n| n == expected_idx),
            "missing index {expected_idx} in {idx_names:?}"
        );
    }

    // Multi-target shortest path: AFATINIB targets EGFR, ERBB2, ERBB4 -> picks 1-hop EGFR -> STAT3.
    let af_path = queries::q1_path(&mut conn, "AFATINIB", "STAT3")
        .expect("afatinib q1")
        .expect("afatinib path");
    assert_eq!(af_path.hops, vec!["EGFR", "STAT3"]);
    assert_eq!(af_path.hop_count(), 1);

    // Direct 0-hop targeting succeeds cleanly without ShortestPathCommonEndNodes.
    let direct = queries::q1_path(&mut conn, "GEFITINIB", "EGFR")
        .expect("direct q1")
        .expect("direct path");
    assert!(direct.is_direct());
    assert_eq!(direct.hop_count(), 0);
    assert_eq!(direct.format(), "EGFR (direct target)");
    assert_eq!(
        queries::path_length(&mut conn, "STAT3", "STAT3").expect("self len"),
        Some(0)
    );

    // High-level library facade check::run_check reads graph + warnings directly from Relate!
    let (adj, _weights) = ladder::load_graph_from_store(&mut conn).expect("graph from store");

    let mut dupi_opts = CheckOptions::new(DRUG, READOUT);
    dupi_opts.write_back = false;
    let dupi_rep =
        check::run_check(&mut conn, &adj, None, &dupi_opts).expect("run_check dupilumab");
    let dupi_ladder = dupi_rep.ladder.as_ref().expect("2-hop check has ladder");
    assert_eq!(dupi_ladder.target, "IL4R");
    assert_eq!(dupi_ladder.direction, Some(-1));
    assert_eq!(
        dupi_ladder.direction_source,
        DirectionSource::InferredFromAction
    );
    assert!(dupi_ladder.direction_inferred);
    assert!(!dupi_ladder.direction_overridden);
    assert_eq!(
        dupi_ladder.rung2.as_ref().expect("rung2").prediction,
        "down"
    );
    assert_eq!(
        dupi_rep.indications,
        vec![("MONDO_0004980".into(), "atopic eczema".into())]
    );
    assert!(dupi_rep.warnings.is_empty());
    assert!(
        dupi_rep.claims.is_empty(),
        "no hardcoded default claim when --through omitted"
    );
    assert_eq!(
        dupi_rep.prior_claims.len(),
        3,
        "recalls all 3 persisted claims from Relate"
    );
    let json = serde_json::to_string(&dupi_rep).expect("serialize CheckReport");
    assert!(json.contains("DUPILUMAB") && json.contains(brakecheck::DISCLAIMER));

    // MOBOCERTINIB surfaces Black Box Warnings directly from Relate (:HAS_WARNING).
    let mut mobo_opts = CheckOptions::new("MOBOCERTINIB", "STAT6");
    mobo_opts.write_back = false;
    let mobo_rep =
        check::run_check(&mut conn, &adj, None, &mobo_opts).expect("run_check mobocertinib");
    assert!(
        !mobo_rep.warnings.is_empty(),
        "MOBOCERTINIB must surface drug warnings from Relate"
    );

    // Direct 0-hop skips the tautological sign-propagation ladder and records direct_action_sign.
    let mut gef_direct = CheckOptions::new("GEFITINIB", "EGFR");
    gef_direct.write_back = false;
    let gef_rep =
        check::run_check(&mut conn, &adj, None, &gef_direct).expect("run_check gefitinib direct");
    assert!(gef_rep.path.as_ref().unwrap().is_direct());
    assert!(
        gef_rep.ladder.is_none(),
        "0-hop direct target skips redundant ladder"
    );
    assert_eq!(gef_rep.direct_action_sign, Some(-1));

    drop(conn);
    drop(db);
    let _ = std::fs::remove_dir_all(&store_dir);
}

#[test]
fn shipped_store_health_fulltext_tissues_warnings_and_claims() {
    let store_path = shipped_store_dir();
    assert!(
        store_path.exists(),
        "shipped Relate store directory must exist at {}",
        store_path.display()
    );
    let db = store::open_store_read_only(&store_path).expect("open shipped store read-only");
    let mut conn = db.connect().expect("connect");

    let stats = queries::store_stats(&mut conn).expect("store stats");
    assert_eq!(stats.genes, 7728);
    assert_eq!(stats.drugs, 7464);
    assert_eq!(stats.diseases, 1074);
    assert_eq!(stats.tissues, 51);
    assert!(
        stats.warnings >= 900,
        "warnings loaded in Relate: {}",
        stats.warnings
    );
    assert!(
        stats.expressed_in >= 250_000,
        "tissues loaded in Relate: {}",
        stats.expressed_in
    );
    assert!(
        stats.claims >= 1,
        "shipped store carries seed graph-memory claim"
    );
    assert_eq!(stats.activates, 63747);
    assert_eq!(stats.inhibits, 6642);

    // Lucene fulltext index resolves brand names directly inside Relate.
    let ft = resolve::fulltext_query(&mut conn, "Ozempic", 5).expect("fulltext Ozempic");
    assert!(
        ft.iter().any(|(c, _)| c.name == "SEMAGLUTIDE"),
        "expected SEMAGLUTIDE from fulltext search for Ozempic, got {ft:?}"
    );

    // Qualified warnings on CODEINE and deduplicated warnings on CERIVASTATIN.
    let codeine_w = queries::drug_warnings_from_store(&mut conn, "CODEINE").expect("codeine warn");
    let badge = warnings::WarningsMap::severity_badge(&codeine_w).expect("codeine badge");
    assert!(
        badge.contains("Bangladesh") && badge.contains("Malaysia"),
        "CODEINE badge must qualify regional withdrawal countries, got: {badge}"
    );
    let ceriv_w =
        queries::drug_warnings_from_store(&mut conn, "CERIVASTATIN").expect("cerivastatin warn");
    assert_eq!(
        ceriv_w.len(),
        1,
        "CERIVASTATIN duplicate 2001 Worldwide warnings must collapse to 1: {ceriv_w:?}"
    );

    // Pure-Cypher multi-layer query combining Drug -> TARGETS -> Gene -> ACTIVATES -> STAT6
    // + EXPRESSED_IN Tissue + NOT HAS_WARNING works cleanly in Relate.
    let res = conn
        .query(
            "MATCH (d:Drug)-[:TARGETS]->(t:Gene)-[:ACTIVATES]->(s:Gene {symbol:'STAT6'}) \
             WHERE (t)-[:EXPRESSED_IN]->(:Tissue {name:'Skin - Not Sun Exposed (Suprapubic)'}) \
               AND NOT (d)-[:HAS_WARNING]->(:Warning) \
             RETURN DISTINCT d.name AS drug, t.symbol AS target ORDER BY drug LIMIT 5",
        )
        .expect("multi-layer cypher");
    assert!(
        !res.rows.is_empty(),
        "pure-Cypher tissue+warning query must return skin-expressed unwarned STAT6 upstream drugs"
    );

    // Ozempic (SEMAGLUTIDE) warning references round-trip directly from Relate (all 5 citations).
    let sema_w =
        queries::drug_warnings_from_store(&mut conn, "SEMAGLUTIDE").expect("semaglutide warn");
    assert_eq!(sema_w.len(), 1);
    assert_eq!(
        sema_w[0].references.len(),
        5,
        "SEMAGLUTIDE Black Box Warning must preserve all 5 regulatory references in Relate: {:?}",
        sema_w[0].references
    );

    // ABAT has zero signed edges: Q3 must return NoConduitPath (through_hops: None), NOT Detour.
    let (abat_v, abat_d) =
        queries::q3_claim_check(&mut conn, "DUPILUMAB", "STAT6", "ABAT").expect("q3 ABAT");
    assert_eq!(abat_v, Verdict::NoConduitPath);
    assert_eq!(abat_d.direct_hops, Some(2));
    assert_eq!(abat_d.through_hops, None);

    // OMIGAPIL (BINDING AGENT on GAPDH -> APEX1) must yield UNCALLED without override,
    // and UserOverride when --direction is supplied explicitly.
    let (adj, _) = ladder::load_graph_from_store(&mut conn).expect("graph from store");
    let mut omi_opts = CheckOptions::new("OMIGAPIL", "APEX1");
    omi_opts.write_back = false;
    let omi_rep = check::run_check(&mut conn, &adj, None, &omi_opts).expect("OMIGAPIL check");
    let omi_l = omi_rep.ladder.as_ref().expect("1-hop ladder");
    assert_eq!(omi_l.direction, None);
    assert_eq!(
        omi_l.direction_source,
        DirectionSource::UncalledUnknownAction
    );
    assert!(!omi_l.direction_inferred);
    assert!(!omi_l.direction_overridden);
    assert!(omi_l.rung2.is_none());
    assert_eq!(
        omi_l.hypothetical_if_blocked.as_ref().unwrap().prediction,
        "down"
    );
    assert_eq!(
        omi_l.hypothetical_if_activated.as_ref().unwrap().prediction,
        "up"
    );

    let mut omi_override = CheckOptions::new("OMIGAPIL", "APEX1");
    omi_override.direction = Some(-1);
    omi_override.write_back = false;
    let omi_rep2 =
        check::run_check(&mut conn, &adj, None, &omi_override).expect("OMIGAPIL override");
    let omi_l2 = omi_rep2.ladder.as_ref().expect("override ladder");
    assert_eq!(omi_l2.direction, Some(-1));
    assert_eq!(omi_l2.direction_source, DirectionSource::UserOverride);
    assert!(!omi_l2.direction_inferred);
    assert!(omi_l2.direction_overridden);
    assert_eq!(omi_l2.rung2.as_ref().unwrap().prediction, "down");

    // DORAMAPIMOD -> TAB1: forward MAPK14 -INHIBITS-> TAB1 (-1), return TAB1 -ACTIVATES-> MAPK14 (+1)
    // => closed cycle polarity must be NEGATIVE (-1).
    let mut dora_opts = CheckOptions::new("DORAMAPIMOD", "TAB1");
    dora_opts.write_back = false;
    let dora_rep = check::run_check(&mut conn, &adj, None, &dora_opts).expect("DORAMAPIMOD check");
    let fl = dora_rep
        .feedback_loops
        .iter()
        .find(|f| f.from == "TAB1" && f.to == "MAPK14")
        .expect("TAB1 -> MAPK14 feedback loop");
    assert_eq!(fl.forward_sign, -1);
    assert_eq!(fl.return_sign, 1);
    assert_eq!(fl.cycle_sign, -1, "closed cycle polarity must be negative");
}
