//! Pre-image (influence) checks on a toy graph small enough to
//! compute by hand, plus the real filed graph with values measured
//! from it on 2026-12-10, the same discipline as ladder_tests.

use std::collections::HashMap;
use std::path::PathBuf;

use brakecheck::ladder::{self, Adj};
use brakecheck::manifest;
use brakecheck::queries::DrugTargetAction;
use brakecheck::report::{self, DrugSource, Provenance, TissueStamp};
use brakecheck::tissue::TissueMap;

fn data_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../data")
}

fn witness_genes(w: &ladder::Witness) -> Vec<String> {
    w.iter().map(|(g, _, _)| g.clone()).collect()
}

/// Toy graph around readout R:
///
///   A -+-> R            K -|-> R, K -+-> A
///   B -|-> R            G -|-> C
///   C -+-> A            H -+-> X (dead end)
///   D -|-> A            Z: no edges at all
///   E -+-> B
///   F -+-> A, F -+-> B
///
/// Hand-computed pre-image of R:
///   A {+} d1;  B {-} d1;  K {+,-} d1 (- direct, + via A at 2)
///   C {+} d2 via A;  D {-} d2 via A;  E {-} d2 via B (+ then -)
///   F {+,-} d2 (+ via A, - via B)
///   G {-} d3 via C, A (- * + * +)
///   H, X, Z cannot reach R and are absent.
fn toy() -> Adj {
    let mut adj: Adj = HashMap::new();
    let add = |adj: &mut Adj, src: &str, dst: &str, sign: i8, paper: &str| {
        adj.entry(src.to_string())
            .or_default()
            .push((dst.to_string(), sign, paper.to_string()));
    };
    add(&mut adj, "A", "R", 1, "PMID:1");
    add(&mut adj, "B", "R", -1, "PMID:2");
    add(&mut adj, "C", "A", 1, "PMID:3");
    add(&mut adj, "D", "A", -1, "PMID:4");
    add(&mut adj, "E", "B", 1, "PMID:5");
    add(&mut adj, "F", "A", 1, "PMID:6");
    add(&mut adj, "F", "B", 1, "PMID:7");
    add(&mut adj, "G", "C", -1, "PMID:8");
    add(&mut adj, "H", "X", 1, "PMID:9");
    add(&mut adj, "K", "R", -1, "PMID:10");
    add(&mut adj, "K", "A", 1, "PMID:11");
    adj
}

#[test]
fn toy_preimage_membership_and_classes() {
    let pre = ladder::preimage(&toy(), "R", ladder::MAX_HOPS);
    assert_eq!(pre.genes.len(), 8);
    for absent in ["H", "X", "Z", "R"] {
        assert!(!pre.genes.contains_key(absent), "{absent} must be absent");
    }

    let class = |g: &str| pre.genes[g].sign_class();
    assert_eq!(class("A"), "activates only");
    assert_eq!(class("B"), "inhibits only");
    assert_eq!(class("C"), "activates only");
    assert_eq!(class("D"), "inhibits only");
    assert_eq!(class("E"), "inhibits only");
    assert_eq!(class("F"), "both signs (ambiguous)");
    assert_eq!(class("G"), "inhibits only");
    assert_eq!(class("K"), "both signs (ambiguous)");

    assert_eq!(pre.genes["A"].signs, vec![1]);
    assert_eq!(pre.genes["B"].signs, vec![-1]);
    assert_eq!(pre.genes["F"].signs, vec![-1, 1]);
    assert_eq!(pre.genes["K"].signs, vec![-1, 1]);
}

#[test]
fn toy_preimage_distances_and_witnesses() {
    let pre = ladder::preimage(&toy(), "R", ladder::MAX_HOPS);

    let dist = |g: &str| pre.genes[g].distance;
    assert_eq!(dist("A"), 1);
    assert_eq!(dist("B"), 1);
    assert_eq!(dist("K"), 1); // shortest over signs: the direct -| edge
    assert_eq!(dist("C"), 2);
    assert_eq!(dist("D"), 2);
    assert_eq!(dist("E"), 2);
    assert_eq!(dist("F"), 2);
    assert_eq!(dist("G"), 3);

    // Witnesses are forward paths, gene -> ... -> R.
    assert_eq!(witness_genes(&pre.genes["C"].witnesses[&1]), vec!["A", "R"]);
    assert_eq!(
        witness_genes(&pre.genes["E"].witnesses[&-1]),
        vec!["B", "R"]
    );
    assert_eq!(
        witness_genes(&pre.genes["G"].witnesses[&-1]),
        vec!["C", "A", "R"]
    );
    // F reaches both ways at the same distance, one witness per sign.
    assert_eq!(witness_genes(&pre.genes["F"].witnesses[&1]), vec!["A", "R"]);
    assert_eq!(
        witness_genes(&pre.genes["F"].witnesses[&-1]),
        vec!["B", "R"]
    );
    // K's signs arrive at different distances; each witness is the
    // shortest for its own sign.
    assert_eq!(witness_genes(&pre.genes["K"].witnesses[&-1]), vec!["R"]);
    assert_eq!(witness_genes(&pre.genes["K"].witnesses[&1]), vec!["A", "R"]);

    // The printed chain reads as a forward path.
    assert_eq!(
        ladder::format_witness("G", &pre.genes["G"].witnesses[&-1]),
        "G -> C -> A -> R"
    );
}

#[test]
fn toy_preimage_respects_the_hop_cap() {
    let pre = ladder::preimage(&toy(), "R", 2);
    assert!(!pre.genes.contains_key("G"), "G is 3 hops out, cap is 2");
    assert_eq!(pre.genes.len(), 7);
    // K keeps both signs: its + route is exactly 2 hops.
    assert_eq!(pre.genes["K"].signs, vec![-1, 1]);

    let pre1 = ladder::preimage(&toy(), "R", 1);
    assert_eq!(pre1.genes.len(), 3);
    // At cap 1, K is inhibits only; the + route needs 2 hops.
    assert_eq!(pre1.genes["K"].signs, vec![-1]);
}

#[test]
fn real_graph_stat6_preimage_measured() {
    // Measured from data/edges.json on 2026-12-10 by running the
    // influence command itself; not guessed. The headline is how
    // undiscriminating the set is at the ladder's cap: over half
    // the graph reaches STAT6 within 6 hops, and nearly every gene
    // in the set reaches it with both signs, because some route of
    // each sign parity exists within the budget. The single-sign
    // genes are the ones whose only routes are long (distance 5-6),
    // where the cap bites before a second-sign route appears.
    let adj = ladder::load_graph(&data_dir().join("edges.json")).expect("load filed graph");
    let pre = ladder::preimage(&adj, "STAT6", ladder::MAX_HOPS);
    assert_eq!(pre.genes.len(), 3869);

    let by_distance: Vec<usize> = (1..=ladder::MAX_HOPS)
        .map(|d| pre.genes.values().filter(|g| g.distance == d).count())
        .collect();
    assert_eq!(by_distance, vec![11, 333, 1078, 1624, 667, 156]);

    let (mut act, mut inh, mut both) = (0usize, 0usize, 0usize);
    for g in pre.genes.values() {
        match g.signs.as_slice() {
            [1] => act += 1,
            [-1] => inh += 1,
            _ => both += 1,
        }
    }
    // Measured from data/edges.json with simple-path sign_bfs.
    assert_eq!((act, inh, both), (28, 41, 3800));

    // The demo pair: IL4R reaches STAT6 both ways, shortest 2 hops,
    // and its + witness is the Q1 path itself.
    let il4r = &pre.genes["IL4R"];
    assert_eq!(il4r.signs, vec![-1, 1]);
    assert_eq!(il4r.distance, 2);
    assert_eq!(witness_genes(&il4r.witnesses[&1]), vec!["JAK2", "STAT6"]);
    assert_eq!(il4r.witnesses[&-1].len(), 4);
}

fn toy_provenance(drug_layer: Option<(usize, usize)>) -> Provenance {
    Provenance {
        generated_stamp: "20000101-000000".to_string(),
        tool: "brakecheck-cli 0.1.0".to_string(),
        edge_count: 11,
        gene_count: 11,
        drug_layer,
        tissue: TissueStamp::Absent,
        tool_version: "0.1.0".to_string(),
        git_commit: None,
        edges_sha256: "toyedgeshash".to_string(),
        drug_source: drug_layer.map(|_| DrugSource::MechanismsFile {
            sha256: "toymechhash".to_string(),
        }),
    }
}

fn toy_actions() -> Vec<DrugTargetAction> {
    let action = |drug: &str, target: &str, act: &str, mech: &str| DrugTargetAction {
        drug: drug.to_string(),
        target: target.to_string(),
        action: Some(act.to_string()),
        mechanism: Some(mech.to_string()),
    };
    vec![
        action("DRUGA", "A", "INHIBITOR", "A inhibitor"),
        action("DRUGB", "F", "AGONIST", "F agonist"),
        action("DRUGC", "H", "INHIBITOR", "H inhibitor"),
    ]
}

fn test_dir(tag: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "brakecheck-influence-test-{tag}-{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    dir
}

#[test]
fn toy_artifacts_written_in_distance_order() {
    let pre = ladder::preimage(&toy(), "R", ladder::MAX_HOPS);
    let paths = report::build_drug_paths(&pre, &toy_actions());
    // DRUGA: one path (A is + only); its inhibitor action against a
    // + path nets -1 on R. DRUGB: two paths (F is both signs) with
    // disagreeing net effects. DRUGC: none, H cannot reach R.
    assert_eq!(paths.len(), 3);
    assert_eq!(paths[0].drug, "DRUGA");
    assert_eq!(paths[0].net_effect(), Some(-1));
    let drugb_nets: Vec<Option<i8>> = paths
        .iter()
        .filter(|p| p.drug == "DRUGB")
        .map(|p| p.net_effect())
        .collect();
    assert_eq!(drugb_nets, vec![Some(-1), Some(1)]);

    let dir = test_dir("split");
    let prov = toy_provenance(Some((3, 0)));
    let written = report::write_artifacts(&dir, &pre, Some(&paths), ladder::MAX_HOPS, &prov, None)
        .expect("write artifacts");
    for f in [
        "report.md",
        "paths_genes.tsv",
        "subgraph_paths.html",
        "summary.txt",
        "drugs.md",
        "paths.tsv",
        "subgraph_drugs.html",
        "subgraph_drugs.dot",
        "reproduce.sh",
    ] {
        assert!(dir.join(f).is_file(), "{f} missing");
        assert!(
            written.contains(&f.to_string()),
            "{f} not in returned names"
        );
    }

    // reproduce.sh: the canonical commands for the public layout,
    // with this run's readout and flags.
    let sh = std::fs::read_to_string(dir.join("reproduce.sh")).unwrap();
    assert!(
        sh.contains("cargo install --locked --path crates/brakecheck-cli"),
        "script: {sh}"
    );
    assert!(
        sh.contains("--readout R"),
        "script carries the readout: {sh}"
    );
    assert!(
        sh.contains(&format!("--max-hops {}", ladder::MAX_HOPS)),
        "script carries the hop cap: {sh}"
    );

    // report.md is the gene layer only, with the provenance stamp.
    let md = std::fs::read_to_string(dir.join("report.md")).unwrap();
    let pos = |needle: &str| {
        md.find(needle)
            .unwrap_or_else(|| panic!("{needle} not in report"))
    };
    assert!(pos("## Distance 1") < pos("## Distance 2"));
    assert!(pos("## Distance 2") < pos("## Distance 3"));
    assert!(
        md.contains("- signed network: 11 edges over 11 genes"),
        "stamp counts: {md}"
    );
    assert!(md.contains("- store drug layer: 3 drugs, 0 diseases"));
    assert!(
        md.contains("no tissue data"),
        "absent tissue is stamped: {md}"
    );
    assert!(!md.contains("DRUGA"), "report.md carries no drug layer");
    assert!(md.contains("The drug layer is in drugs.md and paths.tsv."));
    assert!(
        md.trim_end().ends_with(brakecheck::DISCLAIMER),
        "report footer"
    );

    // drugs.md: conflicts view at the top, then groups, then the
    // per-distance detail.
    let drugs = std::fs::read_to_string(dir.join("drugs.md")).unwrap();
    let dpos = |needle: &str| {
        drugs
            .find(needle)
            .unwrap_or_else(|| panic!("{needle} not in drugs.md"))
    };
    assert!(dpos("## Conflicts: drugs that argue both ways") < dpos("## Drugs that push R down"));
    assert!(dpos("## Drugs that push R down") < dpos("## Drugs whose target is at distance 1"));
    assert!(
        dpos("## Drugs whose target is at distance 1")
            < dpos("## Drugs whose target is at distance 2")
    );
    // DRUGB argues both ways; DRUGA is a clean push down.
    let conflicts =
        &drugs[dpos("## Conflicts: drugs that argue both ways")..dpos("## Drugs that push R down")];
    assert!(
        conflicts.contains("DRUGB -> F -> A -> R (nets +1)"),
        "conflicts: {conflicts}"
    );
    assert!(conflicts.contains("DRUGB -> F -> B -> R (nets -1)"));
    // A is a shared gene: DRUGA pushes down through it, DRUGB up.
    assert!(drugs.contains("- A: DRUGA pushes R down through A; DRUGB pushes R up through A."));
    assert!(drugs.contains("DRUGA -> A (action on target: INHIBITOR"));
    assert!(drugs.contains("pushes the readout down"));
    assert!(
        drugs.trim_end().ends_with(brakecheck::DISCLAIMER),
        "drugs footer"
    );

    let tsv = std::fs::read_to_string(dir.join("paths.tsv")).unwrap();
    let rows: Vec<&str> = tsv.lines().collect();
    assert_eq!(rows.len(), 1 + 3, "header plus one row per drug path");
    assert!(
        rows.iter()
            .any(|r| r.starts_with("DRUGA\tA\t") && r.contains("\t-1\tA>R\t+1")),
        "DRUGA row wrong: {rows:?}"
    );

    let genes_tsv = std::fs::read_to_string(dir.join("paths_genes.tsv")).unwrap();
    let grows: Vec<&str> = genes_tsv.lines().collect();
    assert_eq!(grows.len(), 1 + 8, "header plus one row per pre-image gene");
    assert!(
        grows.contains(&"F\t2\tboth signs (ambiguous)\tF>A>R\tF>B>R"),
        "F row wrong: {grows:?}"
    );

    let html = std::fs::read_to_string(dir.join("subgraph_drugs.html")).unwrap();
    assert!(html.contains("<svg"));
    assert!(html.contains("DRUGA") && html.contains("DRUGB"));
    assert!(!html.contains("DRUGC"), "a drug with no path is not drawn");
    assert!(!html.contains("<script") && !html.contains("<link") && !html.contains("src="));

    let paths_html = std::fs::read_to_string(dir.join("subgraph_paths.html")).unwrap();
    assert!(
        paths_html.contains("(9 nodes)"),
        "gene picture states its node count"
    );
    assert!(
        paths_html.contains(">G<") && paths_html.contains(">K<"),
        "all genes drawn"
    );

    let dot = std::fs::read_to_string(dir.join("subgraph_drugs.dot")).unwrap();
    assert!(dot.contains("digraph"));
    assert!(dot.contains("\"DRUGA\" -> \"A\""));
    assert!(dot.contains("arrowhead=tee"), "an inhibits edge is blunt");

    // summary.txt: plain sentences, scoped in the sentence.
    let summary = std::fs::read_to_string(dir.join("summary.txt")).unwrap();
    assert!(
        summary.contains("In the published wiring, DRUGA blocks A."),
        "summary: {summary}"
    );
    assert!(summary.contains("So along this route, DRUGA points R down."));
    assert!(summary.contains("DRUGB points R up") && summary.contains("DRUGB points R down"));
    assert!(
        summary.trim_end().ends_with(brakecheck::DISCLAIMER),
        "summary footer"
    );

    std::fs::remove_dir_all(&dir).ok();
}

fn toy_actions_with_direct() -> Vec<DrugTargetAction> {
    let mut v = toy_actions();
    let action = |drug: &str, target: &str, act: &str, mech: &str| DrugTargetAction {
        drug: drug.to_string(),
        target: target.to_string(),
        action: Some(act.to_string()),
        mechanism: Some(mech.to_string()),
    };
    // DRUGD targets the readout itself, and nothing else.
    v.push(action("DRUGD", "R", "INHIBITOR", "R inhibitor"));
    // DRUGE targets the readout itself AND walks to it via B
    // (INHIBITOR on B; B is {-} to R, so the walked route nets +1
    // while the direct hit nets -1: the two must not merge).
    v.push(action("DRUGE", "R", "INHIBITOR", "R inhibitor"));
    v.push(action("DRUGE", "B", "INHIBITOR", "B inhibitor"));
    v
}

#[test]
fn toy_direct_drug_on_the_readout() {
    let pre = ladder::preimage(&toy(), "R", ladder::MAX_HOPS);
    let paths = report::build_drug_paths(&pre, &toy_actions_with_direct());
    // The toy three, plus DRUGD's one direct path, plus DRUGE's
    // direct and walked paths.
    assert_eq!(paths.len(), 6);

    let drugd: Vec<&report::DrugPath> = paths.iter().filter(|p| p.drug == "DRUGD").collect();
    assert_eq!(drugd.len(), 1, "one direct path for DRUGD: {paths:?}");
    let d = drugd[0];
    assert_eq!(d.target, "R");
    assert_eq!(d.target_distance, 0);
    assert_eq!(d.path_sign, 1, "the direct hop carries the identity sign");
    assert!(d.witness.is_empty(), "no intermediate genes");
    assert_eq!(d.net_effect(), Some(-1), "an inhibitor on R pushes R down");
    assert_eq!(
        d.genes(),
        vec!["R".to_string()],
        "the path is the readout alone"
    );

    let druge: Vec<&report::DrugPath> = paths.iter().filter(|p| p.drug == "DRUGE").collect();
    assert_eq!(druge.len(), 2, "DRUGE is direct and walked: {paths:?}");
    let direct = druge
        .iter()
        .find(|p| p.target_distance == 0)
        .expect("direct path");
    assert_eq!(direct.net_effect(), Some(-1));
    let walked = druge
        .iter()
        .find(|p| p.target_distance == 1)
        .expect("walked path");
    assert_eq!(walked.target, "B");
    assert_eq!(
        walked.net_effect(),
        Some(1),
        "inhibiting an inhibitor nets up"
    );

    let dir = test_dir("direct");
    let prov = toy_provenance(Some((5, 0)));
    report::write_artifacts(&dir, &pre, Some(&paths), ladder::MAX_HOPS, &prov, None)
        .expect("write artifacts");

    // drugs.md: the Direct section leads, before the conflicts
    // view; the counts name the direct drugs distinctly.
    let drugs = std::fs::read_to_string(dir.join("drugs.md")).unwrap();
    let dpos = |needle: &str| {
        drugs
            .find(needle)
            .unwrap_or_else(|| panic!("{needle} not in drugs.md"))
    };
    assert!(
        dpos("## Direct: drugs that target R itself") < dpos("## Conflicts"),
        "direct first"
    );
    assert!(
        drugs.contains("4 drugs in the store target R itself or a gene in its pre-image"),
        "intro counts: {drugs}"
    );
    assert!(
        drugs.contains("2 direct"),
        "intro counts the direct drugs: {drugs}"
    );
    let direct_section =
        &drugs[dpos("## Direct: drugs that target R itself")..dpos("## Conflicts")];
    assert!(
        direct_section.contains("- DRUGD -> R (action on target: INHIBITOR"),
        "direct section: {direct_section}"
    );
    assert!(
        direct_section.contains("pushes the readout down"),
        "direct net effect"
    );
    assert!(
        !direct_section.contains("DRUGD also reaches"),
        "DRUGD has no walked route to cross-reference"
    );
    assert!(
        direct_section.contains("DRUGE also reaches R by 1 walked route; see its group below"),
        "cross-reference for the direct-and-walked drug: {direct_section}"
    );

    // The conflicts grouping covers walked routes only: DRUGE's
    // direct -1 must not merge with its walked +1, so DRUGE is
    // in the Up group, not in the both-ways group; DRUGD (direct
    // only) is in no group at all.
    // Only the both-ways drug list itself: the shared-genes note
    // below it legitimately names DRUGE for its walked route.
    let both_ways =
        &drugs[dpos("## Conflicts: drugs that argue both ways")..dpos("### Shared genes")];
    assert!(both_ways.contains("DRUGB"), "DRUGB still argues both ways");
    assert!(
        !both_ways.contains("DRUGE"),
        "direct effect must not merge: {both_ways}"
    );
    assert!(!both_ways.contains("DRUGD"));
    let up = &drugs[dpos("## Drugs that push R up")..];
    assert!(
        up.contains("DRUGE -> B -> R (nets +1)"),
        "walked group: {up}"
    );
    let down = &drugs[dpos("## Drugs that push R down")..dpos("## Drugs that push R up")];
    assert!(
        !down.contains("DRUGD"),
        "a direct-only drug is in no walked group"
    );

    // paths.tsv: the distance-0 rows lead the table.
    let tsv = std::fs::read_to_string(dir.join("paths.tsv")).unwrap();
    let rows: Vec<&str> = tsv.lines().collect();
    assert_eq!(rows.len(), 1 + 6, "header plus one row per path: {rows:?}");
    assert!(
        rows[1].starts_with("DRUGD\tR\tINHIBITOR\t"),
        "first data row is the direct hit: {}",
        rows[1]
    );
    assert!(
        rows.iter()
            .any(|r| r.starts_with("DRUGD\tR\t") && r.contains("\t0\t+1\t-1\tR")),
        "DRUGD row carries distance 0 and the readout alone as its path: {rows:?}"
    );
    assert!(
        rows.iter()
            .any(|r| r.starts_with("DRUGE\tR\t") && r.contains("\t0\t")),
        "DRUGE has a distance-0 row too: {rows:?}"
    );

    // summary.txt: the first drug sentence is the direct hit.
    let summary = std::fs::read_to_string(dir.join("summary.txt")).unwrap();
    assert!(
        summary.contains("In the published wiring, DRUGD blocks R itself."),
        "summary: {summary}"
    );
    assert!(
        summary.contains("In the published wiring, DRUGE blocks R itself."),
        "summary: {summary}"
    );
    assert!(
        summary.find("DRUGD blocks R itself").unwrap() < summary.find("DRUGA blocks A").unwrap(),
        "direct routes come first in the summary"
    );

    // The drug pictures draw the direct drugs, with an edge
    // straight into the readout.
    let dot = std::fs::read_to_string(dir.join("subgraph_drugs.dot")).unwrap();
    assert!(dot.contains("\"DRUGD\" -> \"R\""), "dot: {dot}");
    assert!(dot.contains("\"DRUGE\" -> \"R\""), "dot: {dot}");
    let html = std::fs::read_to_string(dir.join("subgraph_drugs.html")).unwrap();
    assert!(
        html.contains("DRUGD") && html.contains("DRUGE"),
        "html draws the direct drugs"
    );

    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn toy_no_drugs_writes_gene_artifacts_only() {
    let pre = ladder::preimage(&toy(), "R", ladder::MAX_HOPS);
    let dir = test_dir("nodrugs");
    let prov = toy_provenance(None);
    let written = report::write_artifacts(&dir, &pre, None, ladder::MAX_HOPS, &prov, None)
        .expect("write artifacts");
    for f in [
        "report.md",
        "paths_genes.tsv",
        "subgraph_paths.html",
        "summary.txt",
        "reproduce.sh",
    ] {
        assert!(dir.join(f).is_file(), "{f} missing");
        assert!(written.contains(&f.to_string()));
    }
    for f in [
        "drugs.md",
        "paths.tsv",
        "subgraph_drugs.html",
        "subgraph_drugs.dot",
    ] {
        assert!(
            !dir.join(f).exists(),
            "{f} must not be written under --no-drugs"
        );
    }

    // The no-drugs script: --no-drugs on the analysis line, no
    // store to rebuild, no drug-layer pins; the edges stay pinned.
    let sh = std::fs::read_to_string(dir.join("reproduce.sh")).unwrap();
    assert!(sh.contains("--no-drugs"), "script: {sh}");
    assert!(
        !sh.lines().any(|l| l == "brakecheck-cli load"),
        "no load step without a drug layer: {sh}"
    );
    assert!(!sh.contains("MECHANISMS_SHA256"), "no drug pins: {sh}");
    assert!(
        sh.contains("EDGES_SHA256=\"toyedgeshash\""),
        "edges pinned: {sh}"
    );
    let md = std::fs::read_to_string(dir.join("report.md")).unwrap();
    assert!(md.contains("- store drug layer: no drug layer (--no-drugs)"));
    assert!(md.contains("No drug layer was computed (--no-drugs)"));

    // Under --no-drugs the summary tells the top gene routes.
    let summary = std::fs::read_to_string(dir.join("summary.txt")).unwrap();
    assert!(
        summary.contains("In the published wiring, A switches on R."),
        "summary: {summary}"
    );
    assert!(summary.contains("In the published wiring, K switches off R."));
    assert!(summary.contains("In the published wiring, K switches on A, and A switches on R."));

    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn toy_tissue_completeness_groups_and_filter() {
    let mut map = std::collections::BTreeMap::new();
    let put = |map: &mut std::collections::BTreeMap<String, Vec<String>>,
               gene: &str,
               tissues: &[&str]| {
        map.insert(
            gene.to_string(),
            tissues.iter().map(|t| t.to_string()).collect(),
        );
    };
    put(&mut map, "A", &["liver"]);
    put(&mut map, "B", &["liver", "lung"]);
    put(&mut map, "C", &["liver"]);
    put(&mut map, "D", &["liver"]);
    put(&mut map, "E", &["lung"]);
    put(&mut map, "F", &["lung"]);
    put(&mut map, "G", &["liver"]);
    put(&mut map, "K", &["liver", "lung"]);
    put(&mut map, "R", &["liver", "lung"]);
    let tissues = TissueMap::from_map(map);

    // The JSON shape parses to the same map; tissue names match
    // case-insensitively and come back in the sidecar's spelling.
    let parsed = TissueMap::from_json(br#"{"A": ["liver"], "R": ["liver", "lung"]}"#)
        .expect("parse sidecar");
    assert_eq!(parsed.tissues_of("A").join(","), "liver");
    assert_eq!(tissues.canonical_tissue("LIVER").as_deref(), Some("liver"));
    assert_eq!(tissues.canonical_tissue("spleen"), None);

    let pre = ladder::preimage(&toy(), "R", ladder::MAX_HOPS);
    let paths = report::build_drug_paths(&pre, &toy_actions());
    // DRUGA's route A -> R is complete in liver only. DRUGB via B
    // is complete in lung; DRUGB via A is complete nowhere (F is
    // lung-only, A is liver-only).
    let druga = paths.iter().find(|p| p.drug == "DRUGA").unwrap();
    assert_eq!(tissues.complete_tissues(&druga.genes()).join(","), "liver");

    let dir = test_dir("tissue");
    let mut prov = toy_provenance(Some((3, 0)));
    prov.tissue = TissueStamp::Present {
        genes: 9,
        tissues: 2,
        filter: None,
    };
    report::write_artifacts(
        &dir,
        &pre,
        Some(&paths),
        ladder::MAX_HOPS,
        &prov,
        Some(&tissues),
    )
    .expect("write artifacts");

    let md = std::fs::read_to_string(dir.join("report.md")).unwrap();
    assert!(
        md.contains("present: 9 expressed genes/complexes across 2 tissues"),
        "stamp: {md}"
    );

    let drugs = std::fs::read_to_string(dir.join("drugs.md")).unwrap();
    assert!(
        drugs.contains("tissue-complete in: liver"),
        "drugs.md: {drugs}"
    );
    assert!(drugs.contains("tissue-complete in: lung"));
    assert!(drugs.contains("tissue-complete in: no tissue in the sidecar"));
    let by_tissue = &drugs[drugs.find("## Drug paths grouped by tissue").unwrap()..];
    let liver =
        &by_tissue[by_tissue.find("### liver").unwrap()..by_tissue.find("### lung").unwrap()];
    assert!(liver.contains("DRUGA"), "liver group: {liver}");
    let lung = &by_tissue[by_tissue.find("### lung").unwrap()..];
    assert!(lung.contains("DRUGB"), "lung group: {lung}");

    let summary = std::fs::read_to_string(dir.join("summary.txt")).unwrap();
    assert!(
        summary.contains("Every gene on this route is expressed in liver."),
        "summary: {summary}"
    );
    assert!(summary.contains("Every gene on this route is expressed in lung."));
    assert!(summary.contains("No single tissue expresses every gene on this route."));

    // The --tissue filter: only liver-expressed genes count.
    // E (lung only) and F (lung only) fall out of the pre-image.
    let keep = tissues.genes_in_tissue("liver");
    let filtered = ladder::filter_genes(&toy(), &|g: &str| keep.contains(g));
    let pre_liver = ladder::preimage(&filtered, "R", ladder::MAX_HOPS);
    let names: Vec<&str> = pre_liver.genes.keys().map(String::as_str).collect();
    assert_eq!(
        names,
        ["A", "B", "C", "D", "G", "K"],
        "liver pre-image: {names:?}"
    );
    assert_eq!(pre_liver.genes["G"].distance, 3);

    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn toy_manifest_lists_and_hashes_the_artifacts() {
    let pre = ladder::preimage(&toy(), "R", ladder::MAX_HOPS);
    let paths = report::build_drug_paths(&pre, &toy_actions());
    let dir = test_dir("manifest");
    let prov = toy_provenance(Some((3, 0)));
    let written = report::write_artifacts(&dir, &pre, Some(&paths), ladder::MAX_HOPS, &prov, None)
        .expect("write artifacts");
    let artifacts = manifest::hash_artifacts(&dir, &written).expect("hash artifacts");
    let doc = manifest::Manifest {
        tool: manifest::ToolInfo {
            name: "brakecheck-cli".to_string(),
            version: "0.1.0".to_string(),
            git_commit: None,
        },
        run: manifest::RunInfo {
            timestamp: "20000101-000000".to_string(),
            readout: "R".to_string(),
            max_hops: ladder::MAX_HOPS,
            tissue: None,
            no_drugs: false,
            command_line: "brakecheck-cli influence --readout R".to_string(),
        },
        inputs: manifest::Inputs {
            edges: manifest::EdgesInput {
                path: "data/edges.json".to_string(),
                sha256: manifest::sha256_hex(b"toy"),
                source_file_sha256: None,
                edges: 11,
                genes: 11,
            },
            store: Some(manifest::StoreInput {
                path: "store".to_string(),
                drugs: 3,
                diseases: 0,
            }),
            mechanisms: None,
            tissue_sidecar: None,
            warnings_sidecar: None,
        },
        artifacts,
    };
    manifest::write_manifest(&dir, &doc).expect("write manifest");

    let text = std::fs::read_to_string(dir.join("manifest.json")).unwrap();
    let parsed: serde_json::Value = serde_json::from_str(&text).expect("manifest parses");
    assert_eq!(parsed["tool"]["name"], "brakecheck-cli");
    assert_eq!(parsed["tool"]["git_commit"], serde_json::Value::Null);
    assert_eq!(parsed["run"]["readout"], "R");
    assert_eq!(parsed["inputs"]["edges"]["edges"], 11);
    assert_eq!(parsed["inputs"]["mechanisms"], serde_json::Value::Null);

    let listed = parsed["artifacts"].as_object().unwrap();
    assert!(
        !listed.contains_key("manifest.json"),
        "the manifest does not hash itself"
    );
    assert!(
        listed.contains_key("reproduce.sh"),
        "reproduce.sh is a hashed artifact"
    );
    assert_eq!(listed.len(), written.len());
    for name in &written {
        let bytes = std::fs::read(dir.join(name)).unwrap();
        assert_eq!(
            listed[name]["sha256"],
            manifest::sha256_hex(&bytes),
            "{name} hash in manifest must match the file written"
        );
        assert_eq!(listed[name]["bytes"].as_u64(), Some(bytes.len() as u64));
    }

    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn toy_reproduce_script_pins_versions_and_carries_flags() {
    let pre = ladder::preimage(&toy(), "R", ladder::MAX_HOPS);

    let prov = toy_provenance(Some((3, 0)));
    let sh = report::reproduce_script(&pre, ladder::MAX_HOPS, &prov);
    // Header: what it reproduces, the readout, the run stamp.
    assert!(sh.starts_with("#!/bin/sh"), "script: {sh}");
    assert!(
        sh.contains("who can reach R?"),
        "header names the readout: {sh}"
    );
    assert!(
        sh.contains("20000101-000000"),
        "header carries the run stamp: {sh}"
    );
    // Pins block, with this run's values.
    assert!(sh.contains("TOOL_VERSION=\"0.1.0\""), "tool pin: {sh}");
    assert!(
        sh.contains("# TOOL_COMMIT: not recorded"),
        "a null commit is emitted as a comment: {sh}"
    );
    assert!(
        sh.contains("EDGES_SHA256=\"toyedgeshash\""),
        "edges pin: {sh}"
    );
    assert!(
        sh.contains("MECHANISMS_SHA256=\"toymechhash\""),
        "mechanisms pin: {sh}"
    );
    assert!(
        sh.contains("no immutable release"),
        "the pins say the hash is the lock: {sh}"
    );
    // Canonical commands for the public layout (portable sha256_file + isolated ./store-repro).
    assert!(
        sh.contains("cargo install --locked --path crates/brakecheck-cli"),
        "install: {sh}"
    );
    assert!(
        sh.contains("brakecheck-cli --store ./store-repro load"),
        "isolated load step: {sh}"
    );
    assert!(
        sh.contains("3 drugs and 0 diseases"),
        "store counts named: {sh}"
    );
    // Portable sha256 helper works on both Linux and macOS, and verifies BEFORE rebuilding.
    assert!(sh.contains("sha256_file()"), "portable sha256 helper: {sh}");
    assert!(
        sh.contains("sha256_file data/edges.json"),
        "edges rehashed: {sh}"
    );
    assert!(
        sh.contains("sha256_file data/opentargets_drug_mechanisms.json"),
        "mechanisms rehashed: {sh}"
    );
    assert!(sh.contains("SOURCE DATA HAS MOVED"), "mismatch line: {sh}");
    assert!(
        sh.contains("the reproduction will differ"),
        "mismatch line says the consequence: {sh}"
    );
    assert!(sh.contains("exit 1"), "mismatch exits non-zero: {sh}");
    let verify = sh.find("SOURCE DATA HAS MOVED").unwrap();
    let load_pos = sh
        .find("brakecheck-cli --store ./store-repro load")
        .unwrap();
    let analysis = sh
        .find("brakecheck-cli --store ./store-repro influence")
        .unwrap();
    assert!(
        verify < load_pos && load_pos < analysis,
        "hash verify runs before load & analysis"
    );
    let cmd = sh
        .lines()
        .find(|l| l.starts_with("brakecheck-cli --store ./store-repro influence"))
        .unwrap();
    assert_eq!(
        cmd,
        format!(
            "brakecheck-cli --store ./store-repro influence --readout R --max-hops {}",
            ladder::MAX_HOPS
        )
    );
    assert!(sh.contains("Final check"), "closing note: {sh}");
    assert!(
        sh.contains("byte for byte"),
        "closing note clarifies deterministic files: {sh}"
    );

    // A recorded commit is pinned as a value, not a comment.
    let mut prov2 = toy_provenance(Some((3, 0)));
    prov2.git_commit = Some("abc1234".to_string());
    let sh2 = report::reproduce_script(&pre, ladder::MAX_HOPS, &prov2);
    assert!(sh2.contains("TOOL_COMMIT=\"abc1234\""), "commit pin: {sh2}");
    assert!(
        !sh2.contains("# TOOL_COMMIT: not recorded"),
        "commit pin: {sh2}"
    );

    // An Open Targets release source pins OT_RELEASE instead of a mechanisms hash.
    let mut prov3 = toy_provenance(Some((3, 0)));
    prov3.drug_source = Some(DrugSource::Release("26.12".to_string()));
    let sh3 = report::reproduce_script(&pre, ladder::MAX_HOPS, &prov3);
    assert!(sh3.contains("OT_RELEASE=\"26.12\""), "release pin: {sh3}");
    assert!(!sh3.contains("MECHANISMS_SHA256"), "release pin: {sh3}");
    assert!(!sh3.contains("sha256_file data/opentargets_drug_mechanisms.json"));

    // A tissue-filtered run carries the flag, properly quoted if it contains spaces.
    let mut prov4 = toy_provenance(Some((3, 0)));
    prov4.tissue = TissueStamp::Present {
        genes: 9,
        tissues: 2,
        filter: Some("Skin - Not Sun Exposed (Suprapubic)".to_string()),
    };
    let sh4 = report::reproduce_script(&pre, ladder::MAX_HOPS, &prov4);
    assert!(
        sh4.contains("--tissue 'Skin - Not Sun Exposed (Suprapubic)'"),
        "quoted tissue flag: {sh4}"
    );

    // Full-layer source pins opentargets_mechanisms_full.json and diseases_full.json.
    let mut prov5 = toy_provenance(Some((7464, 1074)));
    prov5.drug_source = Some(DrugSource::FullMechanismsFile {
        sha256: "fullmechhash".to_string(),
    });
    let sh5 = report::reproduce_script(&pre, ladder::MAX_HOPS, &prov5);
    assert!(
        sh5.contains("opentargets_mechanisms_full.json"),
        "full mech pin: {sh5}"
    );
    assert!(
        sh5.contains("opentargets_diseases_full.json"),
        "full disease flag: {sh5}"
    );
}

#[test]
fn action_sign_handles_inverse_agonists_and_all_ot_classes() {
    // Critical pharmacology regression: INVERSE AGONIST suppresses target (-1), never +1.
    assert_eq!(report::action_sign(Some("INVERSE AGONIST")), -1);
    assert_eq!(report::action_sign(Some("INHIBITOR")), -1);
    assert_eq!(report::action_sign(Some("ANTAGONIST")), -1);
    assert_eq!(report::action_sign(Some("ALLOSTERIC ANTAGONIST")), -1);
    assert_eq!(report::action_sign(Some("BLOCKER")), -1);
    assert_eq!(
        report::action_sign(Some("NEGATIVE ALLOSTERIC MODULATOR")),
        -1
    );
    assert_eq!(report::action_sign(Some("NEGATIVE MODULATOR")), -1);
    assert_eq!(
        report::action_sign(Some("GENE EDITING NEGATIVE MODULATOR")),
        -1
    );
    assert_eq!(report::action_sign(Some("DEGRADER")), -1);
    assert_eq!(report::action_sign(Some("DISRUPTING AGENT")), -1);
    assert_eq!(report::action_sign(Some("PROTEOLYTIC ENZYME")), -1);
    assert_eq!(report::action_sign(Some("HYDROLYTIC ENZYME")), -1);

    assert_eq!(report::action_sign(Some("AGONIST")), 1);
    assert_eq!(report::action_sign(Some("PARTIAL AGONIST")), 1);
    assert_eq!(report::action_sign(Some("ACTIVATOR")), 1);
    assert_eq!(
        report::action_sign(Some("POSITIVE ALLOSTERIC MODULATOR")),
        1
    );
    assert_eq!(report::action_sign(Some("POSITIVE MODULATOR")), 1);
    assert_eq!(report::action_sign(Some("OPENER")), 1);
    assert_eq!(report::action_sign(Some("EXOGENOUS PROTEIN")), 1);
    assert_eq!(report::action_sign(Some("EXOGENOUS GENE")), 1);

    assert_eq!(report::action_sign(Some("BINDING AGENT")), 0);
    assert_eq!(report::action_sign(Some("MODULATOR")), 0);
    assert_eq!(report::action_sign(Some("OTHER")), 0);
    assert_eq!(report::action_sign(None), 0);
}

#[test]
fn drugs_markdown_surfaces_safety_warnings() {
    let pre = ladder::preimage(&toy(), "R", ladder::MAX_HOPS);
    let paths = report::build_drug_paths(&pre, &toy_actions_with_direct());
    let prov = toy_provenance(Some((5, 0)));

    let mut warnings = std::collections::BTreeMap::new();
    warnings.insert(
        "DRUGD".to_string(),
        vec![brakecheck::warnings::DrugWarning {
            warning_type: Some("Withdrawn".into()),
            description: Some("severe rhabdomyolysis".into()),
            toxicity_class: Some("musculoskeletal toxicity".into()),
            country: Some("Worldwide".into()),
            efo_term: None,
            efo_id: None,
            year: Some(2001),
            references: Vec::new(),
        }],
    );

    let md = report::drugs_markdown_with_warnings(
        &pre,
        &paths,
        ladder::MAX_HOPS,
        &prov,
        None,
        Some(&warnings),
    );
    assert!(
        md.contains("DRUGD [WITHDRAWN] -> R"),
        "inline badge missing:\n{md}"
    );
    assert!(
        md.contains("## Safety warnings"),
        "summary section missing:\n{md}"
    );
    assert!(
        md.contains("severe rhabdomyolysis"),
        "warning detail missing:\n{md}"
    );
}

#[test]
fn unknown_action_direction_draws_neutral_dot_not_activating_arrow() {
    let pre = ladder::preimage(&toy(), "R", ladder::MAX_HOPS);
    let actions = vec![DrugTargetAction {
        drug: "BINDERX".to_string(),
        target: "A".to_string(),
        action: Some("BINDING AGENT".to_string()),
        mechanism: Some("A binder".to_string()),
    }];
    let paths = report::build_drug_paths(&pre, &actions);
    let dot = report::subgraph_drugs_dot(&pre, &paths);
    assert!(
        dot.contains("\"BINDERX\" -> \"A\" [arrowhead=odot"),
        "unknown-direction drug must use arrowhead=odot in DOT:\n{dot}"
    );
    let html = report::subgraph_drugs_html(&pre, &paths);
    assert!(
        html.contains("marker-end=\"url(#dot)\""),
        "unknown-direction drug must use #dot marker in SVG:\n{html}"
    );
}

#[test]
fn ranked_stat6_influence_surfaces_ruxolitinib_and_dupilumab_and_is_deterministic() {
    let store_path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../store");
    if !store_path.exists() {
        return;
    }
    let db = brakecheck::store::open_store_read_only(&store_path).expect("open store");
    let mut conn = db.connect().expect("connect");
    let (adj, weights) = ladder::load_graph_from_store(&mut conn).expect("load graph");
    let actions = brakecheck::queries::all_drug_target_actions(&mut conn).expect("actions");
    let warnings = brakecheck::queries::all_drug_warnings_from_store(&mut conn).expect("warnings");

    // Two runs over the same graph must produce byte-for-byte identical deterministic artifacts.
    let pre1 = ladder::preimage(&adj, "STAT6", ladder::MAX_HOPS);
    let pre2 = ladder::preimage(&adj, "STAT6", ladder::MAX_HOPS);
    assert_eq!(
        report::paths_genes_tsv(&pre1),
        report::paths_genes_tsv(&pre2),
        "paths_genes.tsv must be deterministic"
    );

    let paths1 = report::build_drug_paths(&pre1, &actions);
    let paths2 = report::build_drug_paths(&pre2, &actions);
    assert_eq!(
        report::paths_tsv(&paths1),
        report::paths_tsv(&paths2),
        "paths.tsv must be deterministic"
    );

    // Ranking puts 1-hop JAK2 inhibitor RUXOLITINIB and 2-hop IL4R antagonist DUPILUMAB
    // in horizon_dominant_down instead of dumping all 4,673 drugs into "conflicts".
    let summary = report::summarize_influence(
        &pre1,
        &paths1,
        ladder::MAX_HOPS,
        None,
        &weights,
        Some(&warnings),
        500,
    );
    let rux = summary
        .horizon_dominant_down
        .iter()
        .find(|r| r.drug == "RUXOLITINIB")
        .expect("RUXOLITINIB must rank in horizon_dominant_down on STAT6");
    assert_eq!(rux.shortest_hops, 1);
    assert_eq!(rux.margin, Some(2));
    assert!(rux
        .warning_badge
        .as_deref()
        .unwrap_or("")
        .contains("BLACK BOX"));

    let dupi = summary
        .horizon_dominant_down
        .iter()
        .find(|r| r.drug == "DUPILUMAB")
        .expect("DUPILUMAB must rank in horizon_dominant_down on STAT6");
    assert_eq!(dupi.shortest_hops, 2);
    assert_eq!(dupi.margin, Some(2));
    assert!(dupi.warning_badge.is_none());

    // Compact drugs.md must stay readable (< 500 KB, not 71 MB).
    let prov = toy_provenance(Some((7464, 1074)));
    let md = report::drugs_markdown_full(
        &pre1,
        &paths1,
        ladder::MAX_HOPS,
        &prov,
        None,
        Some(&warnings),
        &weights,
    );
    assert!(
        md.len() < 512 * 1024,
        "compact drugs.md exceeded 512 KB: {} bytes",
        md.len()
    );
}

#[test]
fn glp1r_direct_hits_respect_tissue_expression_filter() {
    let store_path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../store");
    if !store_path.exists() {
        return;
    }
    let db = brakecheck::store::open_store_read_only(&store_path).expect("open store");
    let mut conn = db.connect().expect("connect");
    let (full_adj, _) = ladder::load_graph_from_store(&mut conn).expect("load graph");
    let actions = brakecheck::queries::all_drug_target_actions(&mut conn).expect("actions");
    let tmap = brakecheck::queries::tissue_map_from_store(&mut conn)
        .expect("tissues")
        .expect("tissue map present");

    // Negative control: GLP1R has no filed GTEx expression edge in Adipose - Subcutaneous.
    let adip_keep = tmap.genes_in_tissue("Adipose - Subcutaneous");
    assert!(!adip_keep.contains("GLP1R"));
    let adip_adj = ladder::filter_genes(&full_adj, &|g| adip_keep.contains(g));
    let adip_pre = ladder::preimage(&adip_adj, "GLP1R", 1);
    let adip_paths =
        report::build_drug_paths_filtered(&adip_pre, &actions, adip_keep.contains("GLP1R"));
    assert!(
        adip_paths.is_empty(),
        "GLP1R direct hits must not bypass tissue filter in Adipose - Subcutaneous: {}",
        adip_paths.len()
    );

    // Positive control: GLP1R IS expressed in Heart - Atrial Appendage -> 38 direct hits.
    let heart_keep = tmap.genes_in_tissue("Heart - Atrial Appendage");
    assert!(heart_keep.contains("GLP1R"));
    let heart_adj = ladder::filter_genes(&full_adj, &|g| heart_keep.contains(g));
    let heart_pre = ladder::preimage(&heart_adj, "GLP1R", 1);
    let heart_paths =
        report::build_drug_paths_filtered(&heart_pre, &actions, heart_keep.contains("GLP1R"));
    let direct_drugs: std::collections::BTreeSet<&str> = heart_paths
        .iter()
        .filter(|p| p.target_distance == 0)
        .map(|p| p.drug.as_str())
        .collect();
    assert!(
        direct_drugs.contains("SEMAGLUTIDE") && direct_drugs.len() >= 35,
        "expected GLP1R direct hits in Heart - Atrial Appendage, got {}",
        direct_drugs.len()
    );
}
