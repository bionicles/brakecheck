//! Name resolution, strict safety guarantees, variadic flags, and JSON modes.

use std::path::PathBuf;
use std::process::{Command, Output};

fn data_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../data")
}

fn shipped_store_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../store")
}

/// RAII temp directory cleanup so integration tests never leak stores in /tmp.
struct TempDir(PathBuf);

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// Load a fresh demo store in a unique temp dir (using `--no-enrich` for fast tests;
/// full enriched store tests run separately against the shipped `store/`).
fn loaded_store(test: &str) -> (Vec<String>, TempDir) {
    let bin = env!("CARGO_BIN_EXE_brakecheck-cli");
    let store_dir = std::env::temp_dir().join(format!(
        "brakecheck-find-test-{test}-{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&store_dir);
    let base: Vec<String> = vec![
        "--store".into(),
        store_dir.to_str().unwrap().into(),
        "--edges".into(),
        data_dir().join("edges.json").to_str().unwrap().into(),
    ];
    let load = Command::new(bin)
        .args(&base)
        .args([
            "load",
            "--mechanisms",
            data_dir()
                .join("opentargets_drug_mechanisms.json")
                .to_str()
                .unwrap(),
            "--no-enrich",
        ])
        .output()
        .expect("run load");
    assert!(
        load.status.success(),
        "load failed: {}",
        String::from_utf8_lossy(&load.stderr)
    );
    (base, TempDir(store_dir))
}

fn run(base: &[String], args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_brakecheck-cli"))
        .args(base)
        .args(args)
        .output()
        .expect("run brakecheck-cli")
}

fn stdout(out: &Output) -> String {
    String::from_utf8_lossy(&out.stdout).into_owned()
}

fn stderr(out: &Output) -> String {
    String::from_utf8_lossy(&out.stderr).into_owned()
}

#[test]
fn find_trade_name_resolves_to_its_drug() {
    let (base, _store) = loaded_store("trade-name");
    let out = run(&base, &["find", "Dupixent"]);
    assert!(out.status.success(), "find failed: {}", stderr(&out));
    let text = stdout(&out);
    assert!(
        text.contains("DUPILUMAB  drug  CHEMBL2108675  (via alias: Dupixent)"),
        "unexpected find output:\n{text}"
    );
}

#[test]
fn find_previous_gene_symbol_resolves() {
    let (base, _store) = loaded_store("prev-symbol");
    let out = run(&base, &["find", "ERBB1"]);
    assert!(out.status.success(), "find failed: {}", stderr(&out));
    let text = stdout(&out);
    assert!(
        text.contains("EGFR  gene") && text.contains("(via alias: ERBB1)"),
        "unexpected find output:\n{text}"
    );
}

#[test]
fn find_no_match_prints_closest_and_fails() {
    let (base, _store) = loaded_store("no-match");
    let out = run(&base, &["find", "ZZZQQQ"]);
    assert!(!out.status.success(), "find must fail on no match");
    let text = stdout(&out);
    assert!(
        text.contains("no exact match; closest:"),
        "unexpected find output:\n{text}"
    );
}

#[test]
fn check_trade_name_resolves_and_records_resolution_in_json() {
    let (base, _store) = loaded_store("check-trade");
    let out = run(&base, &["check", "--drug", "Dupixent", "--no-write"]);
    assert!(out.status.success(), "check failed: {}", stderr(&out));
    let text = stdout(&out);
    assert!(
        text.contains("resolved 'Dupixent' to DUPILUMAB (drug, via alias: Dupixent)"),
        "missing resolution line:\n{text}"
    );
    assert!(
        text.contains("=== BrakeCheck: DUPILUMAB -> STAT6 ==="),
        "missing check header:\n{text}"
    );

    // JSON output carries the exact alias resolution audit trail.
    let j = run(
        &base,
        &["check", "--drug", "Dupixent", "--no-write", "--json"],
    );
    assert!(j.status.success(), "check --json failed: {}", stderr(&j));
    let v: serde_json::Value = serde_json::from_str(&stdout(&j)).expect("valid JSON");
    assert_eq!(v["drug"], "DUPILUMAB");
    assert_eq!(v["resolutions"][0]["input"], "Dupixent");
    assert_eq!(v["resolutions"][0]["canonical"], "DUPILUMAB");
    assert_eq!(v["resolutions"][0]["via_alias"], "Dupixent");
}

#[test]
fn check_typo_refuses_silent_substitution_and_suggests_match() {
    let (base, _store) = loaded_store("check-typo");
    let out = run(&base, &["check", "--drug", "DUPILUMABB", "--no-write"]);
    assert!(
        !out.status.success(),
        "fuzzy typo must never silently substitute and succeed"
    );
    let err = stderr(&out);
    assert!(
        err.contains("will not auto-substitute") && err.contains("DUPILUMAB"),
        "expected refusal with DUPILUMAB suggestion:\n{err}"
    );
}

#[test]
fn check_shipped_store_refuses_cysteine_igfbp2_and_notagene_swaps() {
    let store_path = shipped_store_dir();
    if !store_path.exists() {
        return;
    }
    let base = vec![
        "--store".to_string(),
        store_path.to_str().unwrap().to_string(),
    ];

    // CYSTEINE must NEVER silently run as OXYBUTYNIN!
    let cys = run(
        &base,
        &["check", "--drug", "CYSTEINE", "--readout", "STAT6"],
    );
    assert!(!cys.status.success(), "CYSTEINE must fail cleanly");
    assert!(stderr(&cys).contains("will not auto-substitute"));

    // IGFBP2 must NEVER silently run as MIIP!
    let igf = run(
        &base,
        &["check", "--drug", "DUPILUMAB", "--readout", "IGFBP2"],
    );
    assert!(!igf.status.success(), "IGFBP2 must fail cleanly");
    assert!(stderr(&igf).contains("will not auto-substitute"));

    // NOTAGENE must suggest genes, NEVER unrelated drugs!
    let ng = run(
        &base,
        &["check", "--drug", "DUPILUMAB", "--readout", "NOTAGENE"],
    );
    assert!(!ng.status.success(), "NOTAGENE must fail cleanly");
    let ng_err = stderr(&ng);
    assert!(
        ng_err.contains("closest genes in the store") && !ng_err.contains("(drug)"),
        "missing gene fallback must only suggest genes:\n{ng_err}"
    );

    // Exact brand alias Ozempic still resolves cleanly from embedded Relate aliases!
    let oz = run(
        &base,
        &["check", "--drug", "Ozempic", "--readout", "GLP1R", "--json"],
    );
    assert!(oz.status.success(), "Ozempic failed: {}", stderr(&oz));
    let v: serde_json::Value = serde_json::from_str(&stdout(&oz)).expect("valid JSON");
    assert_eq!(v["drug"], "SEMAGLUTIDE");
    assert_eq!(v["resolutions"][0]["input"], "Ozempic");
    assert_eq!(v["direct_action_sign"], 1);
    assert!(v["ladder"].is_null());
}

#[test]
fn check_ambiguous_fragment_lists_candidates_and_runs_nothing() {
    let (base, _store) = loaded_store("check-ambiguous");
    let out = run(&base, &["check", "--drug", "TINIB", "--no-write"]);
    assert!(!out.status.success(), "ambiguous input must fail");
    let err = stderr(&out);
    assert!(
        err.contains("ambiguous") && err.contains("AFATINIB") && err.contains("OSIMERTINIB"),
        "error must list the candidates:\n{err}"
    );
    assert!(
        !stdout(&out).contains("=== BrakeCheck:"),
        "nothing may run on an ambiguous input"
    );
}

#[test]
fn check_gene_symbol_as_drug_surfaces_the_category_error() {
    let (base, _store) = loaded_store("check-category");
    let out = run(&base, &["check", "--drug", "STAT6", "--no-write"]);
    assert!(!out.status.success(), "a gene as --drug must fail");
    let err = stderr(&out);
    assert!(
        err.contains("no drug matches 'STAT6'") && err.contains("STAT6 (gene)"),
        "error must surface the gene candidate:\n{err}"
    );
}

#[test]
fn variadic_check_runs_every_pair() {
    let (base, _store) = loaded_store("check-variadic");
    let out = run(
        &base,
        &[
            "check",
            "--drug",
            "DUPILUMAB",
            "--drug",
            "GEFITINIB",
            "--readout",
            "STAT6",
            "--no-write",
        ],
    );
    assert!(out.status.success(), "check failed: {}", stderr(&out));
    let text = stdout(&out);
    assert!(
        text.contains("=== BrakeCheck: DUPILUMAB -> STAT6 ==="),
        "first pair missing:\n{text}"
    );
    assert!(
        text.contains("=== BrakeCheck: GEFITINIB -> STAT6 ==="),
        "second pair missing:\n{text}"
    );
}

#[test]
fn variadic_influence_writes_one_folder_per_readout() {
    let (base, _store) = loaded_store("influence-variadic");
    let out_dir = std::env::temp_dir().join(format!(
        "brakecheck-find-test-influence-out-{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&out_dir);
    let out = run(
        &base,
        &[
            "influence",
            "--readout",
            "STAT6",
            "--readout",
            "ERBB1",
            "--no-drugs",
            "--out",
            out_dir.to_str().unwrap(),
        ],
    );
    assert!(out.status.success(), "influence failed: {}", stderr(&out));
    let text = stdout(&out);
    assert!(
        text.contains("resolved 'ERBB1' to EGFR (gene, via alias: ERBB1)"),
        "missing resolution line:\n{text}"
    );
    let mut folders: Vec<String> = std::fs::read_dir(&out_dir)
        .expect("read out dir")
        .filter_map(|e| e.ok())
        .map(|e| e.file_name().to_string_lossy().into_owned())
        .collect();
    folders.sort();
    assert_eq!(folders.len(), 2, "one folder per readout: {folders:?}");
    assert!(folders[0].starts_with("influence-EGFR-"), "{folders:?}");
    assert!(folders[1].starts_with("influence-STAT6-"), "{folders:?}");
    for f in &folders {
        assert!(
            out_dir.join(f).join("manifest.json").is_file(),
            "folder {f} must carry its manifest"
        );
    }
    let _ = std::fs::remove_dir_all(&out_dir);
}

#[test]
fn check_handles_multi_target_one_hop_and_direct_zero_hop() {
    let (base, _store) = loaded_store("edge-cases");

    // Multi-target 1-hop: AFATINIB -> EGFR -> STAT3.
    let af = run(
        &base,
        &[
            "check",
            "--drug",
            "AFATINIB",
            "--readout",
            "STAT3",
            "--no-write",
        ],
    );
    assert!(
        af.status.success(),
        "AFATINIB/STAT3 failed: {}",
        stderr(&af)
    );
    let af_out = stdout(&af);
    assert!(
        af_out.contains("EGFR -ACTIVATES"),
        "expected 1-hop EGFR route:\n{af_out}"
    );

    // Direct 0-hop: GEFITINIB directly targets EGFR (skips redundant sign propagation).
    let dir = run(
        &base,
        &[
            "check",
            "--drug",
            "GEFITINIB",
            "--readout",
            "EGFR",
            "--no-write",
        ],
    );
    assert!(
        dir.status.success(),
        "GEFITINIB/EGFR failed: {}",
        stderr(&dir)
    );
    let dir_out = stdout(&dir);
    assert!(
        dir_out.contains("EGFR (direct target)"),
        "expected direct hit:\n{dir_out}"
    );
    assert!(
        dir_out.contains("DIRECT TARGET ACTION (0 hops"),
        "expected direct-target action summary:\n{dir_out}"
    );
}

#[test]
fn check_through_warnings_and_json_modes() {
    let (base, _store) = loaded_store("features");

    // Custom --through (including TrivialEndpoint IL4R) + --json output.
    let out = run(
        &base,
        &[
            "check",
            "--drug",
            "DUPILUMAB",
            "--readout",
            "STAT6",
            "--through",
            "JAK1",
            "--through",
            "GATA3",
            "--through",
            "IL4R",
            "--no-write",
            "--json",
        ],
    );
    assert!(
        out.status.success(),
        "check --json failed: {}",
        stderr(&out)
    );
    let v: serde_json::Value = serde_json::from_str(&stdout(&out)).expect("valid JSON");
    assert_eq!(v["drug"], "DUPILUMAB");
    assert_eq!(v["readout"], "STAT6");
    assert_eq!(v["claims"].as_array().unwrap().len(), 3);
    assert_eq!(v["claims"][0]["through"], "JAK1");
    assert_eq!(v["claims"][0]["verdict"], "supported");
    assert_eq!(v["claims"][1]["through"], "GATA3");
    assert_eq!(v["claims"][1]["verdict"], "detour");
    assert_eq!(v["claims"][2]["through"], "IL4R");
    assert_eq!(v["claims"][2]["verdict"], "trivial_endpoint");
    assert_eq!(v["disclaimer"], brakecheck::DISCLAIMER);

    // Safety warning surfaces on MOBOCERTINIB.
    let mobo = run(
        &base,
        &[
            "check",
            "--drug",
            "MOBOCERTINIB",
            "--readout",
            "STAT6",
            "--no-write",
        ],
    );
    assert!(
        mobo.status.success(),
        "MOBOCERTINIB check failed: {}",
        stderr(&mobo)
    );
    let mobo_out = stdout(&mobo);
    assert!(
        mobo_out.contains("SAFETY WARNING [BLACK BOX WARNING]"),
        "expected safety warning on MOBOCERTINIB:\n{mobo_out}"
    );

    // find --json and query --json.
    let fj = run(&base, &["find", "Dupixent", "--json"]);
    assert!(fj.status.success(), "find --json failed: {}", stderr(&fj));
    let fv: serde_json::Value = serde_json::from_str(&stdout(&fj)).expect("valid find JSON");
    assert_eq!(fv["matched"], true);
    assert_eq!(fv["matches"][0]["name"], "DUPILUMAB");
    assert_eq!(fv["disclaimer"], brakecheck::DISCLAIMER);

    let qj = run(
        &base,
        &[
            "query",
            "--cypher",
            "MATCH (d:Drug {name: 'DUPILUMAB'})-[:TARGETS]->(g:Gene) RETURN g.symbol AS s",
            "--json",
        ],
    );
    assert!(qj.status.success(), "query --json failed: {}", stderr(&qj));
    let qv: serde_json::Value = serde_json::from_str(&stdout(&qj)).expect("valid query JSON");
    assert_eq!(qv["row_count"], 1);
    assert_eq!(qv["rows"][0]["s"], "IL4R");
}
