//! Name resolution end to end: the `find` command, resolve-
//! on-miss in `check` / `influence`, and the variadic flags.
//! Everything runs against a freshly loaded demo store, with
//! the aliases sidecar (data/opentargets_aliases.json, next
//! to the edge file) in place — Dupixent is dupilumab's real
//! trade name in Open Targets, and ERBB1 is EGFR's previous
//! symbol in the target dataset.

use std::path::PathBuf;
use std::process::{Command, Output};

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

/// RAII temp directory cleanup so integration tests never leak stores in /tmp.
struct TempDir(PathBuf);

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// Load a fresh demo store in a unique temp dir and return
/// (base args, TempDir guard) for invoking the CLI against it.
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
fn check_trade_name_resolves_and_demo_passes() {
    let (base, _store) = loaded_store("check-trade");
    let out = run(&base, &["check", "--drug", "Dupixent", "--no-write"]);
    assert!(out.status.success(), "check failed: {}", stderr(&out));
    let text = stdout(&out);
    assert!(
        text.contains("resolved 'Dupixent' to DUPILUMAB (drug, via alias: Dupixent)"),
        "missing resolution line:\n{text}"
    );
    assert!(text.contains("DEMO OK"), "demo must pass:\n{text}");
}

#[test]
fn check_one_letter_typo_fuzzy_resolves_uniquely() {
    let (base, _store) = loaded_store("check-typo");
    let out = run(&base, &["check", "--drug", "DUPILUMABB", "--no-write"]);
    assert!(out.status.success(), "check failed: {}", stderr(&out));
    let text = stdout(&out);
    assert!(
        text.contains("resolved 'DUPILUMABB' to DUPILUMAB (drug)"),
        "missing resolution line:\n{text}"
    );
    assert!(text.contains("DEMO OK"), "demo must pass:\n{text}");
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
        !stdout(&out).contains("DEMO OK"),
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
        text.contains("=== BrakeCheck demo: DUPILUMAB / readout STAT6 ==="),
        "first pair missing:\n{text}"
    );
    assert!(
        text.contains("=== BrakeCheck demo: GEFITINIB / readout STAT6 ==="),
        "second pair missing:\n{text}"
    );
    assert_eq!(
        text.matches("DEMO OK").count(),
        2,
        "both pairs must complete:\n{text}"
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

    // Multi-target 1-hop: AFATINIB -> EGFR -> STAT3 (must not crash or pick ERBB4 3-hop path).
    let af = run(&base, &["check", "--drug", "AFATINIB", "--readout", "STAT3", "--no-write"]);
    assert!(af.status.success(), "AFATINIB/STAT3 failed: {}", stderr(&af));
    let af_out = stdout(&af);
    assert!(af_out.contains("EGFR -ACTIVATES"), "expected 1-hop EGFR route:\n{af_out}");
    assert!(af_out.contains("DEMO OK"));

    // Direct 0-hop: GEFITINIB directly targets EGFR.
    let dir = run(&base, &["check", "--drug", "GEFITINIB", "--readout", "EGFR", "--no-write"]);
    assert!(dir.status.success(), "GEFITINIB/EGFR failed: {}", stderr(&dir));
    let dir_out = stdout(&dir);
    assert!(dir_out.contains("EGFR (direct target)"), "expected direct hit:\n{dir_out}");
    assert!(dir_out.contains("DEMO OK"));
}

#[test]
fn check_through_warnings_and_json_modes() {
    let (base, _store) = loaded_store("features");

    // Custom --through + --json output.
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
            "--no-write",
            "--json",
        ],
    );
    assert!(out.status.success(), "check --json failed: {}", stderr(&out));
    let v: serde_json::Value = serde_json::from_str(&stdout(&out)).expect("valid JSON");
    assert_eq!(v["drug"], "DUPILUMAB");
    assert_eq!(v["readout"], "STAT6");
    assert_eq!(v["claims"].as_array().unwrap().len(), 2);
    assert_eq!(v["claims"][0]["through"], "JAK1");
    assert_eq!(v["claims"][0]["verdict"], "supported");
    assert_eq!(v["claims"][1]["through"], "GATA3");
    assert_eq!(v["claims"][1]["verdict"], "contradicted");
    assert_eq!(v["disclaimer"], brakecheck::DISCLAIMER);

    // Safety warning surfaces on MOBOCERTINIB.
    let mobo = run(&base, &["check", "--drug", "MOBOCERTINIB", "--readout", "STAT6", "--no-write"]);
    assert!(mobo.status.success(), "MOBOCERTINIB check failed: {}", stderr(&mobo));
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
    assert_eq!(qv["disclaimer"], brakecheck::DISCLAIMER);
}
