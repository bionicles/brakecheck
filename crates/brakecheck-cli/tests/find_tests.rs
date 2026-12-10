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

/// Load a fresh demo store in a unique temp dir and return
/// (base args, store dir) for invoking the CLI against it.
fn loaded_store(test: &str) -> (Vec<String>, PathBuf) {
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
    (base, store_dir)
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
}
