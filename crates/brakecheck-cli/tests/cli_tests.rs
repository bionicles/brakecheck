//! End-to-end CLI checks: the demo still passes, and every
//! command's output ends with the one shared disclaimer line
//! (brakecheck::DISCLAIMER), printed once, as the last line.

use std::path::PathBuf;
use std::process::Command;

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
fn check_output_ends_with_the_one_disclaimer() {
    // The constant is the demo's long-standing sentence, verbatim.
    assert_eq!(
        brakecheck::DISCLAIMER,
        "These are predictions from the published graph, not clinical claims."
    );

    let bin = env!("CARGO_BIN_EXE_brakecheck-cli");
    let store_dir = std::env::temp_dir()
        .join(format!("brakecheck-cli-test-store-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&store_dir);
    let edges = data_dir().join("edges.json");
    let mechs = data_dir().join("opentargets_drug_mechanisms.json");
    let base_args = [
        "--store",
        store_dir.to_str().unwrap(),
        "--edges",
        edges.to_str().unwrap(),
    ];

    let load = Command::new(bin)
        .args(base_args)
        .args(["load", "--mechanisms", mechs.to_str().unwrap()])
        .output()
        .expect("run load");
    assert!(
        load.status.success(),
        "load failed: {}",
        String::from_utf8_lossy(&load.stderr)
    );
    let load_out = String::from_utf8_lossy(&load.stdout);
    assert!(
        load_out.trim_end().ends_with(brakecheck::DISCLAIMER),
        "load output must end with the disclaimer line:\n{load_out}"
    );

    let check = Command::new(bin)
        .args(base_args)
        .arg("check")
        .output()
        .expect("run check");
    let stdout = String::from_utf8_lossy(&check.stdout);
    assert!(
        check.status.success(),
        "check failed: {stdout} {}",
        String::from_utf8_lossy(&check.stderr)
    );
    assert!(stdout.contains("DEMO OK"), "demo must pass:\n{stdout}");
    assert!(
        stdout.trim_end().ends_with(brakecheck::DISCLAIMER),
        "check output must end with the disclaimer line:\n{stdout}"
    );
    assert_eq!(
        stdout.matches(brakecheck::DISCLAIMER).count(),
        1,
        "the line appears exactly once in the check output"
    );

    std::fs::remove_dir_all(&store_dir).ok();
}
