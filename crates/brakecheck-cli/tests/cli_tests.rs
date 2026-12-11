//! End-to-end CLI and MCP server integration tests:
//! - disclaimer placement (prediction outputs only),
//! - `claims` graph-memory write-back & recall,
//! - `query` missing-store safety & clean Node formatting,
//! - `influence --json` ranked summary without disk side-effects,
//! - `SIGPIPE` broken-pipe clean exit on Unix,
//! - full stdio JSON-RPC 2.0 MCP server session.

use std::io::Write;
use std::path::PathBuf;
use std::process::{Command, Stdio};

fn data_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../data")
}

fn shipped_store_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../store")
}

#[test]
fn check_claims_query_and_disclaimer_placement() {
    assert_eq!(
        brakecheck::DISCLAIMER,
        "These are predictions from the published graph, not clinical claims."
    );

    let bin = env!("CARGO_BIN_EXE_brakecheck-cli");
    let store_dir =
        std::env::temp_dir().join(format!("brakecheck-cli-test-store-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&store_dir);
    let edges = data_dir().join("edges.json");
    let mechs = data_dir().join("opentargets_drug_mechanisms.json");
    let base_args = [
        "--store",
        store_dir.to_str().unwrap(),
        "--edges",
        edges.to_str().unwrap(),
    ];

    // 1. Load does NOT emit the clinical prediction disclaimer.
    let load = Command::new(bin)
        .args(base_args)
        .args([
            "load",
            "--mechanisms",
            mechs.to_str().unwrap(),
            "--no-enrich",
        ])
        .output()
        .expect("run load");
    assert!(
        load.status.success(),
        "load failed: {}",
        String::from_utf8_lossy(&load.stderr)
    );
    let load_out = String::from_utf8_lossy(&load.stdout);
    assert!(
        !load_out.contains(brakecheck::DISCLAIMER),
        "load should not print the clinical prediction disclaimer:\n{load_out}"
    );

    // 2. Check ends with DISCLAIMER once, writes explicit --through claims, and recalls via `claims`.
    let check = Command::new(bin)
        .args(base_args)
        .args(["check", "--through", "JAK2", "--through", "GATA3"])
        .output()
        .expect("run check");
    let stdout = String::from_utf8_lossy(&check.stdout);
    assert!(stdout.contains("https://pubmed.ncbi.nlm.nih.gov/"));
    assert!(
        check.status.success(),
        "check failed: {stdout} {}",
        String::from_utf8_lossy(&check.stderr)
    );
    assert!(
        stdout.contains("=== BrakeCheck: DUPILUMAB -> STAT6 ==="),
        "expected clean header:\n{stdout}"
    );
    assert!(
        !stdout.contains("DEMO OK"),
        "DEMO OK should not appear in production output:\n{stdout}"
    );
    assert!(
        stdout.contains("-> supported (recorded in Relate"),
        "expected JAK2 supported write-back:\n{stdout}"
    );
    assert!(
        stdout.contains("-> detour (recorded in Relate"),
        "expected GATA3 detour write-back:\n{stdout}"
    );
    assert!(
        stdout.trim_end().ends_with(brakecheck::DISCLAIMER),
        "check output must end with the disclaimer line:\n{stdout}"
    );
    assert_eq!(
        stdout.matches(brakecheck::DISCLAIMER).count(),
        1,
        "disclaimer must appear exactly once"
    );

    // 3. `claims` recalls both written claims + Paper provenance (human & JSON).
    let claims = Command::new(bin)
        .args(base_args)
        .args(["claims", "--drug", "DUPILUMAB", "--json"])
        .output()
        .expect("run claims");
    assert!(
        claims.status.success(),
        "claims failed: {}",
        String::from_utf8_lossy(&claims.stderr)
    );
    let cv: serde_json::Value = serde_json::from_slice(&claims.stdout).expect("valid claims JSON");
    assert_eq!(cv["count"], 2);
    assert_eq!(cv["disclaimer"], brakecheck::DISCLAIMER);

    // 4. Subsequent `check` recalls those claims under PRIOR GRAPH MEMORY.
    let check2 = Command::new(bin)
        .args(base_args)
        .arg("check")
        .output()
        .expect("run check2");
    let out2 = String::from_utf8_lossy(&check2.stdout);
    assert!(
        out2.contains("PRIOR GRAPH MEMORY - 2 previously verified claim(s) in Relate"),
        "expected prior graph memory recall:\n{out2}"
    );

    // 5. `query` formats Node values cleanly without Rust Debug dumps or disclaimer.
    let q = Command::new(bin)
        .args(base_args)
        .args(["query", "--cypher", "MATCH (c:Claim) RETURN c LIMIT 1"])
        .output()
        .expect("run query");
    assert!(
        q.status.success(),
        "query failed: {}",
        String::from_utf8_lossy(&q.stderr)
    );
    let qout = String::from_utf8_lossy(&q.stdout);
    assert!(
        qout.contains("(:Claim {"),
        "expected Cypher-style Node formatting:\n{qout}"
    );
    assert!(
        !qout.contains("PropertyMap"),
        "must not leak Rust Debug PropertyMap dump:\n{qout}"
    );
    assert!(
        !qout.contains(brakecheck::DISCLAIMER),
        "raw Cypher query should not append clinical disclaimer"
    );

    // 6. `query` on a missing store path errors cleanly WITHOUT creating the directory.
    let missing_dir =
        std::env::temp_dir().join(format!("brakecheck-missing-store-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&missing_dir);
    let q_miss = Command::new(bin)
        .args([
            "--store",
            missing_dir.to_str().unwrap(),
            "query",
            "--cypher",
            "RETURN 1",
        ])
        .output()
        .expect("run query missing");
    assert!(!q_miss.status.success(), "query on missing store must fail");
    assert!(
        !missing_dir.exists(),
        "query on missing store must NEVER silently create an empty store directory"
    );

    // 7. `influence --json` without `--out` emits valid InfluenceSummary without writing folders.
    let inf = Command::new(bin)
        .args(base_args)
        .args([
            "influence",
            "--readout",
            "STAT6",
            "--max-hops",
            "3",
            "--json",
        ])
        .output()
        .expect("run influence --json");
    assert!(
        inf.status.success(),
        "influence --json failed: {}",
        String::from_utf8_lossy(&inf.stderr)
    );
    let iv: serde_json::Value = serde_json::from_slice(&inf.stdout).expect("valid influence JSON");
    assert_eq!(iv["readout"], "STAT6");
    assert_eq!(iv["max_hops"], 3);
    assert_eq!(iv["disclaimer"], brakecheck::DISCLAIMER);

    let _ = std::fs::remove_dir_all(&store_dir);
}

#[test]
fn mcp_server_end_to_end_jsonrpc_session() {
    let bin = env!("CARGO_BIN_EXE_brakecheck-cli");
    let store_path = shipped_store_dir();
    if !store_path.exists() {
        return;
    }

    let mut child = Command::new(bin)
        .args([
            "--store",
            store_path.to_str().unwrap(),
            "mcp",
            "--read-only",
        ])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("spawn mcp server");

    {
        let stdin = child.stdin.as_mut().expect("mcp stdin");
        let requests = [
            r#"{"jsonrpc":"2.0","id":1,"method":"initialize","params":{"protocolVersion":"2024-11-05","capabilities":{},"clientInfo":{"name":"test","version":"1.0"}}}"#,
            r#"{"jsonrpc":"2.0","method":"notifications/initialized"}"#,
            r#"{"jsonrpc":"2.0","id":2,"method":"tools/list"}"#,
            r#"{"jsonrpc":"2.0","id":3,"method":"tools/call","params":{"name":"brakecheck_stats","arguments":{}}}"#,
            r#"{"jsonrpc":"2.0","id":4,"method":"tools/call","params":{"name":"brakecheck_find","arguments":{"query":"Ozempic"}}}"#,
            r#"{"jsonrpc":"2.0","id":5,"method":"tools/call","params":{"name":"brakecheck_check","arguments":{"drug":"CYSTEINE","readout":"STAT6"}}}"#,
            r#"{"jsonrpc":"2.0","id":6,"method":"tools/call","params":{"name":"brakecheck_check","arguments":{"drug":"Dupixent","readout":"STAT6"}}}"#,
            r#"{"jsonrpc":"2.0","id":7,"method":"tools/call","params":{"name":"brakecheck_claims","arguments":{"drug":"Dupixent"}}}"#,
            r#"{"jsonrpc":"2.0","id":8,"method":"tools/call","params":{"name":"brakecheck_influence","arguments":{"readout":"STAT6","max_hops":3,"top_n":5}}}"#,
            r#"{"jsonrpc":"2.0","id":9,"method":"tools/call","params":{"name":"brakecheck_query","arguments":{"cypher":"CREATE (:Hack {x:1})"}}}"#,
            r#"{"jsonrpc":"2.0","id":10,"method":"tools/call","params":{"name":"brakecheck_check","arguments":{"drug":"Ozempic","readout":"GLP1R","direction":-1}}}"#,
            r#"{"jsonrpc":"2.0","id":11,"method":"tools/call","params":{"name":"brakecheck_check","arguments":{"drug":"CODEINE","readout":"ABAT","through":["JAK1"],"write_back":false}}}"#,
        ];
        for req in requests {
            writeln!(stdin, "{req}").expect("write mcp req");
        }
    }

    let output = child.wait_with_output().expect("wait mcp");
    assert!(
        output.status.success(),
        "mcp exited non-zero: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    let text = String::from_utf8_lossy(&output.stdout);
    let lines: Vec<serde_json::Value> = text
        .lines()
        .filter(|l| !l.trim().is_empty())
        .map(|l| serde_json::from_str(l).expect("valid JSON-RPC line"))
        .collect();
    assert_eq!(lines.len(), 11);
    let report = |i: usize| -> serde_json::Value {
        assert_eq!(lines[i]["result"]["isError"], false);
        serde_json::from_str(lines[i]["result"]["content"][0]["text"].as_str().unwrap()).unwrap()
    };
    assert_eq!(report(9)["direct_action_sign"], 1);
    assert_eq!(report(9)["direct_direction_override"], -1);
    let missing = report(10);
    assert!(missing["path"].is_null());
    assert_eq!(missing["claims"][0]["verdict"], "no_path");
    assert!(!missing["warnings"].as_array().unwrap().is_empty());

    // id 1: initialize
    assert_eq!(lines[0]["result"]["serverInfo"]["name"], "brakecheck");
    // id 2: tools/list has all 6 tools
    assert_eq!(lines[1]["result"]["tools"].as_array().unwrap().len(), 6);
    // id 3: stats
    let stats_text = lines[2]["result"]["content"][0]["text"].as_str().unwrap();
    let stats_json: serde_json::Value = serde_json::from_str(stats_text).unwrap();
    assert_eq!(stats_json["counts"]["drugs"], 7464);
    assert_eq!(stats_json["counts"]["tissues"], 51);
    // id 4: find Ozempic -> SEMAGLUTIDE
    assert_eq!(lines[3]["result"]["isError"], false);
    assert!(lines[3]["result"]["content"][0]["text"]
        .as_str()
        .unwrap()
        .contains("SEMAGLUTIDE"));
    // id 5: check CYSTEINE refuses silent swap (isError = true)
    assert_eq!(lines[4]["result"]["isError"], true);
    assert!(lines[4]["result"]["content"][0]["text"]
        .as_str()
        .unwrap()
        .contains("not auto-substituting"));
    // id 6: check Dupixent -> STAT6 succeeds and records alias resolution
    assert_eq!(lines[5]["result"]["isError"], false);
    let dupi_json: serde_json::Value =
        serde_json::from_str(lines[5]["result"]["content"][0]["text"].as_str().unwrap()).unwrap();
    assert_eq!(dupi_json["drug"], "DUPILUMAB");
    assert_eq!(dupi_json["resolutions"][0]["input"], "Dupixent");
    assert_eq!(dupi_json["resolutions"][0]["canonical"], "DUPILUMAB");
    // id 7: claims recall for Dupixent returns seed claim
    assert_eq!(lines[6]["result"]["isError"], false);
    assert!(lines[6]["result"]["content"][0]["text"]
        .as_str()
        .unwrap()
        .contains("DUPILUMAB works through JAK2 to reach STAT6"));
    // id 8: influence returns ranked horizon_dominant_down
    assert_eq!(lines[7]["result"]["isError"], false);
    let inf_json: serde_json::Value =
        serde_json::from_str(lines[7]["result"]["content"][0]["text"].as_str().unwrap()).unwrap();
    assert_eq!(inf_json["readout"], "STAT6");
    assert!(!inf_json["horizon_dominant_down"]
        .as_array()
        .unwrap()
        .is_empty());
    // id 9: mutating Cypher blocked
    assert_eq!(lines[8]["result"]["isError"], true);
}

#[test]
fn astra_regressions_end_to_end_cli_and_writable_mcp() {
    let bin = env!("CARGO_BIN_EXE_brakecheck-cli");
    let store_path = shipped_store_dir();
    if !store_path.exists() {
        return;
    }

    // Disposable copy of the shipped store for write-back & writable MCP tests.
    let tmp_base =
        std::env::temp_dir().join(format!("brakecheck-astra-reg-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&tmp_base);
    let tmp_store = tmp_base.join("store");
    let empty_cwd = tmp_base.join("empty_cwd");
    let out_repo = tmp_base.join("out_repo");
    let out_empty = tmp_base.join("out_empty");
    std::fs::create_dir_all(&empty_cwd).unwrap();
    std::fs::create_dir_all(&out_repo).unwrap();
    std::fs::create_dir_all(&out_empty).unwrap();

    // Copy shipped store directory recursively into tmp_store.
    fn copy_dir(src: &std::path::Path, dst: &std::path::Path) {
        std::fs::create_dir_all(dst).unwrap();
        for entry in std::fs::read_dir(src).unwrap() {
            let entry = entry.unwrap();
            let ty = entry.file_type().unwrap();
            let target = dst.join(entry.file_name());
            if ty.is_dir() {
                copy_dir(&entry.path(), &target);
            } else {
                std::fs::copy(entry.path(), &target).unwrap();
            }
        }
    }
    copy_dir(&store_path, &tmp_store);

    // 1. ABAT (0 signed edges): check writes no_conduit_path with ZERO papers;
    //    fresh-process `claims --gene ABAT --json` recalls no_conduit_path and papers: [].
    let abat = Command::new(bin)
        .args([
            "--store",
            tmp_store.to_str().unwrap(),
            "check",
            "--drug",
            "DUPILUMAB",
            "--readout",
            "STAT6",
            "--through",
            "ABAT",
            "--through",
            "GATA3",
            "--through",
            "JAK1",
            "--through",
            "CDCA4",
            "--json",
        ])
        .output()
        .expect("run ABAT check");
    assert!(
        abat.status.success(),
        "ABAT check failed: {}",
        String::from_utf8_lossy(&abat.stderr)
    );
    let av: serde_json::Value = serde_json::from_slice(&abat.stdout).expect("ABAT JSON");
    assert_eq!(av["claims"][0]["through"], "ABAT");
    assert_eq!(av["claims"][0]["verdict"], "no_conduit_path");
    assert!(av["claims"][0]["through_hops"].is_null());
    assert_eq!(av["claims"][1]["verdict"], "detour");
    assert_eq!(av["claims"][1]["through_hops"], 7);
    assert_eq!(av["claims"][2]["verdict"], "supported");
    assert_eq!(av["claims"][3]["verdict"], "no_conduit_path");
    assert!(av["claims"][3]["witness"].is_null());
    let path = av["claims"][1]["witness"].as_array().unwrap();
    assert_eq!(path.len(), 8);
    assert_eq!(path[0], "IL4R");
    assert_eq!(path[7], "STAT6");
    assert!(path.iter().any(|v| v == "GATA3"));
    assert!(path.iter().enumerate().all(|(i, v)| !path[..i].contains(v)));
    assert!(av["evidence_notes"].to_string().contains("28676638"));

    let abat_claims = Command::new(bin)
        .args([
            "--store",
            tmp_store.to_str().unwrap(),
            "claims",
            "--gene",
            "ABAT",
            "--json",
        ])
        .output()
        .expect("recall ABAT");
    assert!(abat_claims.status.success());
    let acv: serde_json::Value = serde_json::from_slice(&abat_claims.stdout).unwrap();
    assert_eq!(acv["count"], 1);
    assert_eq!(acv["claims"][0]["verdict"], "no_conduit_path");
    assert!(acv["claims"][0]["through_hops"].is_null());
    assert!(
        acv["claims"][0]["papers"].as_array().unwrap().is_empty(),
        "ABAT must have zero papers: {acv}"
    );

    // 2. OMIGAPIL (BINDING AGENT) -> APEX1: UNCALLED without override, and `--direction -1` works!
    let omi = Command::new(bin)
        .args([
            "--store",
            store_path.to_str().unwrap(),
            "check",
            "--drug",
            "OMIGAPIL",
            "--readout",
            "APEX1",
            "--no-write",
            "--json",
        ])
        .output()
        .expect("OMIGAPIL check");
    assert!(omi.status.success());
    let ov: serde_json::Value = serde_json::from_slice(&omi.stdout).unwrap();
    assert!(ov["ladder"]["direction"].is_null());
    assert_eq!(ov["ladder"]["direction_source"], "uncalled_unknown_action");
    assert!(ov["ladder"]["rung2"].is_null());
    assert_eq!(
        ov["ladder"]["hypothetical_if_blocked"]["prediction"],
        "down"
    );
    assert_eq!(
        ov["ladder"]["hypothetical_if_activated"]["prediction"],
        "up"
    );

    let omi_neg = Command::new(bin)
        .args([
            "--store",
            store_path.to_str().unwrap(),
            "check",
            "--drug",
            "OMIGAPIL",
            "--readout",
            "APEX1",
            "--direction",
            "-1",
            "--no-write",
            "--json",
        ])
        .output()
        .expect("OMIGAPIL --direction -1");
    assert!(
        omi_neg.status.success(),
        "--direction -1 must be accepted by clap: {}",
        String::from_utf8_lossy(&omi_neg.stderr)
    );
    let onv: serde_json::Value = serde_json::from_slice(&omi_neg.stdout).unwrap();
    assert_eq!(onv["ladder"]["direction"], -1);
    assert_eq!(onv["ladder"]["direction_source"], "user_override");
    assert_eq!(onv["ladder"]["direction_overridden"], true);
    assert_eq!(onv["ladder"]["rung2"]["prediction"], "down");

    // 3. Nonexistent --remove-edge STAT6:IL4R reports edge_not_found with NO backup claim.
    let rm_bad = Command::new(bin)
        .args([
            "--store",
            store_path.to_str().unwrap(),
            "check",
            "--drug",
            "DUPILUMAB",
            "--readout",
            "STAT6",
            "--remove-edge",
            "STAT6:IL4R",
            "--no-write",
        ])
        .output()
        .expect("remove nonexistent edge");
    assert!(rm_bad.status.success());
    let rmb_out = String::from_utf8_lossy(&rm_bad.stdout);
    assert!(
        rmb_out.contains("does not exist in the signed network")
            && !rmb_out.contains("backup route carries it"),
        "unexpected remove-edge output:\n{rmb_out}"
    );

    // 4. DORAMAPIMOD -> TAB1 shows negative feedback cycle.
    let dora = Command::new(bin)
        .args([
            "--store",
            store_path.to_str().unwrap(),
            "check",
            "--drug",
            "DORAMAPIMOD",
            "--readout",
            "TAB1",
            "--no-write",
        ])
        .output()
        .expect("DORAMAPIMOD check");
    assert!(dora.status.success());
    assert!(
        String::from_utf8_lossy(&dora.stdout).contains("negative feedback cycle"),
        "expected negative feedback cycle:\n{}",
        String::from_utf8_lossy(&dora.stdout)
    );

    // 5. Ozempic warning preserves all 5 regulatory references in JSON.
    let oz = Command::new(bin)
        .args([
            "--store",
            store_path.to_str().unwrap(),
            "check",
            "--drug",
            "Ozempic",
            "--readout",
            "GLP1R",
            "--no-write",
            "--json",
        ])
        .output()
        .expect("Ozempic JSON");
    assert!(oz.status.success());
    let ozv: serde_json::Value = serde_json::from_slice(&oz.stdout).unwrap();
    assert_eq!(
        ozv["warnings"][0]["references"].as_array().unwrap().len(),
        5,
        "Ozempic must preserve 5 warning references: {ozv}"
    );

    // 6. GLP1R --tissue filtering applies to direct hits too (0 in Adipose, 38 in Heart).
    let adip = Command::new(bin)
        .args([
            "--store",
            store_path.to_str().unwrap(),
            "influence",
            "--readout",
            "GLP1R",
            "--tissue",
            "Adipose - Subcutaneous",
            "--max-hops",
            "1",
            "--json",
        ])
        .output()
        .expect("GLP1R adipose");
    assert!(adip.status.success());
    let adv: serde_json::Value = serde_json::from_slice(&adip.stdout).unwrap();
    assert_eq!(adv["readout_expressed_in_tissue"], false);
    assert_eq!(adv["total_drugs_hitting"], 0);
    assert!(adv["direct_drugs"].as_array().unwrap().is_empty());

    let heart = Command::new(bin)
        .args([
            "--store",
            store_path.to_str().unwrap(),
            "influence",
            "--readout",
            "GLP1R",
            "--tissue",
            "Heart - Atrial Appendage",
            "--max-hops",
            "1",
            "--json",
        ])
        .output()
        .expect("GLP1R heart");
    assert!(heart.status.success());
    let hv: serde_json::Value = serde_json::from_slice(&heart.stdout).unwrap();
    assert_eq!(hv["readout_expressed_in_tissue"], true);
    assert!(hv["direct_drugs"].as_array().unwrap().len() >= 35);

    // 7. Multi-readout influence --json emits ONE valid JSON envelope, and ERBB1 preserves resolutions.
    let multi = Command::new(bin)
        .args([
            "--store",
            store_path.to_str().unwrap(),
            "influence",
            "--readout",
            "GLP1R",
            "--readout",
            "ERBB1",
            "--max-hops",
            "1",
            "--json",
        ])
        .output()
        .expect("multi influence json");
    assert!(multi.status.success());
    let mv: serde_json::Value =
        serde_json::from_slice(&multi.stdout).expect("single valid JSON batch envelope");
    assert_eq!(mv["reports"].as_array().unwrap().len(), 2);
    assert_eq!(mv["reports"][1]["readout"], "EGFR");
    assert_eq!(mv["reports"][1]["resolutions"][0]["input"], "ERBB1");

    // 8. Directory-independent graph SHA-256 fingerprint in manifest.json.
    let abs_store = std::fs::canonicalize(&store_path).unwrap();
    let run_inf = |cwd: &std::path::Path, out: &std::path::Path| {
        let o = Command::new(bin)
            .current_dir(cwd)
            .args([
                "--store",
                abs_store.to_str().unwrap(),
                "influence",
                "--readout",
                "GLP1R",
                "--max-hops",
                "1",
                "--out",
                out.to_str().unwrap(),
                "--json",
            ])
            .output()
            .expect("run influence manifest");
        assert!(o.status.success());
        let folder = std::fs::read_dir(out)
            .unwrap()
            .next()
            .unwrap()
            .unwrap()
            .path();
        let m: serde_json::Value =
            serde_json::from_slice(&std::fs::read(folder.join("manifest.json")).unwrap()).unwrap();
        m["inputs"]["edges"]["sha256"].as_str().unwrap().to_string()
    };
    let repo_root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
    let sha_from_repo = run_inf(&repo_root, &out_repo);
    let sha_from_empty = run_inf(&empty_cwd, &out_empty);
    assert_eq!(sha_from_repo.len(), 64);
    assert_eq!(
        sha_from_repo, sha_from_empty,
        "graph fingerprint must be identical regardless of working directory"
    );

    // 9. Writable MCP same-session read-after-write cache invalidation + GLP1R tissue + ERBB1 resolution.
    let mut child = Command::new(bin)
        .args(["--store", tmp_store.to_str().unwrap(), "mcp"])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("spawn writable mcp");
    {
        let stdin = child.stdin.as_mut().unwrap();
        for req in [
            r#"{"jsonrpc":"2.0","id":1,"method":"tools/call","params":{"name":"brakecheck_find","arguments":{"query":"REVIEWFIXTURE123"}}}"#,
            r#"{"jsonrpc":"2.0","id":2,"method":"tools/call","params":{"name":"brakecheck_query","arguments":{"cypher":"CREATE (:Gene {symbol: 'REVIEWFIXTURE123'})","allow_write":true}}}"#,
            r#"{"jsonrpc":"2.0","id":3,"method":"tools/call","params":{"name":"brakecheck_find","arguments":{"query":"REVIEWFIXTURE123"}}}"#,
            r#"{"jsonrpc":"2.0","id":4,"method":"tools/call","params":{"name":"brakecheck_influence","arguments":{"readout":"GLP1R","tissue":"Adipose - Subcutaneous","max_hops":1}}}"#,
            r#"{"jsonrpc":"2.0","id":5,"method":"tools/call","params":{"name":"brakecheck_influence","arguments":{"readout":"ERBB1","max_hops":1}}}"#,
        ] {
            writeln!(stdin, "{req}").unwrap();
        }
    }
    let mcp_out = child.wait_with_output().unwrap();
    assert!(mcp_out.status.success());
    let mcp_lines: Vec<serde_json::Value> = String::from_utf8_lossy(&mcp_out.stdout)
        .lines()
        .filter(|l| !l.trim().is_empty())
        .map(|l| serde_json::from_str(l).unwrap())
        .collect();
    assert_eq!(mcp_lines.len(), 5);
    let parse_tool = |i: usize| -> serde_json::Value {
        serde_json::from_str(
            mcp_lines[i]["result"]["content"][0]["text"]
                .as_str()
                .unwrap(),
        )
        .unwrap()
    };
    assert_eq!(parse_tool(0)["matched"], false);
    assert_eq!(mcp_lines[1]["result"]["isError"], false);
    assert_eq!(
        parse_tool(2)["matched"],
        true,
        "MCP cache must invalidate after write so same-session find sees REVIEWFIXTURE123"
    );
    assert_eq!(parse_tool(3)["readout_expressed_in_tissue"], false);
    assert_eq!(parse_tool(3)["total_drugs_hitting"], 0);
    assert_eq!(parse_tool(4)["readout"], "EGFR");
    assert_eq!(parse_tool(4)["resolutions"][0]["input"], "ERBB1");

    let _ = std::fs::remove_dir_all(&tmp_base);
}

#[cfg(unix)]
#[test]
fn broken_pipe_does_not_panic() {
    let bin = env!("CARGO_BIN_EXE_brakecheck-cli");
    let store_path = shipped_store_dir();
    if !store_path.exists() {
        return;
    }
    let out = Command::new("sh")
        .arg("-c")
        .arg(format!(
            "\"{}\" --store \"{}\" query --cypher \"MATCH (g:Gene) RETURN g.symbol LIMIT 500\" | head -n 3",
            bin,
            store_path.display()
        ))
        .output()
        .expect("run piped query");
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(
        !err.contains("panicked") && !err.contains("Broken pipe"),
        "piping into head must not panic:\nstderr={err}"
    );
}
