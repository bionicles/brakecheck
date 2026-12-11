#!/usr/bin/env python3
"""Capture verbatim BrakeCheck CLI & MCP outputs for the demo video panels.

Reads from the shipped `store/` and uses a disposable copy in `/tmp` for
write-back beats so the repository's `store/` is never modified.
Run from `video/`: `python3 scratch/capture_outputs.py`.
"""
import json
import os
import shutil
import subprocess
import sys
import tempfile

VIDEO_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REPO_DIR = os.path.dirname(VIDEO_DIR)
SCRATCH = os.path.join(VIDEO_DIR, "scratch")
BIN = os.path.join(REPO_DIR, "target", "release", "brakecheck-cli")
STORE = os.path.join(REPO_DIR, "store")

if not os.path.isfile(BIN):
    sys.exit(f"Release binary not found at {BIN}. Run `cargo build --release --locked` first.")


def run_cli(args, allow_fail=False, stdin_text=None):
    res = subprocess.run(
        [BIN] + args,
        cwd=REPO_DIR,
        input=stdin_text,
        capture_output=True,
        text=True,
    )
    if res.returncode != 0 and not allow_fail:
        sys.exit(f"FAILED ({res.returncode}): {' '.join(args)}\n{res.stderr}")
    return res


def write_text(name, content):
    path = os.path.join(SCRATCH, name)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(content)
    print(f"captured {name} ({len(content)} bytes)")


def main():
    # 1. Top-level help
    write_text("help.txt", run_cli(["--help"]).stdout)

    # 2. Relate schema: constraints & indexes
    write_text(
        "constraints.txt",
        run_cli(["--store", STORE, "query", "--cypher", "SHOW CONSTRAINTS"]).stdout,
    )
    write_text(
        "indexes.txt",
        run_cli(["--store", STORE, "query", "--cypher", "SHOW INDEXES"]).stdout,
    )

    # 3. Read-only baseline check (DUPILUMAB -> STAT6)
    write_text(
        "demo-no-write.txt",
        run_cli(
            [
                "--store",
                STORE,
                "check",
                "--drug",
                "DUPILUMAB",
                "--readout",
                "STAT6",
                "--no-write",
            ]
        ).stdout,
    )

    # 4. Two-process write-back + recall on a disposable copy of store/
    tmp_dir = tempfile.mkdtemp(prefix="brakecheck-video-store-")
    try:
        tmp_store = os.path.join(tmp_dir, "store")
        shutil.copytree(STORE, tmp_store)

        # Process 1: test JAK1 (supported), GATA3 (detour), ABAT (no_conduit_path)
        write_text(
            "demo-writeback.txt",
            run_cli(
                [
                    "--store",
                    tmp_store,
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
                    "ABAT",
                ]
            ).stdout,
        )

        # Process 2: fresh process recalls persisted graph memory via trade name Dupixent
        write_text(
            "claims-recall.txt",
            run_cli(["--store", tmp_store, "claims", "--drug", "Dupixent"]).stdout,
        )

        # Process 2 Cypher: follow persisted Claim -> THROUGH -> Gene & SUPPORTED_BY -> Paper
        claims_cypher = (
            "MATCH (c:Claim)-[:THROUGH]->(g:Gene), (c)-[:SUPPORTED_BY]->(p:Paper) "
            "RETURN c.drug AS drug, g.symbol AS conduit, p.pmid AS citation "
            "ORDER BY conduit, citation"
        )
        write_text(
            "claims-cypher.txt",
            run_cli(["--store", tmp_store, "query", "--cypher", claims_cypher]).stdout,
        )
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)

    # 5. Four-layer pure Cypher query directly against shipped store
    four_layer_q = (
        "MATCH (d:Drug)-[:TARGETS]->(t:Gene)-[:ACTIVATES]->(s:Gene {symbol:'STAT6'}) "
        "WHERE (t)-[:EXPRESSED_IN]->(:Tissue {name:'Skin - Not Sun Exposed (Suprapubic)'}) "
        "AND NOT (d)-[:HAS_WARNING]->(:Warning) "
        "RETURN DISTINCT d.name AS drug, t.symbol AS target ORDER BY drug LIMIT 8"
    )
    write_text(
        "four-layer-cypher.txt",
        run_cli(["--store", STORE, "query", "--cypher", four_layer_q]).stdout,
    )

    # 6. Safety warnings (worldwide vs regional vs black-box with citations)
    write_text(
        "safety-cerivastatin.txt",
        run_cli(
            ["--store", STORE, "check", "--drug", "CERIVASTATIN", "--readout", "HMGCR", "--no-write"]
        ).stdout,
    )
    write_text(
        "safety-codeine.txt",
        run_cli(
            ["--store", STORE, "check", "--drug", "CODEINE", "--readout", "OPRM1", "--no-write"]
        ).stdout,
    )
    write_text(
        "safety-ozempic.json",
        run_cli(
            [
                "--store",
                STORE,
                "check",
                "--drug",
                "Ozempic",
                "--readout",
                "GLP1R",
                "--no-write",
                "--json",
            ]
        ).stdout,
    )

    # 7. Honest refusal to guess: OMIGAPIL (binding agent -> UNCALLED) & CYSTEINE (no silent swap)
    write_text(
        "uncalled-omigapil.txt",
        run_cli(
            ["--store", STORE, "check", "--drug", "OMIGAPIL", "--readout", "APEX1", "--no-write"]
        ).stdout,
    )
    cys = run_cli(
        ["--store", STORE, "check", "--drug", "CYSTEINE", "--readout", "STAT6"],
        allow_fail=True,
    )
    write_text("refused-cysteine.txt", f"exit={cys.returncode}\n{cys.stderr}")

    # 8. Ranked inverse discovery (STAT6) + MCP live session
    write_text(
        "influence-stat6.json",
        run_cli(
            ["--store", STORE, "influence", "--readout", "STAT6", "--max-hops", "6", "--json"]
        ).stdout,
    )

    mcp_in = "\n".join(
        [
            json.dumps(
                {
                    "jsonrpc": "2.0",
                    "id": 1,
                    "method": "tools/list",
                }
            ),
            json.dumps(
                {
                    "jsonrpc": "2.0",
                    "id": 2,
                    "method": "tools/call",
                    "params": {"name": "brakecheck_stats", "arguments": {}},
                }
            ),
        ]
    ) + "\n"
    mcp_res = run_cli(["--store", STORE, "mcp", "--read-only"], stdin_text=mcp_in)
    mcp_lines = [json.loads(ln) for ln in mcp_res.stdout.splitlines() if ln.strip()]
    mcp_summary = {
        "tools": [t["name"] for t in mcp_lines[0]["result"]["tools"]],
        "stats": json.loads(mcp_lines[1]["result"]["content"][0]["text"])["counts"],
    }
    write_text("mcp-tools.json", json.dumps(mcp_summary, indent=2) + "\n")

    # 9. Store disk footprint
    du = subprocess.check_output(["du", "-sh", STORE], text=True).strip().split()[0]
    write_text("store-size.txt", du + "\n")


if __name__ == "__main__":
    main()
