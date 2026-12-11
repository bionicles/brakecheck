# BrakeCheck demo video: narration script & visual storyboard

Programmatic 1920x1080 demo (~2m45s, cleanly under 3 minutes; 10 beats, 27 narrated
frames with zero silent dead-air cards) for the Relate by Neo4j Hackathon ("Context, connected").
Repo: `github.com/bionicles/brakecheck`

Every terminal line and number shown on screen is captured verbatim from the
compiled release binary (`./target/release/brakecheck-cli`) via
`scratch/capture_outputs.py` (using a disposable store copy for write-back so
the shipped `store/` stays untouched). No invented numbers, no em dashes.

## Rubric Alignment (Official Relate by Neo4j Rules)

- **Relate / Connected Context (30 pts):** Beats 2, 4, 6, 7 (6.2 MB unified
  store with 361,434 edges across 7 layers, 5 uniqueness constraints, Lucene
  fulltext index, two-process persistent `Claim` + `Paper` graph memory, and a
  4-layer pure-Cypher query).
- **Functionality (25 pts):** Beats 4, 5, 8 (exact simple-path traversal,
  distinct `supported` / `detour` / `no_conduit_path` verdicts, edge-deletion
  backup route, closed-cycle feedback polarity, uncalled binding actions, and
  strict resolver safety).
- **Usefulness (20 pts):** Beats 1, 6, 7, 8, 9 (literature curator workflow,
  qualified FDA safety warnings with regulatory citations, GTEx tissue filter,
  ranked horizon-dominant drug discovery).
- **Documentation & Reproducibility (15 pts):** Beats 3, 10 (`cargo install
  --locked`, 8 subcommands, 54 passing tests including 192-readout oracle check,
  byte-for-byte deterministic influence artifacts).
- **Creativity (10 pts):** Beats 1, 5, 6, 9 (skeptical biomedical referee with
  persistent graph memory + zero-dependency stdio MCP server).

## 10 Beats

1. **Hook (`b1`)**: Literature curator framing + network schematic (`What connects, and what fights back.`).
2. **Unified 6.2 MB Relate Store (`b2`)**: Live counts (`361,434` relationships, `7,464` drugs, `911` warnings, `51` tissues, `149,357` aliases) + live `SHOW CONSTRAINTS` & `SHOW INDEXES`.
3. **Install & Eight Subcommands (`b3`)**: `cargo install --locked --path crates/brakecheck-cli` + verbatim `brakecheck-cli --help`.
4. **The Path & Pushback (`b4`)**: Custom PIL signaling diagram (`IL4R -> JAK2 -> STAT6` + inbound red `INHIBITS` brakes + feedback arcs) paired with verbatim Q1 & Q2 output.
5. **Three Honest Claim Verdicts (`b5`)**: Verbatim Q3 check on `JAK1` (`supported`, 3 vs 2 hops), `GATA3` (`detour`, 7 vs 2 hops), and `ABAT` (`no_conduit_path`, zero papers).
6. **Two-Process Graph Memory (`b6`)**: Fresh process `claims --drug Dupixent` + Cypher `MATCH (c:Claim)-[:THROUGH]->(g:Gene), (c)-[:SUPPORTED_BY]->(p:Paper)` + Relate schema diagram.
7. **Four-Layer Pure Cypher (`b7`)**: Full-screen 4-layer Cypher query card narrated on `s15`, followed by the live 8-row result table on `s16` crossing Drug, Signaling, GTEx Skin tissue, and FDA Safety Warning layers in one query.
8. **Honest Limits, Safety & Exactness (`b8`)**: 3-column live proof (edge-deletion backup + 4-hop ambiguity; qualified Cerivastatin/Codeine/Ozempic warnings with 5 citations; `OMIGAPIL` uncalled + `CYSTEINE` refused).
9. **Ranked Discovery & MCP (`b9`)**: Ranked `STAT6` `influence` (`RUXOLITINIB`, `DUPILUMAB`) beside the 6-tool stdio MCP server.
10. **Close (`b10`)**: 54 tests (incl. 192-readout exact simple-path oracle), quickstart, and the shared closing disclaimer.

## Rules Kept

- Plain everyday words. No em dashes anywhere, narration or on-screen.
- Relate defined at first use.
- Gene and drug symbols passed verbatim to narration.
- Every number and terminal panel pulled programmatically from `scratch/`.
- Ends with the exact shared disclaimer: *"These are predictions from the published graph, not clinical claims."*
