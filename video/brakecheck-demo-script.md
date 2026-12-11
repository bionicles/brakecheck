# BrakeCheck demo video: final narration script

108-second demo for the Relate by Neo4j hackathon. Submission target
Dec 10, 2026; hard deadline Dec 11, 9:00 pm ET.
Repo: github.com/bionicles/brakecheck (public, live).
Demo command: `brakecheck-cli check --drug DUPILUMAB --readout STAT6`

Every number below was verified against the live demo output on
2026-12-10 (exit 0). Terminal text on screen is verbatim from that run.
One discrepancy found and handled: the filed description said the demo
names the 4-hop detour (JAK1, STAT1, CREBBP). The live binary output
does NOT name those genes; it says only "a longer detour pushes the
other way". The README names the detour, the binary does not print it,
so the video does not present those gene names as demo output. The
limit beat uses the demo's own words.

## Narration (10 beats)

Beat 1, hook:
Every drug comes with a story about how it works. BrakeCheck checks that story against the wiring.

Beat 2, install:
It installs like any Rust tool. Clone the repo, run one cargo command, and brakecheck-cli is on your path.

Beat 3, the commands:
Four commands. Fetch the data, load the graph, check a claim, or ask your own question in the database's query language.

Beat 4, load:
It loads 70,389 signed gene connections into Relate, the embedded database from Neo4j. Then it asks three questions.

Beat 5, the path:
One, the path. How does the drug target reach the readout? For Dupilumab, it is two hops. IL4R switches on JAK2. JAK2 switches on STAT6. A paper on every hop.

Beat 6, the pushback:
Two, the pushback. What fights that path? Twenty-three blocking connections touch those three genes. Fourteen land right on them.

Beat 7, the claim check:
Three, the claim check. Say the drug works through JAK2. The route through JAK2 is two hops, matching the shortest, so the graph agrees. Say it works through GATA3. Seven hops against two, so the graph says no. The verdict is written back into the graph.

Beat 8, the ladder:
Then the ladder. Block IL4R and the graph predicts STAT6 goes down. Delete the last link and the call still holds. A backup route carries it.

Beat 9, the limit:
One honest limit. Look one hop further out and the prediction turns unclear, and the demo says so.

Beat 10, close:
BrakeCheck. The code and the graph are public at github.com/bionicles/brakecheck. These are predictions from the published graph, not claims about patients.

## On-screen beats

1. Title card: "BrakeCheck. What connects, and what fights back."
2. Install: a terminal panel with the real install commands from the README: git clone https://github.com/bionicles/brakecheck, cd brakecheck, cargo install --path crates/brakecheck-cli, and the line "brakecheck-cli is now on your path."
3. The commands: the tool's real top-level help output (brakecheck-cli --help, captured verbatim from the shipped binary, not retyped), shown in full: the four subcommands fetch, load, check, query, plus help, and the --store / --edges options.
4. Load: 70,389 edges, 7,093 genes, one paper behind every edge. Relate, the embedded database from Neo4j.
5. Path: first a silent query panel (about 3 seconds, headed "THE QUERY") showing the Q1 Cypher, then the result panel with verbatim terminal output: IL4R -ACTIVATES[PMID:8609418]-> JAK2 -ACTIVATES[PMID:10776786]-> STAT6, 2 hops. The query text is the shipped Q1 from the code (q1_path in crates/brakecheck/src/queries.rs) with the demo values filled in: the parameters $drug and $readout are shown as 'DUPILUMAB' and 'STAT6'.
6. Pushback, verbatim terminal output: 23 INHIBITS edges touch the path nodes, 14 land directly on a path node, with example lines.
7. Claim check, verbatim terminal output: JAK2 supported (2 hops vs 2), GATA3 contradicted (7 hops vs 2).
8. Ladder, verbatim terminal output: block IL4R, STAT6 goes DOWN; delete JAK2 to STAT6, call UNCHANGED, backup route IL4R to IRS1 to PTPN1 to STAT6.
9. Limit, verbatim terminal output: the honest caveat line, AMBIGUOUS one hop further out.
10. Close: repo link github.com/bionicles/brakecheck and the quickstart: git clone, cargo build --release, ./target/release/brakecheck-cli check --drug DUPILUMAB --readout STAT6. Closing line: "These are predictions from the published graph, not claims about patients."

## Rules kept

- Plain everyday words. No em dashes anywhere, narration or on-screen.
- Relate defined at first use. No other acronyms named.
- Gene symbols go to the voice exactly as written, no phonetic respellings.
- Reasons before verdict words in the claim beat (hop counts first, then agrees / says no).
- Graph first, verdicts after.
- No watermark, no stock footage, no invented numbers, no private-repo references.
