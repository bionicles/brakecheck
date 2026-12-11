# BrakeCheck demo

The opening asks whether a study in colon cancer cells belongs in a paper
about eczema. Show the study before explaining the verdicts. Close on the
project URL and hold the tagline long enough to read it.

## Narration

1. You're writing about eczema. Would you cite a study of colon cancer cells?
2. Dupilumab blocks two immune signals that can weaken the skin barrier. How does that message reach STAT6?
3. BrakeCheck uses Relate by Neo4j to trace the signal through 361,434 connections, right on your laptop.
4. Install it like any Rust tool with one cargo command.
5. Ask BrakeCheck about Dupilumab and STAT6. First, the path: two hops, IL4R activates JAK2, JAK2 activates STAT6, with a paper on every hop.
6. Open the first paper. There's the catch. The researchers studied colon cancer cells. We'd want evidence from skin before citing this route for eczema.
7. Second, the pushback: fourteen inbound inhibitory brakes land right on those three genes, plus two short feedback cycles.
8. JAK1 reaches STAT6 in three hops against two direct, so the graph marks it supported.
9. GATA3 takes seven hops, a real detour. ABAT has no signed route at all, so BrakeCheck marks it no_conduit_path and attaches zero papers.
10. Every verdict writes back into Relate in an explicit transaction, linking Claim nodes to Drug, Gene, and Paper nodes.
11. Quit the program and start a fresh process. Looking up the brand name Dupixent recalls every stored claim and its PubMed citations.
12. Export open access papers to Zotero.
13. Because drugs, signaling, tissue expression, and safety warnings all share one Relate graph, one Cypher query crosses all four layers.
14. Here it finds unwarned drugs targeting skin expressed direct activators of STAT6 in milliseconds.
15. Delete the JAK2 to STAT6 link and a backup route still holds at three hops, while looking one hop further turns ambiguous.
16. The same embedded engine also serves six tools over stdio MCP with live cache invalidation for AI agents.
17. The graph tells a curator which papers to open next, without pretending a path is proof of a mechanism.
18. BrakeCheck. Trace the claim. Check the evidence.

## Sources and production notes

- The [Dupixent label](https://dailymed.nlm.nih.gov/dailymed/drugInfo.cfm?setid=595f437d-2729-40bb-9c62-c8ece1f82780) describes the shared receptor.
  A [review of the skin barrier](https://pmc.ncbi.nlm.nih.gov/articles/PMC7700181/) explains why JAKs and STAT6 matter.
- The first edge links to [PMID 8609418](https://pubmed.ncbi.nlm.nih.gov/8609418/).
  The cell type comes from the paper. BrakeCheck has no automatic test for a match between study and tissue.
- Run `brakecheck-cli check --json | python3 scripts/papers.py --open-access --ris > papers.ris`
  from the repo root. Europe PMC marked 3 of 20 papers open on Dec 11, 2026.
  The RIS contains citation records. The article files remain with their hosts.
- In the Cypher panel, “unwarned” means no warning was found in this dataset.
  The tissue filter checks expression and cannot establish safety or effectiveness.
- The [build guide](README.md) covers Cartesia Sonic-3 narration, Pillow graphics,
  captured terminal output and FFmpeg assembly.
