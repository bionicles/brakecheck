# BrakeCheck

What connects, and what fights back: a single Rust CLI, library, and stdio MCP server embedding Relate by Neo4j to verify drug mechanism claims against 361,434 biological relationships in a 6.2 MB store.

> *These are predictions from the published graph, not clinical claims.* Built for the **Relate by Neo4j Hackathon ("Context, connected")**. See [`docs/REFERENCE.md`](docs/REFERENCE.md) for the full MCP, `influence`, library API, test, and limits reference, and [`video/`](video/) for the programmatic 1920×1080 demo video build.

## Use case

Literature curators, bioinformaticians, and AI agents checking a drug mechanism story need to know **which papers to open** and **which claims fail against the wiring**. Flat tables and plain LLM summaries miss the multi-hop topology that actually breaks drug mechanisms in biology:

- **Signed signaling paths** (`Gene -[:ACTIVATES|INHIBITS]-> Gene`, each carrying cleaned PubMed IDs) connecting a drug's target to a downstream readout.
- **Pushback on the path:** inbound inhibitory brakes landing on path genes, short closed feedback cycles (`<= 3` return hops with full cycle polarity), 1-hop horizon flips, and edge-deletion backup routes.
- **Cross-layer clinical & tissue context:** Open Targets drug targets (`Drug -[:TARGETS]-> Gene`), approved indications (`Drug -[:USED_FOR]-> Disease`), deduplicated FDA safety warnings with regulatory citations (`Drug -[:HAS_WARNING]-> Warning`), and GTEx tissue expression (`Gene -[:EXPRESSED_IN]-> Tissue`).
- **Persistent graph memory:** verified mechanism claims written back into the graph (`Claim -[:ABOUT|THROUGH|FOR_READOUT|SUPPORTED_BY|DIRECT_ROUTE_EVIDENCE]-> Drug|Gene|Paper`) so separate CLI runs or MCP agent sessions recall prior verdicts and PubMed citations across restarts.

## How it uses Relate

- **Mode:** `directory` (`store/`, 6.2 MB persistent embedded store powered by `relate = "=1.6.0"`).
- **Why this mode:** Relate's directory mode runs fully in-process inside one Rust binary with zero server and zero API keys while persisting Parquet tables and indexes on disk. Pure reads (`check` without `--through`, `claims`, `find`, `influence`, read-only `query`) open the store read-only without touching WAL files; claim verification writes transactionally (`conn.begin()` / `conn.commit()`) with writer-lock retry so later processes recall stored claims immediately.
- **What the graph models:** Seven unified biomedical layers totaling **361,434 relationships**, governed by **5 `NODE_PROPERTY_UNIQUENESS` constraints** (`Gene.symbol`, `Drug.id`, `Disease.id`, `Paper.pmid`, `Tissue.name`), **7 `RANGE`** indexes, **2 `LOOKUP`** indexes, and **1 Lucene `FULLTEXT` index** (`entity_names` over 149,357 embedded aliases across `Gene|Drug|Disease`):

```text
(:Gene {symbol, id, aliases})-[:ACTIVATES|INHIBITS {paper, sources, references, source_count, pmid_count}]->(:Gene)
(:Drug {id, name, aliases})-[:TARGETS {mechanism, action}]->(:Gene)
(:Drug)-[:USED_FOR]->(:Disease {id, name, aliases})
(:Drug)-[:HAS_WARNING]->(:Warning {warning_type, description, toxicity_class, country, efo_term, efo_id, year, references_json})
(:Gene)-[:EXPRESSED_IN]->(:Tissue {name})
(:Claim {text, verdict, drug, through, readout, direct_hops, through_hops, recorded_at})-[:ABOUT]->(:Drug)
(:Claim)-[:THROUGH|FOR_READOUT]->(:Gene)
(:Claim)-[:SUPPORTED_BY|DIRECT_ROUTE_EVIDENCE]->(:Paper {pmid})
```

| Layer in `store/` | Measured count |
|---|---|
| `Gene` / signed signaling | 7,728 `Gene`, 70,389 `ACTIVATES` \| `INHIBITS` |
| `Drug` / `Disease` | 7,464 `Drug`, 19,290 `TARGETS`, 1,074 `Disease`, 6,803 `USED_FOR` |
| FDA safety warnings | 911 deduplicated `Warning` / `HAS_WARNING` |
| GTEx tissue expression | 51 `Tissue`, 264,041 `EXPRESSED_IN` (incl. 406 protein complexes) |
| Aliases & graph memory | 149,357 Lucene-indexed aliases; seeded `(:Claim)` + `(:Paper)` memory |

## Setup and run

**Prerequisites:** Rust toolchain (`rust-toolchain.toml` pins Rust `1.100.0`, satisfying `relate = "=1.6.0"`'s MSRV `1.99`). No external database, no server, and no API key required.

```bash
git clone https://github.com/bionicles/brakecheck
cd brakecheck
cargo install --locked --path crates/brakecheck-cli

# 1. Verify Dupilumab -> STAT6 and test three stated conduits (writes Claims + Papers into Relate)
brakecheck-cli check --drug DUPILUMAB --readout STAT6 --through JAK1 --through GATA3 --through ABAT

# 2. In a fresh process, resolve brand name 'Dupixent' and recall stored graph memory
brakecheck-cli claims --drug Dupixent
```

Actual output from step 1 against the shipped `store/` (~0.4s):

```text
=== BrakeCheck: DUPILUMAB -> STAT6 ===

CONTEXT: target IL4R (ANTAGONIST); approved for: Nasal polyposis, asthma, atopic eczema, bullous pemphigoid, chronic obstructive pulmonary disease (+8 more)

PRIOR GRAPH MEMORY - 1 previously verified claim(s) in Relate:
    [supported] 'DUPILUMAB works through JAK2 to reach STAT6' (recorded 2026-12-11T04:09:10Z; papers: PMID:10776786, PMID:8609418)

Q1 THE PATH - how does the drug's target reach the readout?
    IL4R -ACTIVATES[PMID:8609418]-> JAK2 -ACTIVATES[PMID:10776786]-> STAT6
    (2 hops, paper on every hop)

Q2 THE PUSHBACK - what fights this path?
    14 inbound INHIBITS edges land on path nodes (9 outbound INHIBITS leave path nodes):
    CBL -INHIBITS[PMID:28676638]-> JAK2
    DAB2IP -INHIBITS[PMID:27858941]-> JAK2
    ... and 12 more inbound brakes
    short feedback loops (<= 3 return hops between path nodes):
    JAK2 -ACTIVATES[PMID:26175413]-> JAK1 -ACTIVATES[PMID:12133952]-> IL4R (2 return hops; return sign +1, positive feedback cycle)
    STAT6 -ACTIVATES[PMID:20006706]-> RHOA -ACTIVATES[PMID:11284700]-> PRKCA -ACTIVATES[PMID:27368100]-> JAK2 (3 return hops; return sign +1, positive feedback cycle)

Q3 THE CLAIM CHECK - does the graph agree with a stated mechanism?
    claim: 'DUPILUMAB works through JAK1 to reach STAT6' -> supported (recorded in Relate; direct 2 hops, through JAK1 3 hops)
    claim: 'DUPILUMAB works through GATA3 to reach STAT6' -> detour (recorded in Relate; direct 2 hops, through GATA3 7 hops)
    claim: 'DUPILUMAB works through ABAT to reach STAT6' -> no_conduit_path (recorded in Relate; direct 2 hops, through ABAT None hops)

SIGN PROPAGATION & SENSITIVITY - what if we block IL4R? (horizon 3 hops)
    Intervention (do): block IL4R -> STAT6 goes DOWN
      via IL4R -> JAK2 -> STAT6 (sign -1)
    One hop further out (4 hops) it turns AMBIGUOUS -- a longer opposing detour exists. Direction holds at shorter horizons only.
    Edge-deletion sensitivity: delete JAK2 -> STAT6 => UNCHANGED
      backup route carries it: IL4R -> IRS1 -| PTPN1 -| STAT6

These are predictions from the published graph, not clinical claims.
```

More commands you can run immediately (pass `--store <DIR>` or set `BRAKECHECK_STORE`):

```bash
# Pure-Cypher 4-layer query: unwarned drugs targeting skin-expressed direct activators of STAT6
brakecheck-cli query --cypher "MATCH (d:Drug)-[:TARGETS]->(t:Gene)-[:ACTIVATES]->(s:Gene {symbol:'STAT6'}) WHERE (t)-[:EXPRESSED_IN]->(:Tissue {name:'Skin - Not Sun Exposed (Suprapubic)'}) AND NOT (d)-[:HAS_WARNING]->(:Warning) RETURN DISTINCT d.name AS drug, t.symbol AS target ORDER BY drug LIMIT 10"

# Safety warnings with citations & regional qualification + strict refusal on missing names
brakecheck-cli check --drug Ozempic --readout GLP1R
brakecheck-cli check --drug CERIVASTATIN --readout HMGCR
brakecheck-cli check --drug CODEINE --readout OPRM1

# Horizon-dominant inverse discovery across all 7,464 drugs (JSON or reproducible report folder)
brakecheck-cli influence --readout STAT6 --json
brakecheck-cli influence --readout STAT6 --tissue "Skin - Not Sun Exposed (Suprapubic)"

# Zero-dependency stdio MCP server (6 tools for Claude Desktop / Cursor / agent hosts)
brakecheck-cli --store /absolute/path/to/brakecheck/store mcp

# Run all 54 release tests (incl. 192-readout exact simple-path oracle & MCP cache-invalidation)
cargo test --release --locked
```

## Where the data lives

- **Persistent Relate directory store:** [`store/`](store/) (`6.2 MB`, containing `store/manifest.json`, `store/nodes/*.parquet`, and `store/relationships/*.parquet`). Shipped ready to query cold.
- **Filed public source inputs:** [`data/`](data/) (OmniPath signed directed human signaling + Open Targets 26.12 drugs, indications, safety warnings, GTEx baseline expression, and aliases; see [`data/LICENSE-NOTES.md`](data/LICENSE-NOTES.md)).
- **Full rebuild (~16s):** `brakecheck-cli load` rebuilds `store/` from `data/`; `brakecheck-cli fetch --from-tsv data/omnipath_raw.tsv --out-dir data` re-runs OmniPath filtering offline (see [`INGEST.md`](INGEST.md)).

## More documentation & disclosure

- **[`docs/REFERENCE.md`](docs/REFERENCE.md):** MCP server configuration & tool table, strict resolver safety rules, horizon-dominant `influence` ranking & deterministic artifact spec, Rust library integration example, full 54-test suite breakdown, plain-English limits, and citations.
- **[`INGEST.md`](INGEST.md)** & **[`data/LICENSE-NOTES.md`](data/LICENSE-NOTES.md):** reproducible data pipeline and upstream licenses.
- **[`skill/SKILL.md`](skill/SKILL.md):** operating instructions for AI coding/research agents.
- **[`video/`](video/):** programmatic 1920×1080 demo video builder and narration script.
- **AI Tools Disclosure:** AI coding assistants (Claude and Antigravity / Gemini) were used during development, code review, adversarial testing, and documentation drafting. All architectural decisions, biological data validation, live Relate queries, and test suites were run and verified directly against the workspace and public OmniPath/Open Targets data.
