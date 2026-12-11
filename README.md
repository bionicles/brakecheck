# BrakeCheck

**What connects, and what fights back.**

BrakeCheck loads a signed human gene-signaling network and the full
Open Targets drug layer into [Relate](https://neo4j.com/) (Neo4j's
embeddable graph database) and answers three questions about any drug
by walking the graph in Cypher, with the published paper behind every
hop it walks:

1. **The path**: how does this drug's target reach the disease readout?
2. **The pushback**: what fights that path? (inhibitory edges and
   feedback loops touching it, everything the intervention moves, not
   just the target)
3. **The claim check**: a stated mechanism ("this drug works through
   gene X") is checked against the actual signed paths, and the verdict
   is written back into the graph as a `Claim` node linked to its
   `Drug` and evidence `Paper` nodes, so the graph learns from its own
   queries.

A causation ladder sits on top (Pearl's rungs 2 and 3): perturb the
target (inferred automatically from the drug's Open Targets mechanism,
or overridden with `--direction`) and predict the readout's direction,
then delete an edge and check whether the prediction still holds.
BrakeCheck reports where its own prediction breaks instead of picking a
side, and surfaces FDA Black Box Warnings and market-withdrawal notices
alongside graph hits.

These are predictions from the published graph, not clinical claims.
Nothing here is a cure claim, and nothing comes from a private
dataset. The entry is built only from public data (see
[Sources](#sources)).

## How we use Relate, and why

Relate is the product here, not storage bolted onto a chatbot. The
three questions are graph traversals: shortest signed paths across
multi-target drugs, inhibitory edges touching path nodes, feedback
loops between path nodes, and a claim verdict + evidence papers
written back in an explicit transaction. A flat database or a plain
language-model answer cannot answer the pushback question honestly,
because it needs the wiring, not a summary of it.

This implementation is Rust end to end. Relate ships as a Rust library
(the `relate` crate), and BrakeCheck embeds it in-process: the engine
runs inside the CLI binary and library crate, with no server and no
second runtime.

- **Mode: directory.** The store is a **persistent directory store,
  shipped in this repo** (`store/`, 2.6 MB), pre-loaded with the full
  70,389-edge OmniPath network, all **7,464 Open Targets drugs**,
  **1,074 approved diseases**, **six ONLINE RANGE indexes**, and the
  two demo `Claim` nodes linked to their `Paper` evidence.
- **Why this mode:** the claim check writes its verdict and evidence
  links back into the graph as `Claim` and `Paper` nodes, so the graph
  has to persist between runs, which rules out the in-memory mode; and
  a directory store lets a judge open and inspect the graph cold, with
  no setup beyond the build, which a single file would make less
  transparent. Read-only commands (`find`, `influence`,
  `check --no-write`, read-only `query`) open the store read-only;
  claim write-back uses explicit `conn.begin()` / `conn.commit()`
  transactions (Cypher `BEGIN`/`COMMIT` is a parse error on this
  version).
- **What the graph models:** see [The graph](#the-graph) below.

## Where the data lives

- `store/`: the persistent indexed Relate store this repo ships, full
  Open Targets layer loaded (7,728 `Gene` nodes, 7,464 `Drug` nodes,
  1,074 `Disease` nodes, 96,482+ edges, 6 RANGE indexes). Open it cold,
  or rebuild it in ~2 seconds with `brakecheck-cli load`.
- `data/edges.json`: the signed gene network (70,389 edges over 7,093
  genes and protein complexes), rebuilt from the filed OmniPath pull
  by `fetch`.
- `data/opentargets_mechanisms_full.json` and
  `data/opentargets_diseases_full.json`: the full Open Targets layer
  (default for `load`), with the FDA safety warnings
  (`data/opentargets_drug_warnings.json`), GTEx tissue-expression
  (`data/opentargets_tissue_expression.json`), and alias
  (`data/opentargets_aliases.json`) sidecars beside them in `data/`.
- `data/opentargets_drug_mechanisms.json` and
  `data/opentargets_diseases.json`: the minimal 7-drug / 2-disease
  demo slice used by fast unit tests.

## Quickstart: under five minutes, no API key

Requires a Rust 1.99+ toolchain (`rustup update stable` — required by
`relate = "=1.6.0"`).

```bash
git clone https://github.com/bionicles/brakecheck
cd brakecheck
cargo install --path crates/brakecheck-cli
brakecheck-cli check --drug DUPILUMAB --readout STAT6
```

(`cargo install` puts `brakecheck-cli` on your path in `~/.cargo/bin`.
To run without installing: `cargo build --release`, then
`./target/release/brakecheck-cli`.)

That runs the filed demo pair — Dupilumab, target IL4R, readout STAT6 —
against the shipped store, and exits 0 only if every answer matches the
measured graph values. The defaults point at `./store` and
`data/edges.json` (both overridable with `--store` and `--edges`). A
second run is safe and idempotent: a verdict already recorded under
the same claim text is reported, not duplicated.

Try real questions right away against all 7,464 drugs in the shipped
store:

```bash
# Test any stated mechanism claim (writes Claim + Paper evidence into Relate unless --no-write)
brakecheck-cli check --drug DUPILUMAB --readout STAT6 --through JAK1 --through GATA3 --no-write

# Check a direct agonist via trade name (0-hop + auto-inferred +1 direction + FDA Black Box Warning),
# a multi-target drug (1-hop), or a withdrawn drug (CERIVASTATIN / Baycol)
brakecheck-cli check --drug Ozempic --readout GLP1R --no-write
brakecheck-cli check --drug AFATINIB --readout STAT3 --no-write
brakecheck-cli check --drug CERIVASTATIN --readout HMGCR --no-write

# Structured JSON output for AI agents and pipelines
brakecheck-cli check --drug Dupixent --readout STAT6 --no-write --json

# Inspect the Relate store directly with Cypher (indexes, persisted claims + evidence papers)
brakecheck-cli query --cypher "SHOW INDEXES"
brakecheck-cli query --cypher "MATCH (c:Claim)-[r]->(p:Paper) RETURN c.text, type(r), p.pmid"
```

`--direction -1` or `--direction 1` overrides the perturbation sign
(by default, `check` infers the sign from the drug's Open Targets
`TARGETS.action` in the store, e.g. `-1` for antagonists, inhibitors,
inverse agonists, degraders, blockers; `+1` for agonists, activators,
openers, exogenous replacements). `--remove-edge FROM:TO` tests a
custom Rung 3 edge deletion.

## Finding names, and walking backwards

Two more subcommands round out the set:

- **`find`** looks a drug, gene, or disease name up in the store
  (supports `--json` and `--kind drug|gene|disease`). It is a thin
  window over one shared resolver in the library: exact match first,
  then known aliases (trade names for drugs, previous symbols for
  genes, from Open Targets, with cross-entity canonical-name collisions
  filtered out so one drug never silently aliases to another), then
  prefix, substring, and near-spelling, in that order. Every other
  command resolves missed inputs through the same function:
  `brakecheck-cli find Dupixent` resolves to `DUPILUMAB`,
  `brakecheck-cli find Ozempic` to `SEMAGLUTIDE`,
  `brakecheck-cli find ERBB1` to `EGFR`, and a one-letter typo like
  `DUPILUMABB` resolves too.

- **`influence`** runs the inverse problem: instead of walking
  forward from a drug, it walks backwards from a readout and finds
  every gene that can reach it, with the sign it arrives with, then
  crosses that set with the full drug layer and the FDA warnings
  sidecar (~1.2 seconds on STAT6 or HMGCR across all 7,464 drugs).
  Each run writes a timestamped folder
  (`influence-<READOUT>-<timestamp>/`) holding the complete report
  (`report.md`, the gene layer in distance order), the drug layer
  (`drugs.md`, with the **Direct** section first, a **Safety warnings**
  summary flagging `[WITHDRAWN]` and `[BLACK BOX WARNING]` drugs such
  as cerivastatin/Baycol on HMGCR, and the **Conflicts** group, drugs
  that argue both ways, named as conflicts rather than candidates),
  both layers as tables (`paths.tsv`, `paths_genes.tsv`), two
  self-contained inline-SVG HTML pictures (`subgraph_paths.html`,
  `subgraph_drugs.html`, plus Graphviz `.dot`), a plain-language
  `summary.txt`, a `manifest.json` recording the tool and data
  versions and a SHA-256 hash of every input and artifact, and a
  `reproduce.sh` that replays the run with version pins and stops
  before the analysis if the source data has moved. A `--tissue` flag
  restricts a run to genes and protein complexes expressed in one
  tissue (deriving subunit-intersection expression for OmniPath
  complexes like `PIK3CA_PIK3R1`), and `--no-drugs` writes the gene
  layer only.

`check` and `influence` are variadic: `--drug`, `--readout`, and
`--through` may repeat. Every non-JSON command ends its run with the
same one line printed by a single shared wrapper (and JSON responses
carry it in `"disclaimer"`):
"These are predictions from the published graph, not clinical claims."

## What the demo shows (measured, not illustrative)

Drug **DUPILUMAB**, target **IL4R** (`ANTAGONIST`; approved for atopic
eczema, asthma, nasal polyposis, and 10 other indications), readout
**STAT6**:

- **Q1: the path (2 hops, paper on every hop):**
  `IL4R -ACTIVATES[PMID:8609418]-> JAK2 -ACTIVATES[PMID:10776786]-> STAT6`
- **Q2: the pushback:** 23 `INHIBITS` edges touch the path nodes,
  14 land directly on a path node (e.g. `CBL -INHIBITS[PMID:28676638]-> JAK2`,
  `PTPN1 -INHIBITS[PMID:22156494]-> STAT6`), plus feedback loops
  between path nodes (`IL4R <-> JAK2, IL4R <-> STAT6, JAK2 <-> STAT6`).
- **Q3: the claim check:** "DUPILUMAB works through JAK2 to reach
  STAT6" is **supported** (route through JAK2 is 2 hops, same as the
  direct route) and linked via `[:SUPPORTED_BY]` to `PMID:8609418` and
  `PMID:10776786`. "…works through GATA3…" is **contradicted** (7 hops
  through GATA3 against a 2-hop direct route) and linked via
  `[:CONTRADICTED_BY]` to the direct-route papers. A claim counts as
  supported only when the route through the claimed gene is within
  1 hop of the best direct route. On a graph this connected, a long
  route through almost any gene exists, so plain existence would mean
  nothing.
- **Ladder, rung 2 (doing):** blocking IL4R predicts STAT6 goes
  **DOWN** along `IL4R -> JAK2 -> STAT6` at the near-shortest horizon
  (3 hops). Look one hop further out and it turns **AMBIGUOUS**: a
  detour `IL4R -> JAK1 -> STAT1 -| CREBBP -> STAT6` pushes the other
  way (pinned by the ladder's own test; the demo states the ambiguity
  out loud in its caveat line).
- **Ladder, rung 3 (imagining):** delete the `JAK2 -> STAT6` edge and
  the call is **UNCHANGED**. A backup route carries it
  (`IL4R -> IRS1 -| PTPN1 -| STAT6`: two inhibitions yield a net
  activation, so blocking IL4R still pushes STAT6 down). The headline
  claim does not rest on a single edge.

## The graph

| | |
|---|---|
| Signed gene edges | 70,389 (63,747 `ACTIVATES`, 6,642 `INHIBITS`) |
| Network genes / complexes | 7,093 (plus 635 bare `Gene` nodes for out-of-network drug targets = 7,728 `Gene` nodes) |
| Drugs & indications | 7,464 `Drug` nodes, 1,074 `Disease` nodes, 19,290 `TARGETS`, 6,803 `USED_FOR` |
| Source OmniPath rows | 86,189 published interactions; 70,854 survived filters |
| Indexes | 6 ONLINE RANGE indexes (`Gene.symbol`, `Drug.id`, `Drug.name`, `Disease.id`, `Claim.text`, `Paper.pmid`) |

Schema:

```
(:Gene {symbol})-[:ACTIVATES {paper, sources, references}]->(:Gene)
(:Gene {symbol})-[:INHIBITS  {paper, sources, references}]->(:Gene)
(:Drug {name, id})-[:TARGETS {mechanism, action}]->(:Gene)
(:Drug)-[:USED_FOR]->(:Disease {name, id})
(:Claim {text, verdict, drug, through, readout})-[:ABOUT]->(:Drug)
(:Claim)-[:SUPPORTED_BY | :CONTRADICTED_BY]->(:Paper {pmid})
```

Paths are computed live by traversal, never stored. That is the point.

### How the edges were filed

From OmniPath's signed, directed human interactions. An edge enters
the graph only if it is directed, has exactly one sign
(`is_stimulation` xor `is_inhibition`), has gene symbols on both ends,
carries at least one PMID in its references, and is not a self-loop.
Rows are deduplicated on (source, target, sign), keeping the union of
sources and PMIDs; the printed paper is the first PMID. Counts at each
step are in `data/edges.json` (`rows_raw` 86,189 → `rows_after_filter`
70,854 → `edges_after_dedup` 70,389). Drug, target, disease, warning,
expression, and alias layers come from Open Targets Platform bulk
release **26.12** (see `INGEST.md`).

Rebuild the store yourself (~2.3 seconds):

```bash
brakecheck-cli fetch --out-dir data   # re-download OmniPath + demo Open Targets pull
brakecheck-cli load                   # rebuild indexed store/ with the full 7,464-drug layer
# Or build the minimal 7-drug demo slice:
brakecheck-cli load --mechanisms data/opentargets_drug_mechanisms.json
```

The acceptance path above uses the filed data files, so it does not
need the network.

## What the backward walk shows

Run `brakecheck-cli influence --readout STAT6` (or `HMGCR`, `TNF`,
`PCSK9`) against the shipped store and the shape of the data changes
the answers. On STAT6, **5,079 drugs** touch the readout or a gene
that reaches it, and **about 9 in 10 argue both ways**: they reach
STAT6 with both net signs depending on the route, so they are reported
as conflicts, not candidates. Sign and existence alone saturate on a
graph this connected; that is a measured property of the data, printed
on the face of every report. Drugs that target the readout itself are
reported first, and they behave the way a pharmacologist expects:
atorvastatin sits in HMGCR's Direct list while cerivastatin (Baycol)
is flagged `[WITHDRAWN]` beside it for rhabdomyolysis; adalimumab sits
in TNF's Direct list; evolocumab, alirocumab, and inclisiran sit in
PCSK9's Direct list even though only one upstream gene reaches PCSK9
within six hops in OmniPath.

## Library integration (Rust)

`crates/brakecheck` is a standalone, serde-ready Rust library with no
Parquet/Arrow dependencies in default builds (the bulk Open Targets
converter binaries are gated behind `--features ot-convert`). Every
domain type (`CheckReport`, `PathResult`, `Brake`, `Prediction`,
`Counterfactual`, `Preimage`, `DrugPath`, `DrugWarning`, `Match`,
`LoadCounts`) derives `Serialize` and `Deserialize`:

```rust
use std::path::Path;
use brakecheck::{check, ladder, store, warnings};

let db = store::open_store_read_only(Path::new("store"))?;
let mut conn = db.connect()?;
let adj = ladder::load_graph(Path::new("data/edges.json"))?;
let warn_map = warnings::load_warnings_map(Path::new("data/edges.json"))?
    .map(|(_, _, m)| m);

let mut opts = check::CheckOptions::new("DUPILUMAB", "STAT6");
opts.through = vec!["JAK1".into(), "GATA3".into()];
opts.write_back = false;

let report = check::run_check(&mut conn, &adj, warn_map.as_ref(), &opts)?;
println!("{}", serde_json::to_string_pretty(&report)?);
```

For AI agent integration via CLI, see [`skill/SKILL.md`](skill/SKILL.md)
and use `--json` on `check`, `find`, and `query`.

## Tests

```bash
cargo test --release
```

The test suite (~8 seconds) verifies:
- Q1–Q3, `:Paper` evidence write-back, all 6 RANGE indexes, multi-target
  shortest paths (`AFATINIB / STAT3`), direct 0-hop hits
  (`GEFITINIB / EGFR`), and the `check::run_check` library facade.
- Pearl's ladder rungs 2 and 3 against filed graph values, plus signed
  witness formatting.
- OmniPath ingest filtering and dedup reproducing all 70,389 filed edges.
- Name resolver tiers and cross-entity canonical collision filtering.
- Pharmacology `action_sign` classification (including `INVERSE AGONIST`,
  `DEGRADER`, `NEGATIVE ALLOSTERIC MODULATOR`, `OPENER`, exogenous
  gene/protein replacements), protein complex subunit tissue expression,
  FDA safety warning annotations, influence artifacts, `reproduce.sh`,
  and SHA-256 `manifest.json` verification.
- End-to-end CLI tests (`check`, `--through`, `--json`, `find`, `query`,
  `influence`, variadic flags, and the single shared disclaimer rule),
  plus runnable rustdoc doc-tests.

## Project layout

A Cargo workspace with two crates:

- `crates/brakecheck`: the library. Modules: `check` (high-level facade),
  `store` (indexed Relate store build/open), `queries` (Q1–Q3 Cypher
  traversals + `Claim`/`Paper` write-back), `ladder` (Pearl's rungs 2–3
  and inverse `preimage`), `resolve` (shared name resolver), `warnings`
  (FDA Black Box & withdrawal sidecar), `tissue` (GTEx expression +
  complex subunit intersection), `report` (influence folder writers),
  `manifest` (SHA-256 run manifest), `omnipath`, `opentargets`. Optional
  `ot_*` bulk converter binaries sit under `--features ot-convert`.
- `crates/brakecheck-cli`: the `brakecheck-cli` binary (clap), with
  subcommands `fetch`, `load`, `check`, `find`, `query`, and `influence`.
- `data/`: the filed OmniPath edge list and raw TSV, full Open Targets
  drug/disease layers, demo slice, and warnings/tissue/alias sidecars.
- `store/`: the shipped persistent indexed Relate store (open it cold).
- `skill/SKILL.md`: agent skill instructions for operating BrakeCheck.
- `INGEST.md`: full reproducible ingest recipe.

## A note on the engine version

The workspace pins `relate = "=1.6.0"` and sets `rust-version = "1.99"`.
The published 1.5.0 facade crate no longer compiles because its
`relate-*` sub-crate ranges (`^1.5.0`) float up to 1.6.0, which added
error variants unhandled by 1.5.0. The coherent pinned set is 1.6.0.

## Limits, stated plainly

- Predictions come from the published graph, not from patients.
  "STAT6 goes down" means the graph says so.
- Sign prediction is only sound where the paths agree. At 4 hops the
  demo pair turns ambiguous, and the demo reports that instead of
  picking a side.
- EGFR–STAT3 is ambiguous even at 2 hops (`EGFR -> STAT3` vs
  `EGFR -| PKM -> STAT3`), so Dupilumab → STAT6 remains the clearest
  monotone demo pair.
- Bulk RNA-seq tissue expression covers 6,171 network genes directly
  plus 406 protein complexes via subunit intersection (across 51 GTEx
  tissues); genes outside GTEx or with incomplete complex coverage are
  treated conservatively as unexpressed under `--tissue`.
- Relate is young, and its store format and API may change between
  releases.

## Sources

- OmniPath signed directed interactions: Turei et al., *Nature
  Methods* 2016; 2026 update, *Nucleic Acids Research*
  54(D1):D652–D660. https://omnipathdb.org/ Each original resource
  keeps its own license; `sources` and `references` travel on every
  shipped edge, so attribution travels with the data.
- Open Targets Platform (bulk release 26.12): drug mechanisms,
  approved clinical indications, drug warnings, baseline tissue
  expression, and synonyms/aliases.
- Relate by Neo4j: the `relate` crate, version 1.6.0, from crates.io.

Built for the Relate by Neo4j Hackathon ("Context, connected"),
Devpost.
