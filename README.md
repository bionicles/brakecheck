# BrakeCheck

**What connects, and what fights back.**

BrakeCheck loads a signed gene-relationship network into
[Relate](https://neo4j.com/) (Neo4j's embeddable graph database) and
answers three questions about a drug by walking the graph in Cypher,
with the published paper behind every hop it walks:

1. **The path**: how does this drug's target reach the disease readout?
2. **The pushback**: what fights that path? (inhibitory edges and
   feedback loops touching it, everything the intervention moves, not
   just the target)
3. **The claim check**: a stated mechanism ("this drug works through
   gene X") is checked against the actual signed paths, and the verdict
   is written back into the graph as a `Claim` node linked to its
   evidence, so the graph learns from its own queries.

A causation ladder sits on top (Pearl's rungs 2 and 3): block the
target and predict the readout's direction, then delete an edge and
check whether the prediction still holds. The demo reports where its
own prediction breaks instead of picking a side.

These are predictions from the published graph, not clinical claims.
Nothing here is a cure claim, and nothing comes from a private
dataset. The entry is built only from public data (see
[Sources](#sources)).

A 108-second demo video walks through all three questions and the
ladder. The video was built in code, not screen-recorded; its build
scripts, narration script, and the captured binary output its panels
were rendered from live in [video/](video/).

## How we use Relate, and why

Relate is the product here, not storage bolted onto a chatbot. The
three questions are graph traversals: shortest signed paths, inhibitory
edges outward from path nodes, feedback loops between path nodes, and a
claim verdict written back in a transaction. A flat database or a plain
language-model answer cannot answer the pushback question honestly,
because it needs the wiring, not a summary of it.

This implementation is Rust end to end. Relate ships as a Rust library
(the `relate` crate), and BrakeCheck embeds it in-process: the engine
runs inside the CLI binary, with no server and no second runtime.

- **Mode: directory.** The store is a **persistent directory store,
  shipped in this repo** (`store/`, 1.9 MB).
- **Why this mode:** the claim check writes its verdict back into the
  graph as a `Claim` node, so the graph has to persist between runs,
  which rules out the in-memory mode; and a directory store lets a
  judge open and inspect the graph cold, with no setup beyond the
  build, which a single file would make less transparent. The claim
  write-back uses the crate's explicit transaction calls
  (`conn.begin()` and `conn.commit()`); Cypher `BEGIN`/`COMMIT` is a
  parse error on this version, so the code never uses it.
- **What the graph models:** see [The graph](#the-graph) below.

## Where the data lives

- `store/`: the persistent Relate store this repo ships, demo layer
  loaded (7 drugs, 2 diseases). Open it cold, or rebuild it with
  `brakecheck-cli load`.
- `data/edges.json`: the signed gene network (70,389 edges over 7,093
  genes), rebuilt from the filed OmniPath pull by `fetch`.
- `data/opentargets_drug_mechanisms.json` and
  `data/opentargets_diseases.json`: the filed demo drug layer.
- `data/opentargets_mechanisms_full.json` and
  `data/opentargets_diseases_full.json`: the full Open Targets layer
  (see [The full drug layer](#the-full-drug-layer)), with the warnings,
  tissue-expression, and alias sidecars beside them in `data/`.

## Quickstart: under five minutes, no API key

Requires a stable Rust toolchain (cargo).

```bash
git clone <this repo>
cd brakecheck
cargo install --path crates/brakecheck-cli
brakecheck-cli check --drug DUPILUMAB --readout STAT6
```

(`cargo install` puts a `brakecheck-cli` command on your path, in
`~/.cargo/bin`. To run without installing instead:
`cargo build --release`, then `./target/release/brakecheck-cli`.)

That runs the scripted demo on the filed pair, Dupilumab, target
IL4R, readout STAT6 in atopic eczema, against the shipped store, and
exits 0 only if every answer matches the values measured when the
queries were filed. The defaults point at the shipped files: the store
at `./store` and the edge list at `data/edges.json` (the ladder reads
it directly); both can be overridden with `--store` and `--edges`. A
second run is safe: a verdict already recorded under the same claim
text is reported, not duplicated.

```bash
brakecheck-cli check --no-write   # print the verdicts, do not write them back
brakecheck-cli check --drug DUPILUMAB --readout STAT6 --direction 1
brakecheck-cli query --cypher "MATCH (d:Drug)-[:TARGETS]->(t:Gene) RETURN d.name, t.symbol"
```

The free-form `query` subcommand runs one Cypher query against the
shipped store and prints its rows.

## Finding names, and walking backwards

Two more subcommands round out the set:

- **`find`** looks a drug, gene, or disease name up in the store. It
  is a thin window over one shared resolver in the library: exact
  match first, then known aliases (trade names for drugs, previous
  symbols for genes, from Open Targets), then prefix, substring, and
  near-spelling, in that order. Every other command resolves its
  inputs through the same function: a name that misses does not fail
  flat. One clean answer and the command proceeds, saying what it
  resolved your word to; several plausible answers and it lists them
  and stops; none and it shows the closest it has.
  `brakecheck-cli find Dupixent` resolves to DUPILUMAB via its trade
  name. A one-letter typo like `DUPILUMABB` resolves when passed as
  an input to `check` or `influence`; `find` itself reports the
  closest match and exits non-zero rather than guessing.

- **`influence`** runs the inverse problem: instead of walking
  forward from a drug, it walks backwards from a readout and finds
  every gene that can reach it, with the sign it arrives with, then
  crosses that set with the drug layer. Each run writes a
  timestamped folder (`influence-<READOUT>-<timestamp>/`) holding
  the complete report (`report.md`, the gene layer in distance
  order), the drug layer (`drugs.md`, with the Direct section,
  drugs that target the readout itself, first, and the conflicts
  group, drugs that argue both ways, named as conflicts rather than
  candidates), both layers as tables (`paths.tsv`,
  `paths_genes.tsv`), two self-contained subgraph pictures
  (`subgraph_paths.html`, `subgraph_drugs.html`, plus a Graphviz
  `.dot`), a plain-language `summary.txt`, a `manifest.json`
  recording the tool and data versions and a hash of every input
  and artifact, and a `reproduce.sh` that replays the run with
  version pins and stops before the analysis if the source data
  has moved. A `--tissue` flag restricts a run to genes expressed
  in one tissue, and `--no-drugs` writes the gene layer only.

`check` and `influence` are variadic: `--drug` and `--readout` may
repeat, and every drug × readout pair (or every readout) runs. The
single-value demo above is unchanged. Every command ends its run
with the same one line, printed by a single shared wrapper:
"These are predictions from the published graph, not clinical
claims."

## What the demo shows (measured, not illustrative)

Drug **DUPILUMAB**, target **IL4R**, readout **STAT6**:

- **Q1: the path (2 hops, paper on every hop):**
  `IL4R -ACTIVATES[PMID:8609418]-> JAK2 -ACTIVATES[PMID:10776786]-> STAT6`
- **Q2: the pushback:** 23 `INHIBITS` edges touch the path nodes,
  14 land directly on a path node (e.g. `CBL -INHIBITS[PMID:28676638]-> JAK2`,
  `PTPN1 -INHIBITS[PMID:22156494]-> STAT6`), plus feedback loops
  between the path nodes.
- **Q3: the claim check:** "DUPILUMAB works through JAK2 to reach
  STAT6" is **supported** (route through JAK2 is 2 hops, same as the
  direct route). "…works through GATA3…" is **contradicted** (7 hops
  through GATA3 against a 2-hop direct route). A claim counts as
  supported only when the route through the claimed gene is within
  1 hop of the best direct route. On a graph this connected, a long
  route through almost any gene exists, so plain existence would mean
  nothing.
- **Ladder, rung 2 (doing):** blocking IL4R predicts STAT6 goes
  **DOWN** along IL4R → JAK2 → STAT6 at the near-shortest horizon
  (3 hops). Look one hop further out and it turns **ambiguous**: a
  detour through JAK1 → STAT1 → CREBBP pushes the other way (that
  detour is pinned by the ladder's own test; the demo states the
  ambiguity out loud in its caveat line).
- **Ladder, rung 3 (imagining):** delete the JAK2 → STAT6 edge and the
  call is **unchanged**. A backup route carries it
  (IL4R → IRS1 → PTPN1 ⊣ STAT6). The headline claim does not rest on
  a single edge.

## The graph

| | |
|---|---|
| Signed edges | 70,389 (63,747 ACTIVATES, 6,642 INHIBITS) |
| Genes | 7,093 |
| Source rows | 86,189 published OmniPath interactions; 70,854 survived the filters below |

Schema:

```
(:Gene {symbol})-[:ACTIVATES {paper, sources, pmids}]->(:Gene)
(:Gene {symbol})-[:INHIBITS  {paper, sources, pmids}]->(:Gene)
(:Drug {name})-[:TARGETS]->(:Gene)
(:Drug)-[:USED_FOR]->(:Disease)
(:Claim {text, verdict})-[:ABOUT]->(:Drug)
(:Claim)-[:SUPPORTED_BY | :CONTRADICTED_BY]->(:Paper)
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
70,854 → `edges_after_dedup` 70,389). Drug, target, and disease links
come from Open Targets (`data/opentargets_diseases.json`,
`data/opentargets_drug_mechanisms.json`). The full ingest recipe,
including the exact OmniPath query, is in `INGEST.md`.

Rebuild it yourself:

```bash
brakecheck-cli fetch --out-dir data   # re-download the OmniPath pull and rebuild data/edges.json
brakecheck-cli load   # rebuild store/ from data/edges.json and the filed drug mechanisms
```

`load` rebuilds `store/` from the edge list and adds the drug layer;
the shipped store is the output of that command on the shipped edge
list. The acceptance path above uses the filed data files, so it does
not need the network.

## The full drug layer

The demo files above carry 7 drugs for two diseases, enough for the
scripted demo. The repo also files the complete Open Targets drug
layer, converted from the Platform's bulk release (see `INGEST.md`):
every drug with a known mechanism, its targets, and its approved
diseases. Load it instead of the demo layer with:

```bash
brakecheck-cli load --mechanisms data/opentargets_mechanisms_full.json --diseases data/opentargets_diseases_full.json
```

That store holds **7,464 drugs, 1,074 diseases, 19,290 TARGETS
edges, and 6,803 USED_FOR edges**. 635 of the target genes sit
outside the OmniPath network; they load as bare Gene nodes with no
wiring, so questions about them answer "no path" honestly rather
than failing. Sidecar files travel with the layer: drug warnings
(`data/opentargets_drug_warnings.json`), tissue expression
(`data/opentargets_tissue_expression.json`), and the alias table
the resolver uses (`data/opentargets_aliases.json`). The demo files
remain the default, so the quickstart above is untouched.

## What the backward walk shows

Run `influence` against the full layer and the shape of the data
changes the answers. On STAT6, **5,079 drugs** touch the readout or
a gene that reaches it, and **about 9 in 10 argue both ways**: they
reach STAT6 with both net signs depending on the route, so they are
reported as conflicts, not candidates. Sign and existence alone
saturate on a graph this connected; that is a measured property of
the data, printed on the face of every report. Drugs that target
the readout itself are reported first, and they behave the way a
pharmacologist expects: atorvastatin sits in HMGCR's Direct list,
adalimumab in TNF's. And the walk is honest about thin data: only
one gene reaches PCSK9 within six hops and no drug touches that
set, because PCSK9 has almost no signed upstream wiring in the
source data.

## Tests

```bash
cargo test --release
```

The test suite ports the prototype's checks: the three questions and
the ladder rungs asserted against the filed values above, the filed
edge counts (70,389 edges), and an ingest check on the filtering
rules. It also pins the resolver's ranking tiers (exact, alias,
prefix, substring, near-spelling) and the influence folder's
artifacts and manifest hashes. A changed graph fails loudly instead
of quietly changing the story.

## Project layout

A Cargo workspace with two crates:

- `crates/brakecheck`: the library. One module per job: `omnipath`
  (download, filter, dedup), `opentargets` (the drug and disease
  layer), `store` (build and open the Relate store, add the drug
  layer), `queries` (the path, the pushback, the claim check),
  `ladder` (sign prediction and the delete-an-edge test), `resolve`
  (the shared name resolver behind `find` and every command's
  inputs), `report` (the influence folder: report, tables,
  pictures, summary, reproduce script), `manifest` (the run
  manifest and its hashes), `tissue` (the tissue-expression
  sidecar). The `ot_*` binaries in the same crate convert the Open
  Targets bulk release into the full-layer files.
- `crates/brakecheck-cli`: the `brakecheck-cli` binary (clap), with
  subcommands `fetch`, `load`, `check`, `query`, `find`, and
  `influence` over the library.
- `data/`: the filed edge list, the Open Targets demo pulls, the
  full drug layer, and its warnings, tissue, and alias sidecars.
- `store/`: the shipped persistent Relate store (open it cold).
- `INGEST.md`: the ingest recipe, so the load is reproducible.

## A note on the engine version

The port pins `relate = "=1.6.0"`, exactly, and the pin is a real-world
one. The published 1.5.0 facade crate no longer compiles: its
requirements on the `relate-*` sub-crates (`^1.5.0`) now float up to
1.6.0, and 1.6.0 added error variants that the 1.5.0 facade's
exhaustive matches do not handle. The coherent pinned set is 1.6.0, so
that is what this repo builds against. If you bump the pin, expect to
re-check the transaction API and the Cypher dialect notes above.

## Limits, stated plainly

- Predictions come from the published graph, not from patients.
  "STAT6 goes down" means the graph says so.
- Sign prediction is only sound where the paths agree. At 4 hops the
  demo pair turns ambiguous, and the demo reports that instead of
  picking a side.
- The EGFR backup pair was probed and is ambiguous even at 3 hops for
  STAT3, MYC and CCND1, so Dupilumab stays the demo pair.
- Relate is young, and its version story moves fast (see the pinning
  note above). The store format and API may change between releases.

## Sources

- OmniPath signed directed interactions: Turei et al., *Nature
  Methods* 2016; 2026 update, *Nucleic Acids Research*
  54(D1):D652–D660. https://omnipathdb.org/ Each original resource
  keeps its own license; `sources` and `references` travel on every
  shipped edge, so attribution travels with the data. The edge list is
  derived, not ours.
- Open Targets Platform: drug, target, and disease links.
- Relate by Neo4j: the `relate` crate, version 1.6.0, from crates.io.

Built for the Relate by Neo4j Hackathon ("Context, connected"),
Devpost. Deadline December 11, 2026, 9:00 pm ET; this entry targets
submission December 10.
