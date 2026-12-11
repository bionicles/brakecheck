---
name: brakecheck
description: Operate the BrakeCheck CLI (brakecheck-cli) — check a drug mechanism claim against a signed gene network held in Relate, Neo4j's embedded database, inspect FDA drug safety warnings, resolve trade names/aliases with `find`, and map every gene and drug that can influence a readout with `influence`. Use when asked to verify how a drug's target reaches a readout, what pushes back on that path, whether a stated mechanism is supported by the published wiring, or what could move a given gene up or down.
---

# BrakeCheck CLI

## What it is

BrakeCheck loads a signed gene network (70,389 directed `ACTIVATES` / `INHIBITS`
edges over 7,093 human genes and protein complexes from OmniPath, each edge
carrying its paper) into Relate, the embedded graph database from Neo4j, and
attaches the full Open Targets drug layer (7,464 drugs, 1,074 approved diseases,
19,290 `TARGETS` edges, 6,803 `USED_FOR` edges) plus sidecars for FDA drug
warnings (Black Box Warnings & market withdrawals), GTEx tissue expression,
and aliases/trade names. On top of that indexed graph it answers four kinds of
question:

1. **Lookup (`find`)** — resolve trade names, previous gene symbols, or typos
   to canonical store names.
2. **Path & pushback (`check`)** — how does a drug's target reach a readout
   (including direct 0-hop targeting and multi-target shortest path), what
   inhibits or feeds back on that path, and what FDA safety warnings apply?
3. **Claim check (`check --through <GENE>`)** — does the published wiring agree
   with a stated mechanism, with verdicts persisted back into Relate as
   `(:Claim)` nodes linked to `(:Drug)` and evidence `(:Paper)` nodes?
4. **Influence (`influence`)** — the inverse problem: which genes and drugs can
   reach a given readout at all, and with what net sign and tissue support?

Every output is a prediction from the published graph, not a clinical claim.

## Install and setup

Requires Rust 1.99+ (`rustup update stable`).

```bash
git clone https://github.com/bionicles/brakecheck
cd brakecheck
cargo install --path crates/brakecheck-cli   # puts brakecheck-cli in ~/.cargo/bin
```

Without installing: `cargo build --release`, then run
`./target/release/brakecheck-cli`.

Global options come before or after the subcommand; defaults point at the
shipped files (including the indexed full-layer `store/`), so from the repo
root most runs need no path flags at all:

- `--store <DIR>` — the Relate directory store (default `store`). Read-only
  commands (`find`, `influence`, `check --no-write`, read-only `query`) open
  the store read-only; `check` without `--no-write` persists `Claim` + `Paper`
  verdicts into it, and `load` rebuilds it.
- `--edges <FILE>` — the signed edge file (default `data/edges.json`).

## Commands

| Command | Purpose |
|---|---|
| `fetch` | Download OmniPath + Open Targets demo pulls into `data/` |
| `load` | Build the indexed Relate store from `data/edges.json` + Open Targets drug layer |
| `check` | Run Q1–Q3, Pearl's causal ladder, and safety warning lookup (`--json` supported) |
| `find` | Resolve a drug, gene, or disease name, trade name, alias, or typo (`--json` supported) |
| `query` | Run one Cypher query against the Relate store (`--cypher "..."`, `--json` supported) |
| `influence` | Inverse walk: find every gene and drug that can reach a readout |

Demo invocation (Dupilumab → IL4R → STAT6 in atopic eczema):

```bash
brakecheck-cli check --drug DUPILUMAB --readout STAT6
```

## Running a claim check

```bash
brakecheck-cli check [--drug NAME]... [--readout GENE]...
                     [--through GENE]... [--direction -1|1]
                     [--remove-edge FROM:TO] [--no-write] [--json]
```

- `--drug`, `--readout`, and `--through` are repeatable and resolve through
  the shared name resolver (trade names like `Dupixent` or `Lipitor`, previous
  symbols like `ERBB1`, and one-letter typos).
- `--direction` defaults to the drug's Open Targets action sign on the Q1
  target (`-1` for inhibitors/antagonists/inverse agonists/blockers/degraders,
  `+1` for agonists/activators/openers/exogenous replacements), falling back
  to `-1` when unknown. Pass `--direction -1` or `--direction 1` to override.
- `--through GENE` tests any stated mechanism claim ("`<drug>` works through
  `<gene>` to reach `<readout>`") and writes the verdict + evidence `(:Paper)`
  links back into Relate unless `--no-write` is set.
- `--remove-edge FROM:TO` tests a custom Rung 3 counterfactual edge deletion
  (default: last hop of the Q1 path).
- `--json` emits the complete structured `CheckReport` JSON (including safety
  warnings, approved indications, path, brakes, claims, ladder, and disclaimer),
  ideal for AI agents and scripts.

Output parts:

- **SAFETY WARNING** (when present): FDA Black Box Warnings and market
  withdrawals from `data/opentargets_drug_warnings.json` (e.g. `MOBOCERTINIB`
  flags `[WITHDRAWN]`).
- **CONTEXT**: the target's Open Targets action and approved disease indications.
- **Q1, the path**: shortest signed route across all targets of the drug to the
  readout, with sign and paper (PMID) on every hop (0 hops if direct target).
- **Q2, the pushback**: `INHIBITS` edges touching path nodes plus feedback
  loops among them.
- **Q3, the claim check**: graded **supported** (within 1 hop of the shortest
  direct route), **contradicted** (detour > direct + 1), or **no path**,
  persisted as `(:Claim)-[:ABOUT]->(:Drug)` and
  `(:Claim)-[:SUPPORTED_BY | :CONTRADICTED_BY]->(:Paper)`.
- **The ladder**: Rung 2 intervention direction with signed witnesses (`->` for
  activates, `-|` for inhibits), 1-hop horizon sensitivity check (reports
  `AMBIGUOUS` when a longer detour disagrees), and Rung 3 edge-deletion
  counterfactual (`UNCHANGED` / `PATH VANISHES` / `PREDICTION FLIPS` /
  `AMBIGUITY RESOLVES`).

## Running find and query

```bash
brakecheck-cli find Dupixent                # resolves trade name -> DUPILUMAB
brakecheck-cli find Lipitor --json          # structured JSON matches
brakecheck-cli find ERBB1 --kind gene       # previous symbol -> EGFR
brakecheck-cli query --cypher "SHOW INDEXES"
brakecheck-cli query --cypher "MATCH (c:Claim)-[r]->(p:Paper) RETURN c.text, type(r), p.pmid" --json
```

## Running influence

```bash
brakecheck-cli influence [--readout GENE]... [--max-hops N]
                         [--out DIR] [--no-drugs] [--tissue NAME]
```

`--readout` defaults to `STAT6` (repeatable), `--max-hops` to `6`. The
terminal prints per-distance counts, drug & safety-warning counts, and the
output folder path (`influence-<READOUT>-<YYYYMMDD-HHMMSS>/`). `--no-drugs`
writes gene routes only. `--tissue NAME` restricts the traversal to genes and
protein complexes expressed in that tissue (subunit intersection is derived
automatically for OmniPath complexes like `PIK3CA_PIK3R1`).

Folder contents:

- `report.md` — complete gene pre-image in distance order with provenance stamp.
- `drugs.md` — Direct hits first (distance 0), safety warnings summary (with
  `[WITHDRAWN]` / `[BLACK BOX WARNING]` inline tags), Conflicts group first
  (drugs arguing both ways), directional groups, per-distance details, and
  tissue-complete grouping.
- `paths.tsv` & `paths_genes.tsv` — flat TSV tables.
- `subgraph_paths.html`, `subgraph_drugs.html`, `subgraph_drugs.dot` —
  self-contained inline-SVG HTML and Graphviz DOT pictures.
- `summary.txt` — top routes in plain sentences.
- `reproduce.sh` — version- and SHA-256-pinned reproduction script.
- `manifest.json` — written last: tool version/commit, run settings, input
  SHA-256 hashes, and every artifact's SHA-256 and byte size. **Verify
  artifacts against `manifest.json` before citing numbers from a folder.**

## Interpretation rules — do not break these

- **Sign algebra**: a path's net sign is the product of its hop signs (two
  inhibitions make an activation). Inverse agonists, blockers, degraders,
  inhibitors, antagonists, and negative modulators push their target down (`-1`);
  agonists, activators, openers, positive modulators, and exogenous gene/protein
  replacements push their target up (`+1`). Always use `net_effect`.
- **Both signs means undecided.** Report drugs or genes with both net signs as
  conflicts/ambiguous — never cherry-pick one sign.
- **Safety warnings travel with hits.** Never present a `[WITHDRAWN]` or
  `[BLACK BOX WARNING]` drug as a clean candidate without naming its warning.
- **Shorter and better-evidenced routes outrank long stitched ones.** Always
  quote the ladder's 1-hop sensitivity line when a call turns ambiguous one hop
  further out.
- **No path means no published route in this data**, not proof of biological
  absence.
- **Never present an output as clinical advice.** Outputs describe the
  published OmniPath/Open Targets graph only.

## The disclaimer rule

Every non-JSON run ends with one line (and every JSON response carries it in
`disclaimer`):

> These are predictions from the published graph, not clinical claims.

Keep all commentary scoped to the published wiring ("in the published wiring, …").
