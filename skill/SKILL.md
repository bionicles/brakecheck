---
name: brakecheck
description: Operate the BrakeCheck CLI (brakecheck-cli) — check a drug mechanism claim against a signed gene network held in Relate, Neo4j's embedded database, and map every gene and drug that can influence a readout with `influence`. Use when asked to verify how a drug's target reaches a readout, what pushes back on that path, whether a stated mechanism is supported by the published wiring, or what could move a given gene up or down.
---

# BrakeCheck CLI

## What it is

BrakeCheck loads a signed gene network (70,389 directed ACTIVATES / INHIBITS
edges over 7,093 human genes, from OmniPath, each edge carrying its paper)
into Relate, the embedded database from Neo4j, and adds a drug layer from
Open Targets (drugs, their target genes, and the diseases they are approved
for). On top of that graph it answers three kinds of question:

1. **Path** — how does a drug's target reach a readout, hop by hop?
2. **Claim check** — does the published wiring agree with a stated mechanism?
3. **Influence** — the inverse problem: which genes, and which drugs, can
   reach a given readout at all, and with what net sign?

Every output is a prediction from the published graph, not a clinical claim.

## Install and setup

```bash
git clone https://github.com/bionicles/brakecheck
cd brakecheck
cargo install --path crates/brakecheck-cli   # puts brakecheck-cli in ~/.cargo/bin
```

Without installing: `cargo build --release`, then run
`./target/release/brakecheck-cli`.

Global options come before or after the subcommand; defaults are the shipped
files, so from the repo root most runs need no paths at all:

- `--store <DIR>` — the Relate directory store (default `store`). Treat it as
  state: `check` writes verdicts into it, and `load` rebuilds it.
- `--edges <FILE>` — the signed edge file (default `data/edges.json`).

Data lifecycle: `fetch` downloads OmniPath + Open Targets into data files
(`--out-dir`, default `data`); `load` rebuilds the store from the edge list
and adds the drug layer from the filed mechanisms file (`--mechanisms`,
default `data/opentargets_drug_mechanisms.json`). A shipped store and edge
file are in the repo, so neither is needed just to run the demo.

## Commands

| Command | Purpose |
|---|---|
| `fetch` | Download OmniPath + Open Targets into data files |
| `load` | Build the store from the edge list and add the drug layer |
| `check` | Run the claim check for one drug / readout pair |
| `query` | Run one Cypher query against the store (`--cypher "..."`) |
| `influence` | Find every gene that can reach a readout (newest command) |

Demo invocation (the filed pair, Dupilumab → IL4R → STAT6 in atopic eczema):

```bash
brakecheck-cli check --drug DUPILUMAB --readout STAT6
```

## Running a claim check

```bash
brakecheck-cli check [--drug NAME] [--readout GENE]
                     [--direction -1|1] [--no-write]
```

Defaults are the demo pair. `--direction -1` (default) means the drug blocks
its target; `1` means it switches the target on.

Output has four parts:

- **Q1, the path**: the shortest signed route from the drug's target to the
  readout, each hop printed with its sign and its paper (PMID).
- **Q2, the pushback**: the INHIBITS edges that touch the path's nodes, and
  the feedback loops among them — what fights the path.
- **Q3, the claim check**: stated claims are graded **supported** (the route
  through the named gene is as short as the direct route) or **contradicted**
  (the claimed route is much longer than the direct one). By default each
  verdict is written back into the store as a Claim node; `--no-write` prints
  verdicts without recording them.
- **The ladder**: block the target and predict the readout. Rung 2 gives a
  direction (for the demo: STAT6 goes DOWN). The tool then looks one hop
  further out and says so if the call flips — the demo prints that the call
  turns **AMBIGUOUS** at the longer horizon, because a detour pushes the
  other way. Rung 3 deletes the key edge and reports whether the call is
  **UNCHANGED** via a backup route.

A clean demo run ends with `DEMO OK` and exit code 0, which means every
answer matched the values filed when the queries were verified. The last
line of every run is the disclaimer (see below).

## Running influence

```bash
brakecheck-cli influence [--readout GENE] [--max-hops N]
                         [--out DIR] [--no-drugs] [--tissue NAME]
```

`--readout` defaults to STAT6, `--max-hops` to 6. The terminal prints only a
per-distance summary; the full result lands in a timestamped folder
`influence-<READOUT>-<YYYYMMDD-HHMMSS>/` under `--out` (default: current
directory). `--no-drugs` writes gene routes only. `--tissue NAME` restricts
the run to genes expressed in that tissue and needs the tissue sidecar file
next to the edge file; without the sidecar the run says so and proceeds
unfiltered.

Folder contents:

- `report.md` — the gene pre-image, complete, in distance order: counts by
  distance and sign class, then every gene with a shortest witness path per
  sign. Its header is the provenance stamp (time, tool version, edge and
  drug counts, hop cap).
- `drugs.md` — the drugs whose targets sit in the pre-image, with full
  routes and net effects. Read the **conflicts group first**: drugs that
  reach the readout with both net signs are listed there, before the
  pushes-down and pushes-up groups.
- `paths.tsv` — one row per drug path (drug, target, action, distance, path
  sign, net effect, the path's genes, the per-hop signs).
- `paths_genes.tsv` — one row per pre-image gene (gene, distance, sign
  class, witness path per sign).
- `subgraph_paths.html` — picture of the whole gene pre-image, layered by
  distance. `subgraph_drugs.html` / `subgraph_drugs.dot` — picture of the
  drug paths only. The report header states how many nodes each picture
  holds against the full set.
- `summary.txt` — the top routes as plain sentences, scoped to the wiring.
- `manifest.json` — written last: tool version, the run's settings, the
  inputs actually read with their SHA-256 hashes and counts, and every
  artifact in the folder with its hash and size. **Verify the artifacts
  against the manifest before citing numbers from a folder.**

## Interpretation rules — do not break these

- **Sign algebra**: a path's net sign is the product of its hop signs. Two
  inhibitions make an activation. A drug that blocks a gene which switches
  the readout on points the readout down; blocking an inhibitor points it
  up. Use the `net_effect` column, not your impression of the route.
- **Both signs means undecided.** If a gene or drug reaches the readout with
  both net signs, the graph argues both ways. Report it as both-ways
  (ambiguous / a conflict), never pick the sign that suits the story. This
  is the common case, not an edge case: at wide horizons most well-connected
  genes are both-signs.
- **Shorter and better-evidenced routes outrank long stitched ones.** A
  2-hop route with a paper on every hop outweighs a 7-hop route assembled
  from single papers. Distance is the first sort; the ladder's one-hop
  sensitivity line is part of any prediction you quote — a call that flips
  one hop further out is a horizon-limited call, and you must say so.
- **No path means no published route in this data.** It is not proof that
  no biological connection exists; it means OmniPath, as filed, carries
  none. Say which one you mean.
- **Never present an output as a statement about a patient.** Outputs are
  statements about a literature graph: what the published wiring implies,
  with what conflicts, at what horizon. No dosing, no treatment advice, no
  clinical conclusions.

## The disclaimer rule

Every run ends with one line, printed by the tool itself:

> These are predictions from the published graph, not clinical claims.

When you quote or build on a result, keep your own sentences scoped to the
graph the same way ("in the published wiring, …"). Do not add disclaimer
banners or repeated caveats of your own; the one line, plus precise
wording, is the whole policy.

## Provenance

Edges: OmniPath signed interactions (directed, signed, paper-backed only).
Drugs, targets, and approved uses: Open Targets. Each `influence` folder's
`manifest.json` records the versions and hashes of exactly what that run
read, so a folder can be re-checked later instead of trusted.
