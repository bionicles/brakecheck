# BrakeCheck

Trace a drug claim to the papers behind it and spot gaps before you cite it.

[Try the demo](#setup-and-run) · [Browse all 11 screenshots](gallery/)

[![BrakeCheck shows two paths from EGFR to MAPK1 with opposite predictions](gallery/01-opposing-paths.png)](gallery/)

## Use case

Imagine you're checking a paper about eczema. Two immune signals, IL-4 and IL-13,
can weaken the skin's protective barrier. [Dupilumab (Dupixent)](https://dailymed.nlm.nih.gov/dailymed/drugInfo.cfm?setid=595f437d-2729-40bb-9c62-c8ece1f82780)
blocks both signals at a shared receptor called IL-4Rα. Inside the cell,
[JAK proteins pass the signal to STAT6](https://pmc.ncbi.nlm.nih.gov/articles/PMC7700181/),
which helps control which genes switch on.

**Does the evidence for this route come from skin cells?** BrakeCheck finds
a short path from IL4R through JAK2 to STAT6. Open the [first paper](https://pubmed.ncbi.nlm.nih.gov/8609418/).
The team studied colon cancer cells. That's a reason to look for more evidence
before citing this route in a paper about skin.

## How it uses Relate

BrakeCheck runs Relate by Neo4j inside the Rust app in **directory mode**.
The saved graph lives in [`./store/`](./store/) at the repo root.

We chose directory mode so researchers can reopen the graph and pick up
where they left off, with saved claims and paper links intact. The whole
graph fits in one folder that anyone can copy and query offline without
running a server.

The graph links drugs to their targets. It tracks how genes turn signals up or
down, where genes are active, and which papers link them. It also connects
drugs to approved uses and safety warnings. You can ask which signals might
push back or which other path could carry the signal if one link breaks.

## Setup and run

Install [Rust with rustup](https://rustup.rs/) and Git. The repo selects Rust
1.100.0.

```bash
gh repo clone bionicles/brakecheck
```

or

```bash
git clone https://github.com/bionicles/brakecheck
```

then enter the repo:

```bash
cd brakecheck
```

If you don't have [just](https://just.systems/man/en/packages.html), install it once with Cargo.

```bash
cargo install just --locked
```

### Try the demo

Run the eczema example without installing the CLI or changing the graph.

```bash
just demo
```

Open [docs/viewer.html](docs/viewer.html) from your local copy in a browser.
Click **Open report** and choose `target/demo.json`. Select **Claims** to
compare routes or **Papers** to open the studies.

<details>
<summary>Run the demo with Cargo alone</summary>

```bash
cargo run --locked --release --bin brakecheck-cli -- check --drug Dupixent --readout STAT6 --through JAK1 --through GATA3 --through ABAT --no-write
```

</details>

Look for **IL4R → JAK2 → STAT6** and open the PubMed link for each step.
Then compare three claims about how the signal travels.

| Through | Result | What it means in this graph |
|---|---|---|
| JAK1 | supported | Three steps, just one more than the shortest route |
| GATA3 | detour | Seven steps without visiting a gene twice |
| ABAT | no_conduit_path | The graph can't connect both parts |

These are graph predictions. A short route alone can't prove a drug works
that way in a patient. Routes can mix cell types. Look for evidence notes when a paper and the graph disagree.

### Install and test

Install the CLI to check your own claims.

```bash
just install
```

Run the Rust and citation tests. The citation tests need Python 3.9+.

```bash
just test
```

### Save a claim

Omit `--no-write` to save the result in Relate.

```bash
brakecheck-cli check --drug DUPILUMAB --readout STAT6 --through JAK1
```

Look it up by brand name in a new process.

```bash
brakecheck-cli claims --drug Dupixent
```

## Find and cite papers

With Python 3.9+ and internet access, you can read titles, authors and links
or import a reading list into [Zotero](https://www.zotero.org/support/kb/importing_standardized_formats)
with **File → Import**. The optional script sends only paper IDs to Europe PMC.

Show open-access papers on the main path, its brakes and feedback loops.

```bash
brakecheck-cli check --json | python3 scripts/papers.py --open-access
```

Save one entry per paper linked to saved claims.

```bash
brakecheck-cli claims --drug Dupixent --json | python3 scripts/papers.py --ris > papers.ris
```

Combine `--open-access --ris` for an open-access library. The filter keeps
only papers Europe PMC marks open. It leaves the graph and verdicts unchanged.
Each step supplies one lead paper. For a detour, saved papers cover the shorter
route. Check the original study before you cite it.

## Where the data lives

The [Relate store](store/) ships ready to use. Keep the checkout as your
working directory or set `BRAKECHECK_STORE` to a copy of that folder.
See [source files](data/), [licenses](data/LICENSE-NOTES.md) and
[rebuild steps](INGEST.md) for OmniPath and Open Targets data.

The [reference](docs/REFERENCE.md) covers Cypher, tissue filters, drug searches,
the Rust library, MCP tools, tests and limits. See also the [agent guide](skill/SKILL.md)
and [demo build](video/).

Built for the [Relate by Neo4j Hackathon](https://relate.devpost.com/).
Claude, Antigravity/Gemini and Codex helped with code, testing, review and writing.
