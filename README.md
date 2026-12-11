# BrakeCheck

**What connects, and what fights back.**

Drug mechanism claims fail in the wild because human signaling networks have
inhibitory brakes, short feedback loops, and longer opposing detours — and flat
databases or plain LLM summaries miss the wiring. **BrakeCheck** embeds
**[Relate](https://relatedb.ai)** (Neo4j's embeddable graph database,
[github.com/relatedb/relate](https://github.com/relatedb/relate)) inside a
single Rust CLI, Rust library, and **stdio MCP server**, packing **361,434
biological relationships** — 70,389 literature-backed signed signaling edges,
7,464 Open Targets drugs, 1,074 approved diseases, 911 FDA safety warnings
(with regulatory source citations), 51 GTEx tissues (264,041 expression edges),
and 149,357 embedded aliases — into a **6.2 MB** zero-server store shipped
right in `store/`.

> **Prediction scope:** *These are predictions from the published graph, not
> clinical claims.* Everything comes strictly from public OmniPath and Open
> Targets data (see [Sources](#sources) and
> [`data/LICENSE-NOTES.md`](data/LICENSE-NOTES.md)).
>
> **Demo video build:** A programmatic 1920×1080 demo video (narration script,
> PIL frame renderer, ffmpeg assembler, and verbatim binary captures) lives in
> [`video/`](video/).

## Quickstart (under 2 minutes, no API key, no server)

`rust-toolchain.toml` pins Rust `1.100.0` (satisfying `relate = "=1.6.0"`'s
`rust-version = "1.99"`).

```bash
git clone https://github.com/bionicles/brakecheck
cd brakecheck
cargo install --locked --path crates/brakecheck-cli

# Check Dupilumab -> STAT6 and test two stated mechanisms (writes verified Claims + Papers to Relate)
brakecheck-cli check --drug DUPILUMAB --readout STAT6 --through JAK1 --through GATA3

# Recall persisted graph memory across runs (brand names resolve automatically via Relate aliases)
brakecheck-cli claims --drug Dupixent
```

Actual output against the shipped `store/` (~0.4s):

```text
=== BrakeCheck: DUPILUMAB -> STAT6 ===

CONTEXT: target IL4R (ANTAGONIST); approved for: Nasal polyposis, asthma, atopic eczema, bullous pemphigoid, chronic obstructive pulmonary disease (+8 more)

PRIOR GRAPH MEMORY - 1 previously verified claim(s) in Relate:
    [supported] 'DUPILUMAB works through JAK2 to reach STAT6' (recorded 2026-12-11T02:38:02Z; papers: PMID:10776786, PMID:8609418)

Q1 THE PATH - how does the drug's target reach the readout?
    IL4R -ACTIVATES[PMID:8609418]-> JAK2 -ACTIVATES[PMID:10776786]-> STAT6
    (2 hops, paper on every hop)

Q2 THE PUSHBACK - what fights this path?
    14 inbound INHIBITS edges land on path nodes (9 outbound INHIBITS leave path nodes):
    CBL -INHIBITS[PMID:28676638]-> JAK2
    DAB2IP -INHIBITS[PMID:27858941]-> JAK2
    ...
    short feedback loops (<= 3 return hops between path nodes):
    JAK2 -ACTIVATES[PMID:26175413]-> JAK1 -ACTIVATES[PMID:12133952]-> IL4R (2 return hops; return sign +1, positive feedback cycle)
    STAT6 -ACTIVATES[PMID:20006706]-> RHOA -ACTIVATES[PMID:11284700]-> PRKCA -ACTIVATES[PMID:27368100]-> JAK2 (3 return hops; return sign +1, positive feedback cycle)

Q3 THE CLAIM CHECK - does the graph agree with a stated mechanism?
    claim: 'DUPILUMAB works through JAK1 to reach STAT6' -> supported (recorded in Relate; direct 2 hops, through JAK1 3 hops)
    claim: 'DUPILUMAB works through GATA3 to reach STAT6' -> detour (recorded in Relate; direct 2 hops, through GATA3 7 hops)

SIGN PROPAGATION & SENSITIVITY - what if we block IL4R? (horizon 3 hops)
    Intervention (do): block IL4R -> STAT6 goes DOWN
      via IL4R -> JAK2 -> STAT6 (sign -1)
    One hop further out (4 hops) it turns AMBIGUOUS -- a longer opposing detour exists. Direction holds at shorter horizons only.
    Edge-deletion sensitivity: delete JAK2 -> STAT6 => UNCHANGED
      backup route carries it: IL4R -> IRS1 -| PTPN1 -| STAT6

These are predictions from the published graph, not clinical claims.
```

Try more real questions immediately (read-only when `--through` is omitted; pass
`--store <DIR>` or set `BRAKECHECK_STORE`):

```bash
# Brand-name alias + 0-hop direct agonist + Black Box Warning (reads directly from Relate)
brakecheck-cli check --drug Ozempic --readout GLP1R

# Deduplicated Worldwide withdrawal (Baycol) vs regionally qualified withdrawal (Codeine)
brakecheck-cli check --drug CERIVASTATIN --readout HMGCR
brakecheck-cli check --drug CODEINE --readout OPRM1

# Ranked inverse discovery: which of 7,464 drugs push STAT6 down or up? (JSON or full report folder)
brakecheck-cli influence --readout STAT6 --json
brakecheck-cli influence --readout STAT6 --tissue "Skin - Not Sun Exposed (Suprapubic)"

# Pure-Cypher 4-layer graph query directly inside Relate:
# Find unwarned drugs targeting skin-expressed direct activators of STAT6
brakecheck-cli query --cypher "MATCH (d:Drug)-[:TARGETS]->(t:Gene)-[:ACTIVATES]->(s:Gene {symbol:'STAT6'}) WHERE (t)-[:EXPRESSED_IN]->(:Tissue {name:'Skin - Not Sun Exposed (Suprapubic)'}) AND NOT (d)-[:HAS_WARNING]->(:Warning) RETURN DISTINCT d.name AS drug, t.symbol AS target ORDER BY drug LIMIT 10"
```

## How BrakeCheck uses Relate

Relate is the single runtime engine — not a storage side-car. All 43 MB of
source JSON files collapse into one **6.2 MB** embedded Relate directory store
(`store/`) queried in-process by every subcommand (`check`, `claims`, `find`,
`influence`, `query`, `mcp`):

- **Schema integrity & indexing:** 5 `NODE_PROPERTY_UNIQUENESS` constraints
  (`Gene.symbol`, `Drug.id`, `Disease.id`, `Paper.pmid`, `Tissue.name`), 7
  `RANGE` indexes, 2 `LOOKUP` indexes, and 1 Lucene **`FULLTEXT` index**
  (`entity_names` across `Gene|Drug|Disease` over `[symbol, name, aliases]`).
  Inspect live with `brakecheck-cli query --cypher "SHOW CONSTRAINTS"` and
  `"SHOW INDEXES"`.
- **Persistent graph memory (`Claim` + `Paper` write-back & recall):** Every
  `--through <GENE>` verification distinguishes `supported` (within 1 hop of
  shortest direct route), `detour` (real longer route exists),
  `no_conduit_path` (direct route exists, but zero signed paths pass through
  that conduit — recorded with zero spurious papers), `trivial_endpoint`, and
  `no path`. Verdicts persist in an explicit `conn.begin()` / `conn.commit()`
  transaction linking `(:Claim)` to `(:Drug)`, conduit/readout `(:Gene)`, and
  evidence `(:Paper)` nodes (`SUPPORTED_BY` / `DIRECT_ROUTE_EVIDENCE`), with
  hop counts and UTC timestamp. Later runs of `check` and `claims` recall prior
  verdicts across processes.
- **Read-only safety & writer-lock retry:** Pure reads (`check` without
  `--through`, `claims`, `find`, `influence`, read-only `query`) open Relate
  read-only without touching WAL files; writes acquire the store with brief
  retry on `.relate.writer`.
- **Unified multi-layer traversals & exact simple paths:** Signaling paths,
  inbound/outbound brakes, bounded short feedback cycles (`<= 3` return hops
  with full closed-cycle polarity `forward_sign * return_sign`), exact bounded
  shortest simple-path forward/inverse sign propagation, drug targets, approved
  indications, deduplicated FDA warnings with regulatory label citations, GTEx
  tissue expression (filtering both walked routes and direct hits), and alias
  resolution all live inside Relate.

## AI & Agentic Integration (MCP Server + Strict Safety)

BrakeCheck ships a zero-dependency **Model Context Protocol (MCP)** stdio
JSON-RPC 2.0 server (`brakecheck-cli mcp`) that keeps one Relate connection open
and caches the signaling graph in memory for millisecond tool responses.

Add BrakeCheck to Claude Desktop, Cursor, or any MCP host:

```json
{
  "mcpServers": {
    "brakecheck": {
      "command": "brakecheck-cli",
      "args": ["--store", "/absolute/path/to/brakecheck/store", "mcp"]
    }
  }
}
```

(Pass `"--read-only"` after `"mcp"` if you want to disable `(:Claim)` writes and
mutating Cypher.)

| MCP Tool | What it gives an agent |
|---|---|
| `brakecheck_find` | Lucene fulltext (`entity_names`) + exact/alias/prefix/fuzzy entity resolution |
| `brakecheck_check` | Full Q1–Q3, prior graph-memory recall, sign propagation & sensitivity, approved indications, qualified safety warnings, and transactional claim write-back |
| `brakecheck_claims` | Query persistent `(:Claim)` graph memory + `(:Paper)` PMIDs across sessions |
| `brakecheck_influence` | Ranked upstream drug candidates (`horizon_dominant_down`, `horizon_dominant_up`, direct hits, warning counts, optional GTEx `tissue` filter) |
| `brakecheck_query` | Direct Cypher over Relate (read-only by default; requires `allow_write: true` to mutate) |
| `brakecheck_stats` | Live node/relationship counts, constraints, and index health |

**Strict resolver safety (no silent drug/gene swaps):** Both CLI and MCP ONLY
auto-proceed on exact canonical names and unique exact aliases (`Dupixent` →
`DUPILUMAB`, `Ozempic` → `SEMAGLUTIDE`, `ERBB1` → `EGFR`), recording every
alias resolution in JSON `resolutions`. Typos or missing names (`DUPILUMABB`,
`CYSTEINE`, `IGFBP2`, `NOTAGENE`) refuse silent substitution, return explicit
in-kind suggestions, and exit non-zero (or `isError: true` in MCP).

CLI pipelines also get structured `--json` on `check`, `claims`, `find`,
`influence`, and `query`, plus agent instructions in
[`skill/SKILL.md`](skill/SKILL.md).

## Ranked Inverse Discovery (`influence`)

On a dense human signaling graph, almost every upstream gene has *some* longer
opposing detour within 6 hops — naive sign-existence classification dumps 4,673
of 5,079 drugs hitting `STAT6` into "conflicts" (including Ruxolitinib and
Dupilumab). BrakeCheck solves this with **horizon-dominant ranking**:

1. **Direct (0-hop) targets** are listed first (e.g., Atorvastatin and
   `[WITHDRAWN]` Cerivastatin on `HMGCR`; Adalimumab on `TNF`; Evolocumab,
   Alirocumab, and Inclisiran on `PCSK9`).
2. **Walked candidates** are ranked by `(shortest_hops ASC, opposing_margin DESC,
   min_omnipath_sources DESC, drug ASC)`, explicitly showing the hop distance of
   the nearest opposing detour when one exists — putting 1-hop JAK2 inhibitors
   (`RUXOLITINIB`, `BARICITINIB`, `UPADACITINIB`, 1h, margin +2, `[BLACK BOX WARNING]`)
   and 2-hop IL4R blockade (`DUPILUMAB`, 2h, margin +2) cleanly in
   `horizon_dominant_down` while separating true same-hop ties (`margin == 0`) as
   **Immediate Ties (Conflicts)**.
3. **Compact & reproducible artifacts:** Running `brakecheck-cli influence
   --readout STAT6` (~3.4s) writes a timestamped folder with a compact ranked
   `drugs.md` (~137 KB), complete `paths.tsv` & `paths_genes.tsv`, gene `report.md`,
   capped top-60 `subgraph_drugs.html`/`.dot` + `subgraph_paths.html`,
   `summary.txt`, SHA-256 `manifest.json`, and a portable Linux/macOS
   `reproduce.sh` that verifies source hashes before building into an isolated
   `./store-repro`. All deterministic data artifacts (`paths.tsv`,
   `paths_genes.tsv`, `summary.txt`, `subgraph_*.html`, `subgraph_drugs.dot`)
   are **byte-for-byte identical across runs**. Pass `--json` without `--out` to
   receive the ranked `InfluenceSummary` JSON directly with zero disk writes.

## Graph Schema & Measured Counts

| Layer in Relate `store/` (6.2 MB) | Measured count |
|---|---|
| `Gene` nodes | 7,728 (7,093 in OmniPath + 635 out-of-network targets) |
| Signed signaling edges | 70,389 (`63,747 ACTIVATES`, `6,642 INHIBITS`, all cleaned PubMed IDs) |
| `Drug` / `Disease` nodes | 7,464 `Drug`, 1,074 `Disease` (`19,290 TARGETS`, `6,803` approved `USED_FOR`) |
| FDA safety warnings | 911 deduplicated `Warning` nodes (`911 HAS_WARNING`) |
| GTEx tissue expression | 51 `Tissue` nodes (`264,041 EXPRESSED_IN`, incl. 406 protein complexes) |
| Embedded aliases | 149,357 cleaned strings indexed by `entity_names` Lucene `FULLTEXT` |
| Persistent graph memory | `(:Claim)` + `(:Paper)` (seeded with 1 verified claim; grows as you query) |
| Constraints & indexes | 5 uniqueness constraints, 7 `RANGE`, 2 `LOOKUP`, 1 `FULLTEXT` (all `ONLINE`) |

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

### Rebuilding the data and store

```bash
# Optional: re-download OmniPath + demo Open Targets (128 MiB body limit, atomic writes)
brakecheck-cli fetch --out-dir data
# Or re-run the OmniPath filter offline over the filed raw TSV:
brakecheck-cli fetch --from-tsv data/omnipath_raw.tsv --out-dir data

# Rebuild the full enriched 6.2 MB Relate store (~16 seconds):
brakecheck-cli load
# Or build a minimal 7-drug unenriched demo store (~1 second):
brakecheck-cli load --mechanisms data/opentargets_drug_mechanisms.json --no-enrich
```

## Rust Library Integration

`crates/brakecheck` is a serde-ready Rust library (`CheckReport`, `StoredClaim`,
`InfluenceSummary`, `PathResult`, `FeedbackLoop`, `DrugWarning`, `Match`, etc.
all derive `Serialize` / `Deserialize`; bulk Parquet converter binaries live
behind `--features ot-convert`):

```rust
use std::path::Path;
use brakecheck::{check, ladder, store};

let db = store::open_store_read_only(Path::new("store"))?;
let mut conn = db.connect()?;
let (adj, _weights) = ladder::load_graph_from_store(&mut conn)?;

let mut opts = check::CheckOptions::new("DUPILUMAB", "STAT6");
opts.through = vec!["JAK1".into(), "GATA3".into()];
opts.write_back = false;

let report = check::run_check(&mut conn, &adj, None, &opts)?;
println!("{}", serde_json::to_string_pretty(&report)?);
```

## Tests

```bash
cargo test --release --locked
```

Runs 54 tests (~1 min) covering:
- OmniPath ingest & PMID plausibility/glued-pair cleaning across all 70,389 edges.
- Relate constraints, `RANGE` + Lucene `FULLTEXT` indexes, Q1–Q3 (`supported`,
  `detour`, `no_conduit_path`, `trivial_endpoint`, `no path`), closed-cycle
  feedback polarity (`DORAMAPIMOD -> TAB1`), `Claim` + `Paper` transactional
  write-back & cross-process `recall_claims`, preserved regulatory warning
  citations (Ozempic 5 refs), and read-only checks against the shipped `store/`.
- Exact bounded shortest simple-path parity against an independent exhaustive
  DFS oracle across cyclic edge-order fixtures and a 192-readout sample of the
  shipped OmniPath graph (zero missed signs, zero overstated distances).
- Uncalled unknown/conflicting drug actions (`OMIGAPIL` `BINDING AGENT`) with
  explicit `--direction -1` override, `edge_not_found` for nonexistent
  `--remove-edge`, `action_sign` pharmacology, tissue-filtered direct hits
  (`GLP1R` in `Adipose - Subcutaneous` vs `Heart - Atrial Appendage`), ranked
  `STAT6` influence, directory-independent graph SHA-256 provenance, and
  byte-for-byte determinism.
- Strict CLI & MCP resolver safety (`CYSTEINE`, `IGFBP2`, `DUPILUMABB`,
  `NOTAGENE`), missing-store protection, `SIGPIPE` clean piping, batch JSON
  `influence`, and same-session MCP write-cache invalidation.

## Project Layout

- `crates/brakecheck`: library (`check`, `store`, `queries`, `ladder`,
  `resolve`, `warnings`, `tissue`, `report`, `manifest`, `omnipath`,
  `opentargets`; optional `ot_*` bulk converters under `--features ot-convert`).
- `crates/brakecheck-cli`: `brakecheck-cli` binary (`fetch`, `load`, `check`,
  `claims`, `find`, `query`, `influence`, `mcp`).
- `store/`: shipped persistent 6.2 MB indexed Relate directory store.
- `video/`: programmatic 1920×1080 demo video builder (verbatim capture script,
  PIL frame renderer, ffmpeg assembler, and narration script).
- `data/`: filed OmniPath raw TSV + clean `edges.json`, Open Targets 26.12
  layers, demo slice, and [`data/LICENSE-NOTES.md`](data/LICENSE-NOTES.md).
- `skill/SKILL.md`: agent operating instructions.
- `INGEST.md`: full reproducible data ingest recipe.

## Limits, stated plainly

- **Graph predictions, not clinical evidence:** Sign propagation over static
  literature wiring captures published topology, not kinetics, dose, or patient
  response.
- **Horizon dependence:** Signaling direction can flip at longer path horizons
  when opposing detours appear; BrakeCheck reports 1-hop horizon sensitivity
  and opposing-detour margins explicitly rather than hiding ambiguity.
- **Tissue coverage:** GTEx bulk RNA-seq covers 6,171 network genes directly
  plus 406 protein complexes via subunit intersection across 51 tissues;
  unmapped genes are excluded conservatively under `--tissue`.
- **Safety warning scope:** Regulatory withdrawals are qualified by country when
  regional (e.g. Codeine) versus bare `WITHDRAWN` when worldwide or ≥ 5
  countries (e.g. Cerivastatin).

## Sources

- **OmniPath** signed directed human interactions: Türei et al., *Nature
  Methods* 2016; 2026 update, *Nucleic Acids Research* 54(D1):D652–D660
  (`https://omnipathdb.org/`).
- **Open Targets Platform** (bulk release 26.12): drug mechanisms, approved
  indications, drug warnings, GTEx baseline expression, and aliases
  (`https://platform.opentargets.org/`).
- **Relate by Neo4j**: `relate = "=1.6.0"` ([relatedb.ai](https://relatedb.ai),
  [github.com/relatedb/relate](https://github.com/relatedb/relate)).

See [`INGEST.md`](INGEST.md) and [`data/LICENSE-NOTES.md`](data/LICENSE-NOTES.md)
for full provenance and upstream licensing notes.

## AI Tools Disclosure

AI coding assistants (Claude and Antigravity / Gemini) were used during
development, code review, adversarial testing, and documentation drafting. All
architectural decisions, biological data validation, live Relate benchmarks, and
test verifications were executed and verified directly against the built
workspace and public OmniPath/Open Targets datasets.

Built for the **Relate by Neo4j Hackathon ("Context, connected")**, Devpost.
