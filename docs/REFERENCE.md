# BrakeCheck Reference Guide

Full architectural reference for [BrakeCheck](../README.md): MCP server tools,
strict entity resolution, horizon-dominant inverse discovery (`influence`),
measured Relate graph schema, Rust library API, test suite coverage, limits,
and upstream data provenance.

> **Prediction scope:** *These are predictions from the published graph, not
> clinical claims.* Everything comes strictly from public OmniPath and Open
> Targets data (see [Sources](#sources) and
> [`data/LICENSE-NOTES.md`](../data/LICENSE-NOTES.md)).

---

## AI & Agentic Integration (MCP Server + Strict Safety)

BrakeCheck ships a zero-dependency **Model Context Protocol (MCP)** stdio
JSON-RPC 2.0 server (`brakecheck-cli mcp`) that keeps one Relate connection open
and caches the signaling graph in memory for millisecond tool responses (with
automatic cache invalidation when mutating Cypher runs in the same session).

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

Pass `"--read-only"` after `"mcp"` to disable `(:Claim)` writes and mutating
Cypher.

| MCP Tool | What it gives an agent |
|---|---|
| `brakecheck_find` | Lucene fulltext (`entity_names`) + exact/alias/prefix/fuzzy entity resolution |
| `brakecheck_check` | Full Q1–Q3, prior graph-memory recall, sign propagation & sensitivity, approved indications, qualified safety warnings, and transactional claim write-back |
| `brakecheck_claims` | Query persistent `(:Claim)` graph memory + `(:Paper)` PMIDs across sessions |
| `brakecheck_influence` | Ranked upstream drug candidates (`horizon_dominant_down`, `horizon_dominant_up`, direct hits, warning counts, optional GTEx `tissue` filter) |
| `brakecheck_query` | Direct Cypher over Relate (read-only by default; requires `allow_write: true` to mutate) |
| `brakecheck_stats` | Live node/relationship counts, constraints, and index health |

### Strict resolver safety (no silent drug/gene swaps)

Every subcommand (`find`, `check`, `claims`, `influence`) and MCP tool shares
one strict resolver (`brakecheck::resolve`):
- Auto-proceeds **only** on exact canonical names and unique exact aliases
  (`Dupixent` → `DUPILUMAB`, `Ozempic` → `SEMAGLUTIDE`, `ERBB1` → `EGFR`),
  recording every alias resolution in JSON `resolutions`.
- Typos and missing names (`DUPILUMABB`, `CYSTEINE`, `IGFBP2`, `NOTAGENE`)
  never silently substitute a different drug or gene; they print explicit
  in-kind suggestions and exit non-zero (or return `isError: true` in MCP).
- When a drug only lists an unsigned or conflicting target action (such as
  `OMIGAPIL` recorded as `BINDING AGENT`), BrakeCheck reports `uncalled`
  instead of guessing inhibition, unless the caller explicitly supplies
  `--direction -1` or `+1`.

CLI pipelines also get structured `--json` on `check`, `claims`, `find`,
`influence`, and `query`, plus agent operating instructions in
[`skill/SKILL.md`](../skill/SKILL.md).

---

## Ranked Inverse Discovery (`influence`)

On a dense human signaling graph, almost every upstream gene has *some* longer
opposing detour within 6 hops — naive sign-existence classification dumps 4,673
of 5,079 drugs hitting `STAT6` into "conflicts" (including Ruxolitinib and
Dupilumab). BrakeCheck solves this with **horizon-dominant ranking**:

1. **Direct (0-hop) targets** are listed first (e.g., Atorvastatin and
   `[WITHDRAWN]` Cerivastatin on `HMGCR`; Adalimumab on `TNF`; Evolocumab,
   Alirocumab, and Inclisiran on `PCSK9`), and are filtered by `--tissue`
   consistently with walked paths.
2. **Walked candidates** are ranked by `(shortest_hops ASC, opposing_margin DESC,
   min_omnipath_sources DESC, drug ASC)`, explicitly showing the hop distance of
   the nearest opposing detour when one exists — putting 1-hop `EP300` and
   `JAK2` inhibitors (`RUXOLITINIB`, `BARICITINIB`, `UPADACITINIB`, 1h, margin
   +2, `[BLACK BOX WARNING]`) and 2-hop `IL4R` blockade (`DUPILUMAB`, 2h,
   margin +2) cleanly in `horizon_dominant_down` while separating true same-hop
   ties (`margin == 0`) as **Immediate Ties (Conflicts)**.
3. **Compact & reproducible artifacts:** Running `brakecheck-cli influence
   --readout STAT6` (~3.4s) writes a timestamped folder with a compact ranked
   `drugs.md` (~137 KB), complete `paths.tsv` & `paths_genes.tsv`, gene
   `report.md`, capped top-60 `subgraph_drugs.html`/`.dot` +
   `subgraph_paths.html`, `summary.txt`, SHA-256 `manifest.json` (with
   directory-independent graph provenance hashes), and a portable Linux/macOS
   `reproduce.sh` that verifies source hashes before building into an isolated
   `./store-repro`. All deterministic data artifacts (`paths.tsv`,
   `paths_genes.tsv`, `summary.txt`, `subgraph_*.html`, `subgraph_drugs.dot`)
   are **byte-for-byte identical across runs**. Pass `--json` without `--out`
   to receive the ranked `InfluenceSummary` JSON directly with zero disk writes.

---

## Graph Schema & Measured Counts

| Layer in Relate `store/` (6.2 MB) | Measured count |
|---|---|
| `Gene` nodes | 7,728 (7,093 in OmniPath + 635 out-of-network targets) |
| Signed signaling edges | 70,389 (`63,747 ACTIVATES`, `6,642 INHIBITS`, all cleaned PubMed IDs) |
| `Drug` / `Disease` nodes | 7,464 `Drug`, 1,074 `Disease` (`19,290 TARGETS`, `6,803` approved `USED_FOR`) |
| FDA safety warnings | 911 deduplicated `Warning` nodes (`911 HAS_WARNING`, preserving regulatory `references_json`) |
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

See [`INGEST.md`](../INGEST.md) for the full Open Targets Parquet conversion
recipe.

---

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
opts.through = vec!["JAK1".into(), "GATA3".into(), "ABAT".into()];
opts.write_back = false;

let report = check::run_check(&mut conn, &adj, None, &opts)?;
println!("{}", serde_json::to_string_pretty(&report)?);
```

---

## Tests

```bash
cargo test --release --locked
```

The release tests cover all 4,096 directed graphs on four genes and the following cases.
- OmniPath ingest & PMID plausibility/glued-pair cleaning across all 70,389 edges.
- Relate constraints, `RANGE` + Lucene `FULLTEXT` indexes, Q1–Q3 (`supported`,
  `detour`, `no_conduit_path`, `trivial_endpoint`, `no_path`), closed-cycle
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

---

## Project Layout

- `crates/brakecheck`: library (`check`, `store`, `queries`, `ladder`,
  `resolve`, `warnings`, `tissue`, `report`, `manifest`, `omnipath`,
  `opentargets`; optional `ot_*` bulk converters under `--features ot-convert`).
- `crates/brakecheck-cli`: `brakecheck-cli` binary (`fetch`, `load`, `check`,
  `claims`, `find`, `query`, `influence`, `mcp`).
- `store/`: shipped persistent 6.2 MB indexed Relate directory store.
- `docs/REFERENCE.md`: this reference guide.
- `video/`: programmatic 1920×1080 demo video builder (verbatim capture script,
  PIL frame renderer, Cartesia TTS script, ffmpeg assembler, and narration script).
- `data/`: filed OmniPath raw TSV + clean `edges.json`, Open Targets 26.12
  layers, demo slice, and [`data/LICENSE-NOTES.md`](../data/LICENSE-NOTES.md).
- `skill/SKILL.md`: agent operating instructions.
- `INGEST.md`: full reproducible data ingest recipe.

---

## Reading a check result

- A claim's `witness` lists the genes on a shortest route via the requested
  gene. Each gene can appear only once. If the two legs share a second gene,
  BrakeCheck tries excluding it from each leg in turn. After 64 splits the
  solver returns an error if another split is needed. It never treats a
  search limit as proof of absence.
- The Rust field `CheckReport.path` is now an `Option<PathResult>`. JSON
  returns `path: null` when a known readout is unreachable. Warnings and
  indications still appear. Claims in this case receive `no_path`.
- For a direct hit, `direct_action_sign` reflects the filed action.
  A hypothetical input appears separately as `direct_direction_override`.
- `evidence_notes` maps paper IDs to manual review notes. The first entry
  flags [PMID 28676638](https://pubmed.ncbi.nlm.nih.gov/28676638/) because
  the paper reports enhanced signaling while OmniPath marks the link
  inhibitory. The model still uses the source sign. Other papers have
  not been systematically checked.
- Prior claims are historical records. Recheck older detours to see the
  current verdict. Existing stored records stay intact.

---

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

---

## Sources

- **OmniPath** signed directed human interactions: Türei et al., *Nature
  Methods* 2016; 2026 update, *Nucleic Acids Research* 54(D1):D652–D660
  (`https://omnipathdb.org/`).
- **Open Targets Platform** (bulk release 26.12): drug mechanisms, approved
  indications, drug warnings, GTEx baseline expression, and aliases
  (`https://platform.opentargets.org/`).
- **Relate by Neo4j**: `relate = "=1.6.0"` ([relatedb.ai](https://relatedb.ai),
  [github.com/relatedb/relate](https://github.com/relatedb/relate)).

See [`INGEST.md`](../INGEST.md) and [`data/LICENSE-NOTES.md`](../data/LICENSE-NOTES.md)
for full provenance and upstream licensing notes.
