---
name: brakecheck
description: Operate BrakeCheck via CLI (`brakecheck-cli`) or stdio MCP server (`brakecheck-cli mcp`) over an embedded Relate graph database (Neo4j). Check drug mechanism paths, inhibitory brakes, bounded short feedback loops, mechanism claim write-back & graph-memory recall (`claims`), qualitative sign propagation & edge-deletion sensitivity, qualified FDA drug safety warnings, Lucene fulltext / alias lookup (`find`), and ranked tissue-filtered upstream drug discovery (`influence`).
---

# BrakeCheck (CLI + MCP)

## What it is

BrakeCheck embeds **Relate** (Neo4j's embeddable graph database) in-process over
a single 6.2 MB persistent directory store (`store/`) containing **361,434
relationships** across 7 entity layers:

- **7,728** `Gene` nodes (7,093 in OmniPath + 635 out-of-network drug targets)
- **70,389** literature-backed signed edges (`63,747 ACTIVATES`, `6,642 INHIBITS`),
  each with verified PubMed IDs and OmniPath `source_count`
- **7,464** `Drug` nodes (`19,290 TARGETS` edges) and **1,074** `Disease` nodes
  (`6,803` approved `USED_FOR` edges) from Open Targets 26.12
- **911** deduplicated FDA Black Box & market-withdrawal `Warning` nodes (`HAS_WARNING`)
- **51** GTEx `Tissue` nodes (`264,041 EXPRESSED_IN` edges, including subunit-intersection
  expression for 406 OmniPath protein complexes)
- **149,357** cleaned aliases embedded on `Drug`/`Gene`/`Disease` nodes and indexed by
  Relate's Lucene `FULLTEXT` index (`entity_names`)
- Persistent `(:Claim)` + `(:Paper)` graph memory written transactionally and recalled
  across sessions

Every output is a prediction from the published graph, not a clinical claim.

## Preferred Agent Interface: MCP Server

BrakeCheck ships a zero-dependency stdio JSON-RPC 2.0 MCP server that keeps one
Relate connection open and caches the signaling graph in memory:

```bash
brakecheck-cli --store /path/to/brakecheck/store mcp
# Or read-only (disables claim writes & mutating Cypher):
brakecheck-cli --store /path/to/brakecheck/store mcp --read-only
```

Exposed MCP tools:

| Tool | Purpose |
|---|---|
| `brakecheck_find` | Resolve trade names (`Dupixent`, `Ozempic`), previous gene symbols (`ERBB1`), or fragments via Relate fulltext + tiered resolver |
| `brakecheck_check` | Full Q1 path, Q2 inbound/outbound brakes & bounded feedback loops (`<=3` hops), Q3 `--through` claim check + transactional write-back, prior graph-memory recall, sign propagation & sensitivity, and qualified safety warnings |
| `brakecheck_claims` | Recall persisted `(:Claim)` verdicts, hop counts, timestamps, and `(:Paper)` PMIDs from Relate graph memory |
| `brakecheck_influence` | Ranked upstream drug discovery for a readout (`horizon_dominant_down`, `horizon_dominant_up`, direct hits, conflict census, optional GTEx `tissue` filter) |
| `brakecheck_query` | Execute Cypher directly against Relate (read-only by default; requires `allow_write: true` to mutate) |
| `brakecheck_stats` | Inspect store counts, uniqueness constraints, and indexes |

## CLI Reference

Set `--store <DIR>` or `BRAKECHECK_STORE=<DIR>` (defaults to `./store`).

| Command | Purpose |
|---|---|
| `check` | Verify a drug against a readout (`--drug`, `--readout`, `--through`, `--direction -1\|1`, `--remove-edge FROM:TO`, `--no-write`, `--json`) |
| `claims` | Recall persisted claims from Relate (`--drug`, `--gene`, `--readout`, `--verdict`, `--json`) |
| `find` | Look up a drug, gene, or disease (`--kind any\|drug\|gene\|disease`, `--json`) |
| `influence` | Inverse walk + ranked drug candidates (`--readout`, `--max-hops 1..=12`, `--tissue NAME`, `--out DIR`, `--no-drugs`, `--json`) |
| `query` | Run one Cypher query (`--cypher "..."`, `--json`) — fails cleanly if store is missing |
| `mcp` | Start the stdio JSON-RPC 2.0 MCP server (`--read-only` optional) |
| `load` | Rebuild the enriched Relate store (`--mechanisms`, `--diseases`, `--no-enrich`) |
| `fetch` | Download OmniPath + Open Targets (`--out-dir`), or re-ingest offline (`--from-tsv`) |

Example workflow:

```bash
# 1. Check Dupilumab -> STAT6 and test two stated mechanisms (persisting verdicts in Relate)
brakecheck-cli check --drug DUPILUMAB --readout STAT6 --through JAK1 --through GATA3 --json

# 2. Recall persisted graph memory later (brand names resolve automatically)
brakecheck-cli claims --drug Dupixent --json

# 3. Ranked upstream drug discovery (JSON without writing disk folders unless --out is set)
brakecheck-cli influence --readout STAT6 --tissue "Skin - Not Sun Exposed (Suprapubic)" --json

# 4. Multi-layer Cypher query directly inside Relate
brakecheck-cli query --cypher "MATCH (d:Drug)-[:TARGETS]->(t:Gene)-[:ACTIVATES]->(s:Gene {symbol:'STAT6'}) WHERE (t)-[:EXPRESSED_IN]->(:Tissue {name:'Skin - Not Sun Exposed (Suprapubic)'}) AND NOT (d)-[:HAS_WARNING]->(:Warning) RETURN DISTINCT d.name, t.symbol ORDER BY d.name LIMIT 10" --json
```

## Safety & Interpretation Rules — Do Not Break These

1. **Strict exact/alias-only resolution:** `check` and `influence` ONLY auto-resolve
   exact canonical names and unique exact aliases (`Dupixent` → `DUPILUMAB`, `Ozempic` →
   `SEMAGLUTIDE`, `ERBB1` → `EGFR`), recording every swap in `resolutions`. Typos or
   missing entities (`DUPILUMABB`, `CYSTEINE`, `IGFBP2`, `NOTAGENE`) return an error with
   in-kind suggestions — NEVER guess or silently substitute a different drug or gene.
2. **Claim verdicts are precise:**
   - `supported`: shortest route through conduit X is within `direct_hops + 1`
     (linked via `SUPPORTED_BY` to the conduit-route papers).
   - `detour`: a route through X EXISTS (`through_hops != null`), but a strictly
     shorter direct route exists (linked via `DIRECT_ROUTE_EVIDENCE` to the
     shorter direct-route papers — do NOT say "disproved").
   - `no_conduit_path`: a direct route to the readout exists, but NO signed path
     passes through conduit X (`through_hops == null`; recorded with zero papers).
   - `trivial_endpoint`: X is already the drug's direct target or the readout itself.
   - `no_path`: no target reaches this readout. Still report drug warnings.
   - Use the live `witness` for the gene sequence. Older saved claims may predate the simple-path check.
   - Include any `evidence_notes` with the associated paper. These flag known disagreements.
3. **Unknown or conflicting drug actions are uncalled:** When a drug's Open Targets
   action has no directional sign (e.g. `BINDING AGENT` on `OMIGAPIL`) or conflicts
   (`AGONIST` + `ANTAGONIST`), `ladder.direction` and `ladder.rung2` are `null`,
   with two explicitly labeled hypotheticals (`hypothetical_if_blocked`,
   `hypothetical_if_activated`). Pass `--direction -1` or `--direction 1` to run a
   specific directional intervention.
4. **Tissue filtering applies to direct hits too:** Under `--tissue <NAME>`, both
   upstream walked routes AND direct 0-hop hits require a filed GTEx expression
   edge in that tissue (`readout_expressed_in_tissue`).
5. **Sign algebra & horizon dominance:** Net effect is `action_sign * path_sign`
   (two inhibitions make an activation). Closed feedback cycle polarity is
   `forward_sign * return_sign`. On dense signaling graphs, longer opposing detours
   often exist at 3–6 hops: always cite both `shortest_hops` and `opposing_hops` (`margin`),
   and report immediate same-hop ties (`margin == 0`) or ambiguous horizons honestly.
6. **Safety warnings and citations travel with hits:** Always preserve `[WITHDRAWN]`,
   regionally qualified `[WITHDRAWN (Country1, Country2)]`, `[BLACK BOX WARNING]`,
   and the preserved regulatory `references` URLs/IDs alongside any candidate.
7. **Direct 0-hop hits skip sign propagation:** When a drug directly targets the readout
   (e.g. `SEMAGLUTIDE -> GLP1R`, `CERIVASTATIN -> HMGCR`), read `direct_action_sign` (`ladder`
   is `null`). Report `direct_direction_override` only as a hypothetical.
8. **Disclaimer:** Prediction outputs carry the single shared line:
   `These are predictions from the published graph, not clinical claims.`
   Always scope commentary to the published wiring ("in the published OmniPath/Open Targets graph, …").
