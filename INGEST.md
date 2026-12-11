# How the BrakeCheck graph is built

Everything in the shipped graph comes from two public sources, pulled with
the recipe below. Anyone can rebuild the edge list from scratch with
`brakecheck-cli fetch` (or re-run the filter offline on the filed raw TSV via
`brakecheck-cli fetch --from-tsv data/omnipath_raw.tsv --out-dir data`) and
compare the counts. See `data/LICENSE-NOTES.md` for upstream attribution and
licensing details.

## Source 1: OmniPath (the signed gene network)

OmniPath's web service, `interactions` query type, returns a TSV table of
gene interactions collected from the published literature.

Exact query (full signed, directed, human set):

```
https://omnipathdb.org/interactions?datasets=omnipath&organisms=9606&format=tsv&genesymbols=1&fields=sources,references
```

- The `omnipath` dataset is the curated set. The `pathwayextra` and
  `kinaseextra` datasets are deliberately not used: they carry no
  literature references, and every BrakeCheck edge must be able to print
  the paper behind it.
- `genesymbols=1` adds `source_genesymbol` / `target_genesymbol` columns;
  the plain `source` / `target` columns stay UniProt accessions. Node
  names come from the genesymbol columns. Rows missing a gene symbol are
  dropped, and so are self-loops (source equal to target).
- Sign rule: an edge is `ACTIVATES` when `is_stimulation` is true and
  `is_inhibition` is false, `INHIBITS` when the reverse holds. Rows where
  both are true, both are false, or `is_directed` is false are not signed
  directed edges and do not enter the graph.
- **PMID validation & cleaning:** The `references` field is a semicolon list
  of `SOURCE:PMID` pairs. BrakeCheck splits 14–16 digit glued PMID pairs
  (upstream typos like `1141862311418620` → `11418623`, `11418620`) and drops
  implausible IDs outside `1_000..=45_000_000` (1–3 digit fragments, 9-digit
  typos, and legacy 8-digit MEDLINE UIs ≥ 75M). An edge with no valid PMID
  after cleaning is dropped so every printed hop cites a real PubMed ID.
- Dedup: the same `(source, target, sign)` reported by several resources
  becomes one edge, keeping the union of `sources` and cleaned `pmids` plus
  integer `source_count` and `pmid_count` properties in Relate; the printed
  `paper` is the first PMID in the merged list.

Counts for the shipped edge list, also recorded inside `data/edges.json`:
**86,189** raw rows, **70,854** after filtering, **70,389** edges after dedup,
over **7,093** genes and protein complexes (**63,747** `ACTIVATES`, **6,642**
`INHIBITS`).

## Source 2: Open Targets (demo GraphQL pull & full 26.12 bulk layer)

### Minimal demo slice (GraphQL)

For quick smoke tests, `brakecheck-cli fetch` pulls the 2 candidate demo
diseases and 7 candidate demo drugs from the Open Targets Platform GraphQL API
(`https://api.platform.opentargets.org/api/v4/graphql`) into
`data/opentargets_diseases.json` and `data/opentargets_drug_mechanisms.json`.
Only `APPROVAL`-stage rows become `USED_FOR` edges.

### Full drug, warning, tissue, and alias layers (bulk release 26.12)

The complete drug, safety, tissue, and alias layers come from Open Targets
Platform bulk release **26.12** (`ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output/`).
The converter binaries in `crates/brakecheck/src/bin/` (`ot_*`, built with
`--features ot-convert`) convert the Parquet datasets into JSON files read by
`brakecheck-cli load`:

- `drug_mechanism_of_action` + `drug_molecule` + `target` →
  `data/opentargets_mechanisms_full.json`: **7,464** drugs with **19,290**
  `TARGETS` edges (Ensembl target IDs resolved to HGNC symbols; rows without
  targets dropped).
- `clinical_indication` → `data/opentargets_diseases_full.json`: **6,803**
  `APPROVAL`-stage `USED_FOR` edges across **1,074** diseases.
- `drug_warning` → `data/opentargets_drug_warnings.json`: **1,260** drugs
  with FDA Black Box Warnings and market-withdrawal records (deduplicated per
  `(type, year, country)` when loaded into Relate, with regional withdrawals
  qualified by country).
- `baseline_expression` → `data/opentargets_tissue_expression.json`: GTEx bulk
  RNA-seq median expression ≥ 1 TPM across **51** tissues (**6,171** network
  genes directly covered; `TissueMap` additionally derives subunit-intersection
  expression for **406** OmniPath protein complexes such as `PIK3CA_PIK3R1`).
- `drug_molecule` + `target` → `data/opentargets_aliases.json`: drug brand/trade
  names and synonyms, gene previous HGNC symbols and aliases, and disease
  synonyms (cross-entity canonical-name collisions filtered out before embedding
  onto Relate nodes).

The raw Parquet cache (~1 GB) is not shipped in this repository; the converted
JSON files under `data/` and the pre-built unified Relate `store/` (6.0 MB)
are committed so judges can run everything cold offline.

## Loading into Relate

`brakecheck-cli load` builds the unified persistent Relate directory store
(`store/`, ~15.6 seconds, 6.0 MB on disk) in explicit `conn.begin()` /
`conn.commit()` transactions with `UNWIND` batching:

1. Installs **5 `NODE_PROPERTY_UNIQUENESS` constraints** (`gene_symbol_uniq`,
   `drug_id_uniq`, `disease_id_uniq`, `paper_pmid_uniq`, `tissue_name_uniq`),
   **2 `RANGE` indexes** (`drug_name_idx`, `claim_text_idx`), and **1 Lucene
   `FULLTEXT` index** (`entity_names` across `Gene|Drug|Disease` over
   `[symbol, name, aliases]`).
2. Loads **7,093** `Gene` nodes and **70,389** `ACTIVATES` / `INHIBITS` edges
   with `paper`, `sources`, `references`, `source_count`, and `pmid_count`.
3. Attaches **7,464** `Drug` nodes, **1,074** `Disease` nodes, **19,290**
   `TARGETS` edges, **6,803** `USED_FOR` edges, and **635** bare `Gene` nodes
   for out-of-network drug targets (**7,728** `Gene` nodes total).
4. Enriches Relate directly (unless `--no-enrich` is passed) with:
   - **911** deduplicated `Warning` nodes (`(:Drug)-[:HAS_WARNING]->(:Warning)`),
   - **51** `Tissue` nodes and **264,041** `EXPRESSED_IN` edges (including
     derived protein complexes),
   - **149,357** cleaned alias strings embedded on `Drug`, `Gene`, and
     `Disease` nodes (indexed by `entity_names` fulltext).

Pass `--mechanisms data/opentargets_drug_mechanisms.json --no-enrich` to build
the minimal 7-drug demo store for rapid testing.

## Attribution

See `data/LICENSE-NOTES.md`. Keep `sources` and `references` on every shipped
edge so attribution to OmniPath's underlying curated resources and Open Targets
travels with the data.
