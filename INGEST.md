# How the BrakeCheck graph is built

Everything in the shipped graph comes from two public sources, pulled with
the recipe below. Anyone can rebuild the edge list from scratch with
`brakecheck-cli fetch` and compare the counts.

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
- Sign rule: an edge is ACTIVATES when `is_stimulation` is true and
  `is_inhibition` is false, INHIBITS when the reverse holds. Rows where
  both are true, both are false, or `is_directed` is false are not signed
  directed edges and do not enter the graph.
- The `references` field is a semicolon list of `SOURCE:PMID` pairs. An
  edge with no PMID in `references` is dropped: every hop in a BrakeCheck
  answer must print a paper.
- Dedup: the same (source, target, sign) reported by several resources
  becomes one edge, keeping the union of sources and PMIDs. The printed
  paper is the first PMID in the merged list.

Counts for the shipped edge list, also recorded inside `data/edges.json`:
86,189 raw rows, 70,854 after filtering, 70,389 edges after dedup, over
7,093 genes (63,747 ACTIVATES, 6,642 INHIBITS).

## Source 2: Open Targets (the drug layer)

Drug, target, and disease links come from the Open Targets Platform
GraphQL API (`https://api.platform.opentargets.org/api/v4/graphql`).
For each disease, the `drugAndClinicalCandidates` field gives the drugs
and their best clinical stage; each drug's `mechanismsOfAction` rows give
the target gene symbol and the mechanism. A drug is linked to a disease
with a USED_FOR edge only where it is an approved-stage candidate for
that disease, so an early trial mention never becomes a usage claim.
The pulls used for the shipped store are filed in
`data/opentargets_diseases.json` and
`data/opentargets_drug_mechanisms.json`.

## Source 2b: Open Targets bulk release (the full drug layer)

The complete drug layer does not come from the API. It comes from
the Open Targets Platform bulk release **26.12**, published as
Parquet datasets on the EBI file service
(`ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output/`).
The converter binaries in `crates/brakecheck/src/bin/` (the `ot_*`
tools, built with `--features ot-convert`) read the datasets and emit
the same JSON formats the loader already speaks, so the full layer and
the demo layer load through one code path:

- `drug_mechanism_of_action` + `drug_molecule` + `target` →
  `data/opentargets_mechanisms_full.json`. Bulk mechanism rows are
  keyed by mechanism, with the drugs and targets as lists; the
  converter expands them per drug (8,526 rows become 7,464 drugs
  with 19,290 target edges). Every Ensembl target id resolves to an
  approved gene symbol through the `target` dataset; rows listing
  no targets are dropped. Cross-check: all 7 demo drugs come out
  identical to the GraphQL-filed demo file.
- `clinical_indication` → `data/opentargets_diseases_full.json`.
  Only rows at the APPROVAL stage become USED_FOR edges: 6,803
  approved drug–disease pairs over 1,074 diseases.
- `drug_warning` → `data/opentargets_drug_warnings.json`, a sidecar
  keyed by drug: 1,260 drugs carry warnings, 933 of them at
  black-box level.
- `baseline_expression` → `data/opentargets_tissue_expression.json`,
  a sidecar keyed by gene: expressed means a median bulk RNA-seq
  value of at least 1 TPM in that tissue (the landed rows are the
  GTEx ones); 6,171 of the 7,093 network genes are covered directly,
  across 51 tissues. At runtime, `TissueMap` also derives tissue
  expression for OmniPath protein complexes (`A_B`, 735 nodes) by
  intersecting the expressed tissues of all subunits (recovering 406
  additional complexes).
- `drug_molecule` + `target` → `data/opentargets_aliases.json`, the
  resolver's alias table: drug synonyms and trade names, gene
  previous symbols, synonyms, and protein names.

The Parquet cache itself (about 1 GB, most of it the expression
dataset) is not shipped in this repo; the converted files above are
what the loader and the tools read, and this section is the recipe
that regenerates them.

## Loading

`brakecheck-cli load` creates six Relate RANGE indexes (`Gene(symbol)`,
`Drug(id)`, `Drug(name)`, `Disease(id)`, `Claim(text)`, `Paper(pmid)`),
loads Gene nodes for every symbol in the edge list, one edge per filed
interaction with its sources, paper, and references as properties, then
attaches the Drug and Disease nodes with their TARGETS and USED_FOR
edges in batched `UNWIND` transactions. By default it loads the full
Open Targets layer (`data/opentargets_mechanisms_full.json` and
`data/opentargets_diseases_full.json`: 7,464 drugs, 1,074 diseases,
19,290 TARGETS edges, 6,803 USED_FOR edges, and 635 bare Gene nodes
for target genes outside the OmniPath network), matching the shipped
`store/`. Pass `--mechanisms data/opentargets_drug_mechanisms.json`
to build the minimal 7-drug demo layer instead. Writes are grouped with
the Relate connection's `begin()`/`commit()` calls; the Cypher dialect
has no BEGIN or COMMIT statements.

## Attribution

OmniPath redistributes more than a hundred original resources and carries
no single license of its own; each original resource keeps its license.
Cite OmniPath (Turei et al., Nature Methods 2016; 2026 update, Nucleic
Acids Research 54(D1):D652-D660) and Open Targets for the drug links, and
keep the `sources` and `references` properties on every shipped edge so
attribution travels with the data. The edge list is a derived pull of
those public sources, not original data.
