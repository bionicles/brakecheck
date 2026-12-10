# BrakeCheck ingest plan — ready for Dec 2 (2026-12-01 evening)

Status: PREP ONLY. No data downloaded, no public repo created. The green-light
from the user is still the trigger; this file exists so Dec 2 starts on the
real load instead of on endpoint archaeology.

## What was verified live tonight (2026-12-01 ~23:48 UTC)

OmniPath web service, `interactions` query type, returns TSV. A live query
for EGFR (P00533) returned rows with exactly these columns:

```
source  target  is_directed  is_stimulation  is_inhibition
consensus_direction  consensus_stimulation  consensus_inhibition
sources  references
```

- Sign lives in `is_stimulation` / `is_inhibition` (True/False). Use those,
  not the consensus columns, for the edge sign: ACTIVATES iff
  `is_stimulation` is True and `is_inhibition` is False; INHIBITS iff the
  reverse. Rows where both are True, both False, or `is_directed` is False
  are NOT signed directed edges and do not enter the graph.
- `references` is a semicolon list of `SOURCE:PMID` pairs (e.g.
  `SIGNOR:7518560`). Some rows have an EMPTY references field even when
  sources are listed. Every BrakeCheck hop must print a paper, so an edge
  with no PMID in `references` is dropped, not kept paperless.
- `genesymbols=1` adds `source_genesymbol` / `target_genesymbol` columns
  (see the ingest recipe for the exact URL and the column correction).
- Docs source: https://omnipathdb.org/ (homepage, "Web service" section)
  and the pypath webservice doc linked from it
  (https://github.com/saezlab/pypath/blob/master/webservice.rst), both read
  2026-12-01. Example query that returned the columns above:
  `https://omnipathdb.org/interactions/?partners=P00533&fields=sources,references`

## Ingest recipe (Dec 2)

1. Full signed directed human set, no `partners` filter. Exact URL,
   already proven by the program's own OmniPath extractor
   (`extractors/src/sources/omnipath.rs` in the private repo — reuse its
   query knowledge, NOT its code or cached data):
   `https://omnipathdb.org/interactions?datasets=omnipath&organisms=9606&format=tsv&genesymbols=1&fields=sources,references`
   Default dataset is `omnipath` (the curated paper optimum). Do NOT add
   `pathwayextra` / `kinaseextra`: those carry no literature reference, so
   their edges could never print a paper.
   Column note, corrected against that extractor: `genesymbols=1` ADDS
   `source_genesymbol` / `target_genesymbol` columns; `source` / `target`
   stay UniProt accessions. Use the genesymbol columns for node names.
   A minority of records lack gene symbols; drop those rows (same as the
   extractor does), and drop self-loops (source == target).
2. Keep, per row: source symbol, target symbol, sign, sources list,
   first PMID from `references` (plus the full list kept in the edge
   properties for the README audit trail).
3. Dedup: same (source, target, sign) from several resources = ONE edge.
   Keep the union of sources and PMIDs; the printed paper is the first
   PMID in the merged list. Count rows before/after dedup and file both
   numbers in the repo README so judges can reproduce the load.
4. Drug-target-disease links from Open Targets (per DESIGN.md): use the
   Platform GraphQL `knownDrugs` query for the chosen disease to get
   drug name, target gene symbol and mechanism of action — lightest route
   for a one-disease demo. Confirm the current GraphQL endpoint from the
   Open Targets docs at build time; do not hard-code an endpoint from
   memory. Bulk alternative already proven in-repo
   (`extractors/src/sources/opentargets.rs`): the Platform 26.09 release
   output at `https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.09/output`
   (evidence dataset), if the demo ever needs more than one disease.
   One drug, one disease, one target for the demo either way.
5. Load into Relate with `relate-db==1.5.0` (pinned; see SPIKE.md) using
   the same `conn.autocommit = False … conn.commit()` pattern the spike
   proved for the claim write-back. No Cypher `BEGIN`/`COMMIT`.

## Demo pair: pick AFTER the load, not before

DESIGN.md leaves the disease/drug pair open, and that is correct. Do not
pre-commit to a pair before seeing the loaded graph. After ingest, run the
spike's Q1/Q2 queries from each candidate drug target and pick the pair
that satisfies all of: (a) a signed path of 2-3 hops from target to a
disease readout gene, (b) at least one INHIBITS edge touching a path node
(the brake for Q2), (c) a PMID on every hop. Candidates to test first
(test, do not assume): Dupixent / IL4RA / STAT6 signalling in eczema;
an EGFR inhibitor / EGFR / downstream readout. If no candidate clears
all three, widen the readout choice before widening the graph.

## IP hygiene (hard boundary, from DESIGN.md)

- Build ONLY from the public OmniPath / Open Targets pulls above.
- Do NOT reuse the private sysbio repo's signed-edge atlas export: it
  mixes sources and would drag private provenance into a public repo.
  Rebuilding from public sources is the point, not a DRY violation.
- No sentinel material, no unfiled IP, no cure claims anywhere in the
  entry. Frame as network exploration + evidence provenance.

## Licensing / attribution (verified on omnipathdb.org tonight)

OmniPath redistributes 100+ original resources and carries NO single
license of its own; each original resource keeps its license. For a
non-commercial hackathon entry this is fine, but the README must:
cite OmniPath (Turei et al., Nature Methods 2016; 2026 update, Nucleic
Acids Res 54(D1):D652-D660), name Open Targets as the drug-link source,
and keep `sources` + `references` on every shipped edge so attribution
travels with the data. Do not claim the edge list is ours.

## Size guard (decision point at ingest)

The full signed directed set has not been counted yet. Measure it at
ingest. If the directory store is too large to ship comfortably inside
the repo, ship the demo-disease neighbourhood subgraph as the store
plus the ingest script that rebuilds the full graph; do not silently
shrink the graph and keep calling it the full network. File the row
counts either way.

## Schedule risk carried into Dec 6

The git remote (GitHub via the tunnel proxy) was still resetting at
~23:44 UTC tonight (`Connection reset by 198.19.0.1 port 3128`), the
same intermittent fault that stranded two red-team corrections locally
earlier today (tracking update 2026-12-01T22:53:14Z). The hourly loop
retries the push. The Dec 6 "repo public" step assumes a working push;
if the fault is still biting then, that step slips, not the build.
Do not let a push failure masquerade as a build failure.
