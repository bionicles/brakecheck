# Data Sources and Licensing Notes

BrakeCheck's Rust source code (`crates/`) is licensed under the MIT License
(see `../LICENSE`). The derived public biological datasets bundled under
`data/` and indexed in `store/` come from the upstream public resources below
and remain subject to their respective upstream terms and attribution
requirements.

## 1. OmniPath Signed Directed Interactions

- **Files:** `data/omnipath_raw.tsv`, `data/edges.json`, and the `Gene`,
  `ACTIVATES`, and `INHIBITS` layers inside `store/`.
- **Source:** OmniPath web service (`https://omnipathdb.org/`), curated
  `omnipath` human dataset (`organisms=9606`), pulled with `sources` and
  `references`.
- **Citation:** Türei et al., *Nature Methods* 13, 966–967 (2016); 2026
  update, *Nucleic Acids Research* 54(D1):D652–D660.
- **License note:** OmniPath aggregates more than a hundred curated pathway
  and signaling databases and does not replace their individual licenses. Some
  constituent academic databases (such as HPRD, SIGNOR, PhosphoSitePlus, and
  others) carry non-commercial or share-alike terms. Every edge in
  `data/edges.json` and `store/` preserves its full `sources` list and PubMed
  `references` so upstream attribution always travels with the data. Users
  intending commercial redistribution of bundled OmniPath subsets should audit
  the constituent database licenses or filter by `sources` accordingly.

## 2. Open Targets Platform (Release 26.12)

- **Files:** `data/opentargets_mechanisms_full.json`,
  `data/opentargets_diseases_full.json`, `data/opentargets_drug_warnings.json`,
  `data/opentargets_tissue_expression.json`, `data/opentargets_aliases.json`,
  the demo slice (`opentargets_drug_mechanisms.json`,
  `opentargets_diseases.json`), and the `Drug`, `Disease`, `Warning`, `Tissue`,
  `TARGETS`, `USED_FOR`, `HAS_WARNING`, `EXPRESSED_IN`, and node `aliases`
  layers inside `store/`.
- **Source:** Open Targets Platform GraphQL API and EBI bulk release `26.12`
  (`https://platform.opentargets.org/`).
- **Upstream components:**
  - Drug mechanisms, molecules, synonyms, and warnings originate primarily from
    ChEMBL (EBI, CC BY-SA 3.0) and FDA/regulatory drug-warning curations
    distributed via Open Targets.
  - Baseline bulk RNA-seq tissue expression originates from GTEx as harmonized
    by Open Targets `baseline_expression`.
  - Gene symbols, Ensembl IDs, and synonyms originate from Ensembl / HGNC via
    Open Targets `target`.
- **Citation:** Ochoa et al., *Nucleic Acids Research* (Open Targets Platform).

## 3. Embedded Graph Engine

- **Dependency:** `relate = "=1.6.0"` from crates.io
  (`https://relatedb.ai`, `https://github.com/relatedb/relate`), subject to its
  published crate license.

## 4. Rebuilding from Scratch

All files in `data/` and `store/` are reproducible from public sources as
documented in `../INGEST.md`. Nothing in this repository derives from private,
proprietary, or patient-level clinical data.
