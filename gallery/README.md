# BrakeCheck screenshots

The first nine screenshots show the local [report viewer](../docs/viewer.html)
in Chromium. The last two show the CLI running in a terminal. Each PNG is
1800 × 1200. Predictions describe paths in the graph. Check the papers for
the conditions of each study.

| | |
|---|---|
| [![Two routes from EGFR to MAPK1](01-opposing-paths.png)](01-opposing-paths.png) | [![Inhibitors along the path to AKT1](02-trastuzumab.png)](02-trastuzumab.png) |
| **01 · Opposite predictions.** One extra step changes the predicted direction from EGFR to MAPK1. | **02 · What pushes back?** The trastuzumab example finds 51 inhibitory links. Open the outer genes to inspect their papers. |
| [![Upstream search in lung tissue](03-lung.png)](03-lung.png) | [![Negative feedback loop](04-feedback.png)](04-feedback.png) |
| **03 · Start with the readout.** A lung expression filter leaves 744 genes within two steps of STAT3. Two drugs act on FGFR3 in opposite ways. | **04 · Follow a feedback loop.** One inhibitory step turns the route back to NR3C1 into a negative cycle. |
| [![Three claims about dupilumab](05-claim-check.png)](05-claim-check.png) | [![Study with a disputed sign](06-papers.png)](06-papers.png) |
| **05 · Test three claims.** JAK1 is close to the shortest path. GATA3 takes a detour. No path passes through ABAT. | **06 · Check the paper.** A review note flags a study that disagrees with the graph about CBL and JAK2. |
| [![A backup route to STAT6](07-backup-route.png)](07-backup-route.png) | [![Two hypothetical effects on GAPDH](08-binding.png)](08-binding.png) |
| **07 · Remove a link.** A backup route through IRS1 and PTPN1 preserves the predicted direction. | **08 · Know when to stop.** The record says omigapil binds GAPDH. BrakeCheck shows both possible directions. |
| [![Codeine warnings by region](09-warnings.png)](09-warnings.png) | [![CLI resolving ambiguous names](10-aliases.png)](10-aliases.png) |
| **09 · Check the region.** Follow each warning to its source before applying it elsewhere. | **10 · Resolve a name.** Two exact alias matches stop a check. The researcher gets to choose. |
| [![Cypher query on the local store](11-cypher.png)](11-cypher.png) | |
| **11 · Ask Relate directly.** Count drugs and inhibitory signals for nine targets in one Cypher query. | |

## Try these views

After [setup](../README.md#setup-and-run), save a report with any command
below. Open `docs/viewer.html` in your browser, click **Open report**, and
select the JSON file. The viewer reads the file locally. Click a paper link
to visit PubMed. It shows a sample of large networks and the first feedback
loop. The JSON file contains the full check result.

**01 · Predictions**

```bash
brakecheck-cli check --drug GEFITINIB --readout MAPK1 --no-write --json > gefitinib.json
```

**02 · Network**

```bash
brakecheck-cli check --drug TRASTUZUMAB --readout AKT1 --no-write --json > trastuzumab.json
```

**03 · Upstream**

```bash
brakecheck-cli influence --readout STAT3 --tissue Lung --max-hops 2 --json > lung.json
```

**04 · Feedback**

```bash
brakecheck-cli check --drug DEXAMETHASONE --readout NFKB1 --no-write --json > dexamethasone.json
```

**05–07 · Claims, Papers and Remove link** use `target/demo.json`.

```bash
just demo
```

**08 · Predictions**

```bash
brakecheck-cli check --drug OMIGAPIL --readout APEX1 --no-write --json > omigapil.json
```

**09 · Warnings**

```bash
brakecheck-cli check --drug CODEINE --readout OPRM1 --no-write --json > codeine.json
```

**10 · Ambiguous alias** intentionally returns an error.

```bash
brakecheck-cli check --drug Salbutamol --readout CREB1
```

```bash
brakecheck-cli find Salbutamol --kind drug
```

```bash
brakecheck-cli find ERBB1 --kind gene
```

```bash
brakecheck-cli find Ozempic --kind drug
```

**11 · Cypher**

```bash
brakecheck-cli query --cypher "
MATCH (g:Gene)-[:INHIBITS]->(t:Gene)<-[:TARGETS]-(d:Drug)
WHERE t.symbol IN ['EGFR','ERBB2','JAK2','JAK1','ABL1','AKT1','MAPK1','STAT3','EP300']
RETURN t.symbol AS target, count(DISTINCT d) AS drugs,
       count(DISTINCT g) AS brakes
ORDER BY drugs DESC"
```
