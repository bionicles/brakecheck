//! Artifact writing and ranked drug-candidate analysis for `influence`.
//!
//! Splits the gene layer (`report.md`, `paths_genes.tsv`, `subgraph_paths.html`)
//! from the drug layer (`drugs.md`, `paths.tsv`, `subgraph_drugs.html`,
//! `subgraph_drugs.dot`), plus `summary.txt`, `reproduce.sh`, and structured
//! JSON (`InfluenceSummary`).
//!
//! Ranking instead of saturation:
//! On dense literature graphs, almost every upstream gene has *some* longer
//! opposing detour within 6 hops. Rather than burying 1-hop and 2-hop drugs
//! (like Ruxolitinib and Dupilumab on STAT6) inside a 4,673-drug "conflicts"
//! pile, BrakeCheck ranks walked candidates by:
//!   1. Shortest target distance (`target_distance` ASC)
//!   2. Horizon margin to the nearest opposing detour (`opposite_distance - target_distance` DESC,
//!      with unopposed routes ranked first at the same distance)
//!   3. Weakest-link OmniPath source support (`min_sources` DESC)
//!   4. Deterministic drug name tie-break
//!
//! Drugs whose shortest opposing routes tie at the exact same hop distance
//! (`margin == 0`) are reported separately as **Immediate Ties (Conflicts)**,
//! and every horizon-dominant drug explicitly states the hop length of its
//! nearest opposing detour when one exists.
//!
//! `drugs.md` stays compact and readable (capped top sections when thousands
//! of drugs hit, with the complete unfiltered set always written to `paths.tsv`).

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::path::Path;

use serde::{Deserialize, Serialize};

use crate::ladder::{
    format_signed_witness, format_witness, witness_min_sources, EdgeWeights, Influence, Preimage,
    Witness,
};
use crate::queries::DrugTargetAction;
use crate::resolve::ResolutionRecord;
use crate::tissue::TissueMap;
use crate::warnings::{DrugWarning, WarningsMap};
use crate::Result;

/// Threshold above which `drugs.md` switches from printing every single
/// row inline to printing compact ranked top sections (pointing to
/// `paths.tsv` for the full unfiltered table).
const INLINE_DRUG_PATH_LIMIT: usize = 250;

/// Maximum number of ranked drugs drawn in `subgraph_drugs.html` and
/// `subgraph_drugs.dot` so the SVG stays legible instead of 150,000 px tall.
const MAX_SUBGRAPH_DRUGS: usize = 60;

/// Provenance stamp for a run: what produced this folder, from
/// what data, when.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Provenance {
    /// Run time as `YYYYMMDD-HHMMSS` (UTC).
    pub generated_stamp: String,
    /// Tool name and version, e.g. `"brakecheck-cli 0.1.0"`.
    pub tool: String,
    /// Edges in the signed gene network the traversal ran on.
    pub edge_count: usize,
    /// Genes in that signed gene network.
    pub gene_count: usize,
    /// `(drugs, diseases)` in the store, or `None` under `--no-drugs`.
    pub drug_layer: Option<(usize, usize)>,
    /// Tissue expression coverage state for this run.
    pub tissue: TissueStamp,
    /// Tool version alone.
    pub tool_version: String,
    /// Source commit the tool was built from, when captured.
    pub git_commit: Option<String>,
    /// SHA-256 of the edge file / store snapshot identifier.
    pub edges_sha256: String,
    /// Where the drug layer came from, when identifiable.
    pub drug_source: Option<DrugSource>,
}

/// The identified source of a run's drug layer, for `reproduce.sh` pins.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub enum DrugSource {
    /// An Open Targets release the drug layer was pulled from.
    Release(String),
    /// The filed demo mechanisms file (`data/opentargets_drug_mechanisms.json`).
    MechanismsFile { sha256: String },
    /// The filed full mechanisms file (`data/opentargets_mechanisms_full.json`).
    FullMechanismsFile { sha256: String },
}

/// Tissue data state stamped into provenance headers.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub enum TissueStamp {
    /// No tissue data present in store or sidecar.
    Absent,
    /// Tissue expression loaded: `genes` genes/complexes with at least one
    /// expressed tissue (out of total network genes; unmapped genes are
    /// excluded under `--tissue`) across `tissues` tissues.
    Present {
        genes: usize,
        tissues: usize,
        filter: Option<String>,
    },
}

fn provenance_lines(prov: &Provenance, max_hops: usize) -> String {
    let drug_line = match prov.drug_layer {
        Some((drugs, diseases)) => format!("{drugs} drugs, {diseases} diseases"),
        None => "no drug layer (--no-drugs)".to_string(),
    };
    let tissue_line = match &prov.tissue {
        TissueStamp::Absent => {
            "no tissue data (neither Relate :Tissue nodes nor opentargets_tissue_expression.json present)"
                .to_string()
        }
        TissueStamp::Present { genes, tissues, filter: None } => {
            format!("present: {genes} expressed genes/complexes across {tissues} tissues (genes without expression data are excluded under --tissue)")
        }
        TissueStamp::Present { genes, tissues, filter: Some(name) } => format!(
            "present: {genes} expressed genes/complexes across {tissues} tissues; run filtered to {name} (unmapped genes excluded conservatively)"
        ),
    };
    format!(
        "Provenance\n- generated: {} (UTC)\n- tool: {}\n- data: OmniPath signed interactions and Open Targets drug mechanisms, loaded in Relate\n- signed network: {} edges over {} genes\n- store drug layer: {drug_line}\n- tissue data: {tissue_line}\n- hop cap: {max_hops}\n",
        prov.generated_stamp, prov.tool, prov.edge_count, prov.gene_count,
    )
}

fn footer() -> String {
    format!("\n{}\n", crate::DISCLAIMER)
}

/// The sign of a drug's action on its target, from the Open
/// Targets action type filed on the TARGETS edge:
/// - `-1` pushes target activity down (inhibitor, antagonist,
///   inverse agonist, blocker, negative modulator / NAM, degrader,
///   disrupting agent, proteolytic / hydrolytic enzyme),
/// - `+1` pushes target activity up (agonist, partial agonist,
///   activator, positive modulator / PAM, channel opener, exogenous
///   protein / gene replacement),
/// - `0` means the action text names no directional effect.
pub fn action_sign(action: Option<&str>) -> i8 {
    let Some(a) = action else { return 0 };
    let a = a.to_ascii_uppercase();
    if a.contains("INVERSE AGONIST")
        || a.contains("INHIBIT")
        || a.contains("ANTAGONIST")
        || a.contains("BLOCKER")
        || a.contains("NEGATIVE")
        || a.contains("DEGRADER")
        || a.contains("DISRUPTING")
        || a.contains("PROTEOLYTIC")
        || a.contains("HYDROLYTIC")
    {
        -1
    } else if a.contains("AGONIST")
        || a.contains("ACTIVATOR")
        || a.contains("POSITIVE")
        || a.contains("OPENER")
        || a.contains("EXOGENOUS PROTEIN")
        || a.contains("EXOGENOUS GENE")
    {
        1
    } else {
        0
    }
}

/// One drug path: `drug -> target -> ... -> readout` along one
/// shortest simple-path witness for one sign.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct DrugPath {
    pub drug: String,
    pub target: String,
    pub action: Option<String>,
    pub mechanism: Option<String>,
    pub action_sign: i8,
    pub target_distance: usize,
    pub path_sign: i8,
    pub witness: Witness,
}

impl DrugPath {
    /// Net predicted effect on the readout (`action_sign * path_sign`),
    /// or `None` when the drug's action sign is unknown (`0`).
    pub fn net_effect(&self) -> Option<i8> {
        if self.action_sign == 0 {
            None
        } else {
            Some(self.action_sign * self.path_sign)
        }
    }

    /// Actual hop length of this specific witness path (`0` for direct hits).
    pub fn witness_hops(&self) -> usize {
        self.witness.len()
    }

    /// The gene chain of this path: `target, ..., readout`.
    pub fn genes(&self) -> Vec<String> {
        let mut v = vec![self.target.clone()];
        v.extend(self.witness.iter().map(|(g, _, _)| g.clone()));
        v
    }
}

/// Join the store's drug layer onto the pre-image: one `DrugPath` per
/// `(drug, target, action, sign)` whose target is the readout (distance 0)
/// or sits in the pre-image.
pub fn build_drug_paths(pre: &Preimage, actions: &[DrugTargetAction]) -> Vec<DrugPath> {
    build_drug_paths_filtered(pre, actions, true)
}

/// Join the store's drug layer onto the pre-image, controlling whether
/// direct (0-hop) hits on `pre.readout` are included (set `include_direct = false`
/// when a `--tissue` filter is active and `pre.readout` has no expression edge in
/// that tissue).
pub fn build_drug_paths_filtered(
    pre: &Preimage,
    actions: &[DrugTargetAction],
    include_direct: bool,
) -> Vec<DrugPath> {
    let mut out = Vec::new();
    for a in actions {
        if a.target == pre.readout {
            if include_direct {
                out.push(DrugPath {
                    drug: a.drug.clone(),
                    target: a.target.clone(),
                    action: a.action.clone(),
                    mechanism: a.mechanism.clone(),
                    action_sign: action_sign(a.action.as_deref()),
                    target_distance: 0,
                    path_sign: 1,
                    witness: Vec::new(),
                });
            }
            continue;
        }
        let Some(inf) = pre.genes.get(&a.target) else {
            continue;
        };
        for (sign, witness) in &inf.witnesses {
            out.push(DrugPath {
                drug: a.drug.clone(),
                target: a.target.clone(),
                action: a.action.clone(),
                mechanism: a.mechanism.clone(),
                action_sign: action_sign(a.action.as_deref()),
                target_distance: inf.distance,
                path_sign: *sign,
                witness: witness.clone(),
            });
        }
    }
    out
}

/// Ranked walked drug candidate (for `drugs.md`, `summary.txt`, `--json`, and MCP).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct RankedDrug {
    pub drug: String,
    pub target: String,
    pub action: Option<String>,
    pub net_effect: i8,
    pub shortest_hops: usize,
    /// Hop length of the shortest opposing-sign route for this drug, if any.
    pub opposing_hops: Option<usize>,
    /// `opposing_hops - shortest_hops` (`None` if completely unopposed within `max_hops`).
    pub margin: Option<usize>,
    /// Weakest-link OmniPath curation source count along the best witness.
    pub min_sources: usize,
    /// Best signed witness route (`target -> ... -> readout`).
    pub route: String,
    pub warning_badge: Option<String>,
}

/// Direct (0-hop) drug hit on the readout itself.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct DirectDrugHit {
    pub drug: String,
    pub target: String,
    pub actions: Vec<String>,
    pub mechanisms: Vec<String>,
    pub net_effects: Vec<i8>,
    pub warning_badge: Option<String>,
}

/// Machine-readable summary of an `influence` run (used by CLI `--json` and MCP).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct InfluenceSummary {
    pub readout: String,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub resolutions: Vec<ResolutionRecord>,
    pub max_hops: usize,
    pub tissue_filter: Option<String>,
    /// When `tissue_filter` is set, whether `readout` itself has a filed
    /// expression edge in that tissue (direct 0-hop hits are excluded if `false`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub readout_expressed_in_tissue: Option<bool>,
    pub preimage_genes: usize,
    pub genes_by_distance: BTreeMap<usize, usize>,
    pub total_drugs_hitting: usize,
    pub direct_drugs: Vec<DirectDrugHit>,
    pub horizon_dominant_down: Vec<RankedDrug>,
    pub horizon_dominant_up: Vec<RankedDrug>,
    pub immediate_tie_conflicts_count: usize,
    pub longer_horizon_conflicts_count: usize,
    pub uncalled_drugs_count: usize,
    pub withdrawn_drugs_count: usize,
    pub black_box_drugs_count: usize,
    pub disclaimer: String,
}

/// Rank all walked drug candidates by shortest-route distance, margin to
/// the nearest opposing detour, and weakest-link OmniPath source count.
pub fn summarize_influence(
    pre: &Preimage,
    drug_paths: &[DrugPath],
    max_hops: usize,
    tissue_filter: Option<String>,
    weights: &EdgeWeights,
    warnings: Option<&BTreeMap<String, Vec<DrugWarning>>>,
    top_n: usize,
) -> InfluenceSummary {
    let mut genes_by_distance: BTreeMap<usize, usize> = BTreeMap::new();
    for g in pre.genes.values() {
        *genes_by_distance.entry(g.distance).or_insert(0) += 1;
    }

    let badge_of = |drug: &str| -> Option<String> {
        warnings
            .and_then(|w| w.get(drug))
            .and_then(|ws| WarningsMap::severity_badge(ws))
    };

    let all_drugs: BTreeSet<&str> = drug_paths.iter().map(|p| p.drug.as_str()).collect();
    let mut withdrawn_drugs_count = 0usize;
    let mut black_box_drugs_count = 0usize;
    if let Some(wm) = warnings {
        for &d in &all_drugs {
            if let Some(ws) = wm.get(d) {
                if ws.iter().any(DrugWarning::is_withdrawn) {
                    withdrawn_drugs_count += 1;
                }
                if ws.iter().any(DrugWarning::is_black_box) {
                    black_box_drugs_count += 1;
                }
            }
        }
    }

    // Direct hits (distance 0), collapsing multiple actions cleanly per drug (e.g. Dilevalol).
    let direct_paths: Vec<&DrugPath> = drug_paths
        .iter()
        .filter(|p| p.target_distance == 0)
        .collect();
    let mut direct_drugs: Vec<DirectDrugHit> = Vec::new();
    for (drug, ps) in paths_by_drug(&direct_paths) {
        let actions: Vec<String> = ps
            .iter()
            .filter_map(|p| p.action.clone())
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect();
        let mechanisms: Vec<String> = ps
            .iter()
            .filter_map(|p| p.mechanism.clone())
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect();
        let net_effects: Vec<i8> = ps
            .iter()
            .filter_map(|p| p.net_effect())
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect();
        direct_drugs.push(DirectDrugHit {
            warning_badge: badge_of(&drug),
            drug,
            target: pre.readout.clone(),
            actions,
            mechanisms,
            net_effects,
        });
    }

    // Walked routes: rank by shortest distance, margin to opposing sign, min_sources.
    let walked_paths: Vec<&DrugPath> = drug_paths
        .iter()
        .filter(|p| p.target_distance > 0)
        .collect();
    let mut dominant_down: Vec<RankedDrug> = Vec::new();
    let mut dominant_up: Vec<RankedDrug> = Vec::new();
    let mut immediate_tie_conflicts_count = 0usize;
    let mut longer_horizon_conflicts_count = 0usize;
    let mut uncalled_drugs_count = 0usize;

    for (drug, ps) in paths_by_drug(&walked_paths) {
        let mut best_down: Option<(usize, usize, &DrugPath)> = None; // (hops, neg_min_sources, path)
        let mut best_up: Option<(usize, usize, &DrugPath)> = None;
        for p in &ps {
            let Some(net) = p.net_effect() else { continue };
            let hops = p.witness_hops();
            let min_sc = witness_min_sources(&p.target, &p.witness, weights);
            let slot = if net < 0 {
                &mut best_down
            } else {
                &mut best_up
            };
            let better = match *slot {
                None => true,
                Some((bh, bsc, bp)) => {
                    (hops, std::cmp::Reverse(min_sc), p.target.as_str())
                        < (bh, std::cmp::Reverse(bsc), bp.target.as_str())
                }
            };
            if better {
                *slot = Some((hops, min_sc, p));
            }
        }

        match (best_down, best_up) {
            (None, None) => uncalled_drugs_count += 1,
            (Some((dh, dsc, dp)), Some((uh, _, _))) if dh < uh => {
                longer_horizon_conflicts_count += 1;
                dominant_down.push(RankedDrug {
                    warning_badge: badge_of(&drug),
                    drug,
                    target: dp.target.clone(),
                    action: dp.action.clone(),
                    net_effect: -1,
                    shortest_hops: dh,
                    opposing_hops: Some(uh),
                    margin: Some(uh - dh),
                    min_sources: dsc,
                    route: format_signed_witness(&dp.target, &dp.witness),
                });
            }
            (Some((dh, _, _)), Some((uh, usc, up))) if uh < dh => {
                longer_horizon_conflicts_count += 1;
                dominant_up.push(RankedDrug {
                    warning_badge: badge_of(&drug),
                    drug,
                    target: up.target.clone(),
                    action: up.action.clone(),
                    net_effect: 1,
                    shortest_hops: uh,
                    opposing_hops: Some(dh),
                    margin: Some(dh - uh),
                    min_sources: usc,
                    route: format_signed_witness(&up.target, &up.witness),
                });
            }
            (Some((dh, _, _)), Some((uh, _, _))) if dh == uh => {
                immediate_tie_conflicts_count += 1;
            }
            (Some((dh, dsc, dp)), None) => {
                dominant_down.push(RankedDrug {
                    warning_badge: badge_of(&drug),
                    drug,
                    target: dp.target.clone(),
                    action: dp.action.clone(),
                    net_effect: -1,
                    shortest_hops: dh,
                    opposing_hops: None,
                    margin: None,
                    min_sources: dsc,
                    route: format_signed_witness(&dp.target, &dp.witness),
                });
            }
            (None, Some((uh, usc, up))) => {
                dominant_up.push(RankedDrug {
                    warning_badge: badge_of(&drug),
                    drug,
                    target: up.target.clone(),
                    action: up.action.clone(),
                    net_effect: 1,
                    shortest_hops: uh,
                    opposing_hops: None,
                    margin: None,
                    min_sources: usc,
                    route: format_signed_witness(&up.target, &up.witness),
                });
            }
            _ => {}
        }
    }

    let sort_ranked = |list: &mut Vec<RankedDrug>| {
        list.sort_by(|a, b| {
            // Shortest distance first; then unopposed / larger margin; then stronger source support.
            let am = a.margin.unwrap_or(usize::MAX);
            let bm = b.margin.unwrap_or(usize::MAX);
            a.shortest_hops
                .cmp(&b.shortest_hops)
                .then(bm.cmp(&am))
                .then(b.min_sources.cmp(&a.min_sources))
                .then(a.drug.cmp(&b.drug))
        });
        if top_n > 0 {
            list.truncate(top_n);
        }
    };
    sort_ranked(&mut dominant_down);
    sort_ranked(&mut dominant_up);

    InfluenceSummary {
        readout: pre.readout.clone(),
        resolutions: Vec::new(),
        max_hops,
        tissue_filter,
        readout_expressed_in_tissue: None,
        preimage_genes: pre.genes.len(),
        genes_by_distance,
        total_drugs_hitting: all_drugs.len(),
        direct_drugs,
        horizon_dominant_down: dominant_down,
        horizon_dominant_up: dominant_up,
        immediate_tie_conflicts_count,
        longer_horizon_conflicts_count,
        uncalled_drugs_count,
        withdrawn_drugs_count,
        black_box_drugs_count,
        disclaimer: crate::DISCLAIMER.to_string(),
    }
}

fn sign_arrow(sign: i8) -> &'static str {
    match sign {
        1 => "+1",
        -1 => "-1",
        _ => "0",
    }
}

fn effect_word(net: Option<i8>) -> &'static str {
    match net {
        Some(1) => "pushes the readout up",
        Some(-1) => "pushes the readout down",
        Some(_) => "pushes the readout in an unnamed direction",
        None => "net effect not called (drug action sign unknown)",
    }
}

fn class_counts(genes: &[&Influence]) -> (usize, usize, usize) {
    let (mut act, mut inh, mut both) = (0usize, 0usize, 0usize);
    for g in genes {
        match g.signs.as_slice() {
            [1] => act += 1,
            [-1] => inh += 1,
            _ => both += 1,
        }
    }
    (act, inh, both)
}

/// The gene layer as Markdown: the complete pre-image in distance order,
/// omitting empty distance sections, with the provenance stamp in the header.
pub fn report_markdown(pre: &Preimage, max_hops: usize, prov: &Provenance) -> String {
    let readout = &pre.readout;
    let all: Vec<&Influence> = pre.genes.values().collect();
    let (act, inh, both) = class_counts(&all);

    let mut s = String::new();
    s.push_str(&format!(
        "# BrakeCheck influence report: who can reach {readout}?\n\n"
    ));
    s.push_str(&provenance_lines(prov, max_hops));
    s.push('\n');
    s.push_str(&format!(
        "{} genes can reach {readout} within {max_hops} hops \
         ({act} activates only, {inh} inhibits only, {both} both signs).\n\n",
        all.len(),
    ));
    s.push_str(&format!(
        "This report is the gene layer only, and it is complete: every gene in \
         the pre-image, at every distance, with its sign class and a deterministic \
         shortest simple-path witness per sign. subgraph_paths.html draws every \
         pre-image gene: {} nodes (all {} pre-image genes plus the readout) against a \
         full set of {} genes. paths_genes.tsv is the same set as a table. ",
        all.len() + 1,
        all.len(),
        all.len(),
    ));
    match prov.drug_layer {
        Some(_) => s.push_str("The drug layer is in drugs.md and paths.tsv.\n\n"),
        None => s.push_str(
            "No drug layer was computed (--no-drugs), so this folder has no drug artifacts.\n\n",
        ),
    }
    s.push_str("Counts by distance:\n\n");
    for d in 1..=max_hops {
        let at_d: Vec<&Influence> = pre.genes.values().filter(|g| g.distance == d).collect();
        if at_d.is_empty() {
            continue;
        }
        let (a, i, b) = class_counts(&at_d);
        s.push_str(&format!(
            "- distance {d}: {} genes ({a} activates only, {i} inhibits only, {b} both signs)\n",
            at_d.len()
        ));
    }
    s.push('\n');

    for d in 1..=max_hops {
        let at_d: Vec<&Influence> = pre.genes.values().filter(|g| g.distance == d).collect();
        if at_d.is_empty() {
            continue;
        }
        s.push_str(&format!("## Distance {d} ({} genes)\n\n", at_d.len()));
        for g in &at_d {
            let mut parts: Vec<String> = Vec::new();
            for (sign, witness) in &g.witnesses {
                parts.push(format!(
                    "{} via {}",
                    sign_arrow(*sign),
                    format_witness(&g.gene, witness)
                ));
            }
            s.push_str(&format!(
                "- {} ({}): {}\n",
                g.gene,
                g.sign_class(),
                parts.join("; ")
            ));
        }
        s.push('\n');
    }

    s.push_str(&footer());
    s
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum NetGroup {
    BothWays,
    Down,
    Up,
    NotCalled,
}

fn net_group(paths: &[&DrugPath]) -> NetGroup {
    let mut up = false;
    let mut down = false;
    for p in paths {
        match p.net_effect() {
            Some(1) => up = true,
            Some(-1) => down = true,
            _ => {}
        }
    }
    match (up, down) {
        (true, true) => NetGroup::BothWays,
        (true, false) => NetGroup::Up,
        (false, true) => NetGroup::Down,
        (false, false) => NetGroup::NotCalled,
    }
}

fn paths_by_drug<'a>(drug_paths: &[&'a DrugPath]) -> Vec<(String, Vec<&'a DrugPath>)> {
    let mut by_drug: BTreeMap<&str, Vec<&DrugPath>> = BTreeMap::new();
    for p in drug_paths {
        by_drug.entry(p.drug.as_str()).or_default().push(p);
    }
    by_drug
        .into_iter()
        .map(|(d, ps)| (d.to_string(), ps))
        .collect()
}

fn shared_opposite_genes(
    drug_paths: &[&DrugPath],
    readout: &str,
) -> Vec<(String, Vec<String>, Vec<String>)> {
    let mut down: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
    let mut up: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
    for p in drug_paths {
        let Some(net) = p.net_effect() else { continue };
        let map = if net < 0 { &mut down } else { &mut up };
        for gene in p.genes() {
            if gene != readout {
                map.entry(gene).or_default().insert(p.drug.clone());
            }
        }
    }
    let mut out = Vec::new();
    for (gene, down_drugs) in &down {
        let Some(up_drugs) = up.get(gene) else {
            continue;
        };
        let opposed = down_drugs.iter().any(|d| !up_drugs.contains(d))
            || up_drugs.iter().any(|u| !down_drugs.contains(u));
        if opposed {
            out.push((
                gene.clone(),
                down_drugs.iter().cloned().collect(),
                up_drugs.iter().cloned().collect(),
            ));
        }
    }
    out
}

fn compact_path_line(p: &DrugPath) -> String {
    let net = match p.net_effect() {
        Some(n) => format!("nets {}", sign_arrow(n)),
        None => "net not called".to_string(),
    };
    format!(
        "{} -> {} ({net})",
        p.drug,
        format_witness(&p.target, &p.witness)
    )
}

fn format_ranked_line(r: &RankedDrug) -> String {
    let badge = r
        .warning_badge
        .as_deref()
        .map(|b| format!(" [{b}]"))
        .unwrap_or_default();
    let margin_str = match (r.margin, r.opposing_hops) {
        (Some(m), Some(opp)) => format!("margin +{m} (opposing detour at {opp} hops)"),
        _ => "unopposed within hop cap".to_string(),
    };
    let act = r.action.as_deref().unwrap_or("action not filed");
    format!(
        "- {}{badge} -> {} ({act}; {} hop{}, {margin_str}, min {} source{}): {}",
        r.drug,
        r.route,
        r.shortest_hops,
        if r.shortest_hops == 1 { "" } else { "s" },
        r.min_sources,
        if r.min_sources == 1 { "" } else { "s" },
        effect_word(Some(r.net_effect)),
    )
}

/// The drug layer as Markdown (backwards-compatible wrapper with empty weights & no warnings).
pub fn drugs_markdown(
    pre: &Preimage,
    drug_paths: &[DrugPath],
    max_hops: usize,
    prov: &Provenance,
    tissue: Option<&TissueMap>,
) -> String {
    drugs_markdown_full(
        pre,
        drug_paths,
        max_hops,
        prov,
        tissue,
        None,
        &EdgeWeights::new(),
    )
}

/// Same as [`drugs_markdown`], additionally annotating safety warnings.
pub fn drugs_markdown_with_warnings(
    pre: &Preimage,
    drug_paths: &[DrugPath],
    max_hops: usize,
    prov: &Provenance,
    tissue: Option<&TissueMap>,
    warnings: Option<&BTreeMap<String, Vec<DrugWarning>>>,
) -> String {
    drugs_markdown_full(
        pre,
        drug_paths,
        max_hops,
        prov,
        tissue,
        warnings,
        &EdgeWeights::new(),
    )
}

/// Complete ranked drug-layer Markdown writer. Stays compact (~50–250 KB)
/// even on dense full-layer hubs (like STAT6 / HMGCR) by presenting Direct
/// hits, qualified Safety warnings, Top Ranked Shortest-Horizon Candidates,
/// and compact per-distance / per-tissue summaries while writing the
/// complete unfiltered table to `paths.tsv`.
pub fn drugs_markdown_full(
    pre: &Preimage,
    drug_paths: &[DrugPath],
    max_hops: usize,
    prov: &Provenance,
    tissue: Option<&TissueMap>,
    warnings: Option<&BTreeMap<String, Vec<DrugWarning>>>,
    weights: &EdgeWeights,
) -> String {
    let readout = &pre.readout;
    let n_drugs: BTreeSet<&str> = drug_paths.iter().map(|p| p.drug.as_str()).collect();
    let n_pairs: BTreeSet<(&str, &str)> = drug_paths
        .iter()
        .map(|p| (p.drug.as_str(), p.target.as_str()))
        .collect();
    let badge_for = |drug: &str| -> String {
        warnings
            .and_then(|w| w.get(drug))
            .and_then(|ws| WarningsMap::severity_badge(ws))
            .map(|b| format!(" [{b}]"))
            .unwrap_or_default()
    };

    let direct_paths: Vec<&DrugPath> = drug_paths
        .iter()
        .filter(|p| p.target_distance == 0)
        .collect();
    let walked_paths: Vec<&DrugPath> = drug_paths
        .iter()
        .filter(|p| p.target_distance > 0)
        .collect();
    let n_direct_drugs: BTreeSet<&str> = direct_paths.iter().map(|p| p.drug.as_str()).collect();

    let compact_mode = drug_paths.len() > INLINE_DRUG_PATH_LIMIT;

    let tissue_cache: HashMap<Vec<String>, Vec<String>> = match tissue {
        Some(t) => {
            let mut cache: HashMap<Vec<String>, Vec<String>> = HashMap::new();
            for p in drug_paths {
                let genes = p.genes();
                cache
                    .entry(genes)
                    .or_insert_with_key(|g| t.complete_tissues(g));
            }
            cache
        }
        None => HashMap::new(),
    };

    let summary = summarize_influence(pre, drug_paths, max_hops, None, weights, warnings, 50);

    let mut s = String::new();
    s.push_str(&format!(
        "# BrakeCheck drug layer: drugs that can reach {readout}\n\n"
    ));
    s.push_str(&provenance_lines(prov, max_hops));
    s.push('\n');
    s.push_str(&format!(
        "{} drugs in the store target {readout} itself or a gene in its pre-image \
         ({} drug targets, {} drug paths; {} direct). The gene layer is in report.md; \
         paths.tsv holds the complete unfiltered table of all {} drug paths; \
         subgraph_drugs.html and subgraph_drugs.dot draw the top drug paths.\n\n",
        n_drugs.len(),
        n_pairs.len(),
        drug_paths.len(),
        n_direct_drugs.len(),
        drug_paths.len(),
    ));

    // --- 1. Direct hits first (distance 0) ---
    if !direct_paths.is_empty() {
        s.push_str(&format!(
            "## Direct: drugs that target {readout} itself\n\n"
        ));
        s.push_str(&format!(
            "These drugs have a TARGETS edge straight onto {readout}: distance 0, \
             no intermediate genes, so each net effect below is the drug's action \
             on {readout} itself.\n\n"
        ));
        let walked_counts: BTreeMap<&str, usize> = {
            let mut counts: BTreeMap<&str, usize> = BTreeMap::new();
            for p in &walked_paths {
                *counts.entry(p.drug.as_str()).or_insert(0) += 1;
            }
            counts
        };
        for (drug, paths) in paths_by_drug(&direct_paths) {
            let badge = badge_for(&drug);
            for p in paths {
                let action = p.action.as_deref().unwrap_or("action not filed");
                let mech = p.mechanism.as_deref().unwrap_or("mechanism not filed");
                s.push_str(&format!(
                    "- {drug}{badge} -> {readout} (action on target: {action}, \"{mech}\"): {}\n",
                    effect_word(p.net_effect()),
                ));
            }
            if let Some(&n) = walked_counts.get(drug.as_str()) {
                s.push_str(&format!(
                    "  - {drug} also reaches {readout} by {n} walked {}; see its group below\n",
                    if n == 1 { "route" } else { "routes" },
                ));
            }
        }
        s.push('\n');
    }

    // --- 2. Qualified Safety Warnings summary ---
    if let Some(wmap) = warnings {
        let mut withdrawn_worldwide = 0usize;
        let mut withdrawn_regional = 0usize;
        let mut blackbox_drugs = 0usize;
        for &d in &n_drugs {
            if let Some(ws) = wmap.get(d) {
                if ws.iter().any(DrugWarning::is_worldwide_withdrawal) {
                    withdrawn_worldwide += 1;
                } else if ws.iter().any(DrugWarning::is_withdrawn) {
                    withdrawn_regional += 1;
                }
                if ws.iter().any(DrugWarning::is_black_box) {
                    blackbox_drugs += 1;
                }
            }
        }
        if withdrawn_worldwide > 0 || withdrawn_regional > 0 || blackbox_drugs > 0 {
            s.push_str("## Safety warnings (Open Targets drug_warning)\n\n");
            s.push_str(&format!(
                "Among the {} drugs reaching {readout}, {} carry a worldwide **Withdrawn** notice, \
                 {} carry a regional withdrawal notice, and {} carry an FDA **Black Box Warning** \
                 (flagged inline with geographic scope).\n\n",
                n_drugs.len(),
                withdrawn_worldwide,
                withdrawn_regional,
                blackbox_drugs,
            ));
            let direct_warned: Vec<&str> = n_direct_drugs
                .iter()
                .copied()
                .filter(|d| wmap.contains_key(*d))
                .collect();
            if !direct_warned.is_empty() {
                s.push_str("Direct hits carrying warnings:\n\n");
                for d in direct_warned {
                    if let Some(ws) = wmap.get(d) {
                        let details: Vec<String> =
                            ws.iter().take(3).map(DrugWarning::format_short).collect();
                        let more = if ws.len() > 3 {
                            format!(" (+{} more)", ws.len() - 3)
                        } else {
                            String::new()
                        };
                        s.push_str(&format!("- {d}: {}{more}\n", details.join("; ")));
                    }
                }
                s.push('\n');
            }
        }
    }

    // --- 3. Ranked Shortest-Horizon Candidates (solves 6-hop saturation!) ---
    if !summary.horizon_dominant_down.is_empty() || !summary.horizon_dominant_up.is_empty() {
        s.push_str("## Ranked walked candidates (shortest-horizon dominant)\n\n");
        s.push_str(&format!(
            "Ranked by shortest distance to {readout}, then hop margin to the nearest opposing \
             detour, then weakest-link OmniPath source count. A drug appears here when its \
             shortest route is strictly shorter than any opposing route (or unopposed within \
             {max_hops} hops); the opposing detour distance is always stated explicitly.\n\n"
        ));
        if !summary.horizon_dominant_down.is_empty() {
            s.push_str(&format!("### Top candidates pushing {readout} down\n\n"));
            for r in &summary.horizon_dominant_down {
                s.push_str(&format!("{}\n", format_ranked_line(r)));
            }
            s.push('\n');
        }
        if !summary.horizon_dominant_up.is_empty() {
            s.push_str(&format!("### Top candidates pushing {readout} up\n\n"));
            for r in &summary.horizon_dominant_up {
                s.push_str(&format!("{}\n", format_ranked_line(r)));
            }
            s.push('\n');
        }
    }

    // --- 4. Conflicts view (full inline when small; compact census when large) ---
    let grouped = paths_by_drug(&walked_paths);
    let in_group = |g: NetGroup| -> Vec<&(String, Vec<&DrugPath>)> {
        grouped
            .iter()
            .filter(|(_, ps)| net_group(ps) == g)
            .collect()
    };
    s.push_str("## Conflicts: drugs that argue both ways\n\n");
    let both_ways = in_group(NetGroup::BothWays);
    if both_ways.is_empty() {
        s.push_str(&format!(
            "None in this run: no drug reaches {readout} with both net signs.\n\n"
        ));
    } else if compact_mode {
        s.push_str(&format!(
            "{} walked drugs reach {readout} with both net signs within {max_hops} hops: \
             {} are **immediate ties** (opposing routes at equal shortest distance), and \
             {} have a shorter dominant route with a longer opposing detour (ranked above). \
             Showing the first 30 immediate-tie drugs below; the complete set is in paths.tsv.\n\n",
            both_ways.len(),
            summary.immediate_tie_conflicts_count,
            summary.longer_horizon_conflicts_count,
        ));
        let mut shown = 0usize;
        for (_, paths) in &both_ways {
            let min_pos = paths
                .iter()
                .filter(|p| p.net_effect() == Some(1))
                .map(|p| p.witness_hops())
                .min();
            let min_neg = paths
                .iter()
                .filter(|p| p.net_effect() == Some(-1))
                .map(|p| p.witness_hops())
                .min();
            if min_pos.is_some() && min_pos == min_neg {
                for p in paths.iter().take(2) {
                    s.push_str(&format!("- {}\n", compact_path_line(p)));
                }
                shown += 1;
                if shown >= 30 {
                    break;
                }
            }
        }
        s.push('\n');
    } else {
        s.push_str(&format!(
            "These drugs reach {readout} with both net signs, depending on the \
             route. A drug that argues both ways is a conflict, not a candidate.\n\n"
        ));
        for (_, paths) in &both_ways {
            for p in paths.iter() {
                s.push_str(&format!("- {}\n", compact_path_line(p)));
            }
        }
        s.push('\n');
    }

    if !compact_mode {
        let shared = shared_opposite_genes(&walked_paths, readout);
        if !shared.is_empty() {
            s.push_str("### Shared genes pushed in opposite directions\n\n");
            for (gene, down_drugs, up_drugs) in &shared {
                s.push_str(&format!(
                    "- {gene}: {} pushes {readout} down through {gene}; {} pushes {readout} up through {gene}.\n",
                    down_drugs.join(", "),
                    up_drugs.join(", "),
                ));
            }
            s.push('\n');
        }
    }

    for (group, title) in [
        (NetGroup::Down, format!("## Drugs that push {readout} down")),
        (NetGroup::Up, format!("## Drugs that push {readout} up")),
        (
            NetGroup::NotCalled,
            "## Drugs whose net effect is not called".to_string(),
        ),
    ] {
        let members = in_group(group);
        if members.is_empty() {
            continue;
        }
        s.push_str(&format!("{title}\n\n"));
        let cap = if compact_mode { 50 } else { members.len() };
        if compact_mode && members.len() > cap {
            s.push_str(&format!(
                "Showing first {cap} of {} drugs in this group; see paths.tsv for all.\n\n",
                members.len()
            ));
        }
        for (_, paths) in members.into_iter().take(cap) {
            for p in paths {
                s.push_str(&format!("- {}\n", compact_path_line(p)));
            }
        }
        s.push('\n');
    }

    // --- 5. Per-distance detail (full when small; top 25 per distance when large) ---
    for d in 1..=max_hops {
        let mut entries: BTreeMap<(&str, &str), Vec<&DrugPath>> = BTreeMap::new();
        for p in drug_paths.iter().filter(|p| p.target_distance == d) {
            entries
                .entry((p.drug.as_str(), p.target.as_str()))
                .or_default()
                .push(p);
        }
        if entries.is_empty() {
            continue;
        }
        let total_pairs = entries.len();
        s.push_str(&format!("## Drugs whose target is at distance {d}\n\n"));
        let mut keyed: Vec<(usize, &str, &str, Vec<&DrugPath>)> = entries
            .into_iter()
            .map(|((drug, target), paths)| {
                let nets: BTreeSet<Option<i8>> = paths.iter().map(|p| p.net_effect()).collect();
                let rank = if nets.len() == 1 {
                    if nets.contains(&None) {
                        1
                    } else {
                        0
                    }
                } else {
                    2
                };
                (rank, drug, target, paths)
            })
            .collect();
        keyed.sort_by(|a, b| (a.0, a.1, a.2).cmp(&(b.0, b.1, b.2)));
        let cap = if compact_mode { 25 } else { keyed.len() };
        if compact_mode && total_pairs > cap {
            s.push_str(&format!(
                "Showing top {cap} of {total_pairs} drug–target pairs at distance {d}; \
                 all {total_pairs} are in paths.tsv.\n\n"
            ));
        }
        for (_, drug, target, paths) in keyed.into_iter().take(cap) {
            // Merge distinct actions/mechanisms cleanly (handles dual-action drugs like Dilevalol).
            let distinct_actions: Vec<&str> = paths
                .iter()
                .filter_map(|p| p.action.as_deref())
                .collect::<BTreeSet<_>>()
                .into_iter()
                .collect();
            let distinct_mechs: Vec<&str> = paths
                .iter()
                .filter_map(|p| p.mechanism.as_deref())
                .collect::<BTreeSet<_>>()
                .into_iter()
                .collect();
            let action = if distinct_actions.is_empty() {
                "action not filed".to_string()
            } else {
                distinct_actions.join(" / ")
            };
            let mech = if distinct_mechs.is_empty() {
                "mechanism not filed".to_string()
            } else {
                distinct_mechs.join("; ")
            };
            let badge = badge_for(drug);
            s.push_str(&format!(
                "- {drug}{badge} -> {target} (action on target: {action}, \"{mech}\")\n"
            ));
            for p in paths {
                s.push_str(&format!(
                    "  - path: {drug} -> {} (path sign {}, {})\n",
                    format_witness(target, &p.witness),
                    sign_arrow(p.path_sign),
                    effect_word(p.net_effect()),
                ));
                if tissue.is_some() {
                    let complete = tissue_cache
                        .get(&p.genes())
                        .map(Vec::as_slice)
                        .unwrap_or(&[]);
                    if complete.is_empty() {
                        s.push_str("    - tissue-complete in: no tissue in the sidecar\n");
                    } else if complete.len() <= 10 || !compact_mode {
                        s.push_str(&format!(
                            "    - tissue-complete in: {}\n",
                            complete.join(", ")
                        ));
                    } else {
                        s.push_str(&format!(
                            "    - tissue-complete in: {} (+{} more tissues)\n",
                            complete[..8].join(", "),
                            complete.len() - 8
                        ));
                    }
                }
            }
        }
        s.push('\n');
    }

    // --- 6. Tissue-completeness grouping (full inline when small; summary table when large) ---
    if tissue.is_some() {
        s.push_str("## Drug paths grouped by tissue\n\n");
        s.push_str(
            "A drug path appears under each tissue where every gene on the \
             path is expressed (the route is tissue-complete there).\n\n",
        );
        let mut by_tissue: BTreeMap<&str, Vec<&DrugPath>> = BTreeMap::new();
        for p in drug_paths {
            if let Some(complete) = tissue_cache.get(&p.genes()) {
                for name in complete {
                    by_tissue.entry(name.as_str()).or_default().push(p);
                }
            }
        }
        if by_tissue.is_empty() {
            s.push_str("No drug path is complete in any tissue in the sidecar.\n\n");
        } else if compact_mode {
            s.push_str(
                "Summary across all tissues (run `brakecheck-cli influence --tissue <NAME>` \
                 for a tissue-specific pre-image and complete list):\n\n",
            );
            s.push_str(
                "| Tissue | Complete drug paths | Distinct drugs | Shortest-distance examples |\n",
            );
            s.push_str("|---|---:|---:|---|\n");
            for (name, mut complete_here) in by_tissue {
                complete_here.sort_by(|a, b| {
                    (a.target_distance, a.drug.as_str(), a.target.as_str()).cmp(&(
                        b.target_distance,
                        b.drug.as_str(),
                        b.target.as_str(),
                    ))
                });
                let distinct_drugs: BTreeSet<&str> =
                    complete_here.iter().map(|p| p.drug.as_str()).collect();
                let mut ex_drugs: Vec<&str> = Vec::new();
                for p in &complete_here {
                    if !ex_drugs.contains(&p.drug.as_str()) {
                        ex_drugs.push(p.drug.as_str());
                        if ex_drugs.len() >= 5 {
                            break;
                        }
                    }
                }
                s.push_str(&format!(
                    "| {name} | {} | {} | {} |\n",
                    complete_here.len(),
                    distinct_drugs.len(),
                    ex_drugs.join(", "),
                ));
            }
            s.push('\n');
        } else {
            for (name, complete_here) in by_tissue {
                s.push_str(&format!("### {name}\n\n"));
                for p in complete_here {
                    s.push_str(&format!(
                        "- {} ({})\n",
                        compact_path_line(p),
                        effect_word(p.net_effect())
                    ));
                }
                s.push('\n');
            }
        }
    }

    s.push_str(&footer());
    s
}

/// The pre-image as TSV: one row per gene.
pub fn paths_genes_tsv(pre: &Preimage) -> String {
    let chain = |inf: &Influence, sign: i8| -> String {
        match inf.witnesses.get(&sign) {
            Some(w) => {
                let mut genes = vec![inf.gene.clone()];
                genes.extend(w.iter().map(|(g, _, _)| g.clone()));
                genes.join(">")
            }
            None => String::new(),
        }
    };
    let mut s = String::from("gene\tdistance\tsign_class\twitness_plus\twitness_minus\n");
    for g in pre.genes.values() {
        s.push_str(&format!(
            "{}\t{}\t{}\t{}\t{}\n",
            tsv_cell(&g.gene),
            g.distance,
            g.sign_class(),
            tsv_cell(&chain(g, 1)),
            tsv_cell(&chain(g, -1)),
        ));
    }
    s
}

fn tsv_cell(text: &str) -> String {
    text.replace(['\t', '\r', '\n'], " ")
}

/// The drug paths as TSV: one row per drug path (always complete & unfiltered).
pub fn paths_tsv(drug_paths: &[DrugPath]) -> String {
    let mut rows: Vec<&DrugPath> = drug_paths.iter().collect();
    rows.sort_by(|a, b| {
        (
            a.target_distance,
            a.witness_hops(),
            a.drug.as_str(),
            a.target.as_str(),
            a.path_sign,
            a.action.as_deref().unwrap_or(""),
        )
            .cmp(&(
                b.target_distance,
                b.witness_hops(),
                b.drug.as_str(),
                b.target.as_str(),
                b.path_sign,
                b.action.as_deref().unwrap_or(""),
            ))
    });
    let mut s = String::from(
        "drug\ttarget\taction\tmechanism\ttarget_distance\tpath_sign\tnet_effect\tpath_genes\thop_signs\n",
    );
    for p in rows {
        let net = match p.net_effect() {
            Some(n) => sign_arrow(n).to_string(),
            None => "unknown".to_string(),
        };
        let hop_signs: Vec<String> = p
            .witness
            .iter()
            .map(|(_, sign, _)| sign_arrow(*sign).to_string())
            .collect();
        s.push_str(&format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
            tsv_cell(&p.drug),
            tsv_cell(&p.target),
            tsv_cell(p.action.as_deref().unwrap_or("")),
            tsv_cell(p.mechanism.as_deref().unwrap_or("")),
            p.target_distance,
            sign_arrow(p.path_sign),
            net,
            tsv_cell(&p.genes().join(">")),
            hop_signs.join(","),
        ));
    }
    s
}

/// Select the top `MAX_SUBGRAPH_DRUGS` drugs (all direct hits first, then
/// shortest-distance walked drugs) so the SVG stays readable.
fn select_subgraph_drug_paths(drug_paths: &[DrugPath]) -> (Vec<&DrugPath>, usize, usize) {
    let all_drugs: BTreeSet<&str> = drug_paths.iter().map(|p| p.drug.as_str()).collect();
    let total_drugs = all_drugs.len();
    if total_drugs <= MAX_SUBGRAPH_DRUGS {
        return (drug_paths.iter().collect(), total_drugs, total_drugs);
    }

    // Rank drugs by shortest witness distance, then name.
    let mut best_dist: BTreeMap<&str, usize> = BTreeMap::new();
    for p in drug_paths {
        let d = p.witness_hops();
        let entry = best_dist.entry(p.drug.as_str()).or_insert(usize::MAX);
        if d < *entry {
            *entry = d;
        }
    }
    let mut ordered: Vec<(&str, usize)> = best_dist.into_iter().collect();
    ordered.sort_by(|a, b| a.1.cmp(&b.1).then(a.0.cmp(b.0)));
    let keep: BTreeSet<&str> = ordered
        .into_iter()
        .take(MAX_SUBGRAPH_DRUGS)
        .map(|(d, _)| d)
        .collect();
    let kept_count = keep.len();
    let filtered: Vec<&DrugPath> = drug_paths
        .iter()
        .filter(|p| keep.contains(p.drug.as_str()))
        .collect();
    (filtered, kept_count, total_drugs)
}

struct Subgraph {
    layers: BTreeMap<String, usize>,
    kinds: BTreeMap<String, &'static str>, // "drug" | "gene" | "readout"
    edges: Vec<(String, String, i8, bool, String)>,
    shown_drugs: usize,
    total_drugs: usize,
}

fn build_subgraph(pre: &Preimage, drug_paths: &[DrugPath]) -> Subgraph {
    let (selected, shown_drugs, total_drugs) = select_subgraph_drug_paths(drug_paths);
    let mut layers: BTreeMap<String, usize> = BTreeMap::new();
    let mut kinds: BTreeMap<String, &'static str> = BTreeMap::new();
    layers.insert(pre.readout.clone(), 0);
    kinds.insert(pre.readout.clone(), "readout");

    let mut drug_layer: BTreeMap<String, usize> = BTreeMap::new();
    let mut edge_set: BTreeSet<(String, String, i8, bool, String)> = BTreeSet::new();
    for p in selected {
        for g in p.genes() {
            if let Some(inf) = pre.genes.get(&g) {
                layers.insert(g.clone(), inf.distance);
                kinds.insert(g.clone(), "gene");
            }
        }
        let entry = drug_layer.entry(p.drug.clone()).or_insert(0);
        *entry = (*entry).max(p.target_distance + 1);
        edge_set.insert((
            p.drug.clone(),
            p.target.clone(),
            p.action_sign,
            true,
            p.action.clone().unwrap_or_default(),
        ));
        let genes = p.genes();
        for (i, (_, sign, _)) in p.witness.iter().enumerate() {
            edge_set.insert((
                genes[i].clone(),
                genes[i + 1].clone(),
                *sign,
                false,
                String::new(),
            ));
        }
    }
    for (drug, layer) in drug_layer {
        layers.insert(drug.clone(), layer);
        kinds.insert(drug, "drug");
    }
    Subgraph {
        layers,
        kinds,
        edges: edge_set.into_iter().collect(),
        shown_drugs,
        total_drugs,
    }
}

fn dot_escape(text: &str) -> String {
    text.replace('\\', "\\\\").replace('"', "\\\"")
}

/// The drug-path subgraph as Graphviz DOT.
/// Arrowheads: `normal` = activates (`+1`), `tee` = inhibits (`-1`), `odot` = unknown/non-directional (`0`).
pub fn subgraph_drugs_dot(pre: &Preimage, drug_paths: &[DrugPath]) -> String {
    let sub = build_subgraph(pre, drug_paths);
    let mut s = String::new();
    s.push_str(&format!(
        "// BrakeCheck drug-path subgraph for readout {} ({} of {} drugs drawn; full table in paths.tsv).\n",
        pre.readout, sub.shown_drugs, sub.total_drugs
    ));
    s.push_str("digraph brakecheck_drug_paths {\n  rankdir=\"LR\";\n");
    for (node, kind) in &sub.kinds {
        let shape = match *kind {
            "drug" => "box",
            "readout" => "doublecircle",
            _ => "ellipse",
        };
        s.push_str(&format!("  \"{}\" [shape={shape}];\n", dot_escape(node)));
    }
    for (from, to, sign, is_drug, label) in &sub.edges {
        let (arrow, color) = if *sign < 0 {
            ("tee", "")
        } else if *sign > 0 {
            ("normal", "")
        } else {
            ("odot", ", color=\"#888888\"")
        };
        let style = if *is_drug { ", style=dashed" } else { "" };
        let label = if label.is_empty() {
            String::new()
        } else {
            format!(", label=\"{}\"", dot_escape(label))
        };
        s.push_str(&format!(
            "  \"{}\" -> \"{}\" [arrowhead={arrow}{style}{color}{label}];\n",
            dot_escape(from),
            dot_escape(to),
        ));
    }
    s.push_str("}\n");
    s
}

fn xml_escape(text: &str) -> String {
    text.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
}

/// The drug-path subgraph as self-contained inline-SVG HTML.
/// Distinguishes activates (`arrow`), inhibits (`blunt`), and unknown/non-directional
/// drug actions (`dot` hollow circle in gray).
pub fn subgraph_drugs_html(pre: &Preimage, drug_paths: &[DrugPath]) -> String {
    let sub = build_subgraph(pre, drug_paths);
    let max_layer = sub.layers.values().copied().max().unwrap_or(0);

    let mut by_layer: BTreeMap<usize, Vec<String>> = BTreeMap::new();
    for (node, layer) in &sub.layers {
        by_layer.entry(*layer).or_default().push(node.clone());
    }
    for names in by_layer.values_mut() {
        names.sort();
    }
    let max_rows = by_layer.values().map(|v| v.len()).max().unwrap_or(1);

    let (node_w, node_h) = (128.0f64, 32.0f64);
    let (col_w, row_h) = (196.0f64, 52.0f64);
    let (margin_x, top) = (24.0f64, 96.0f64);
    let width = (margin_x * 2.0 + max_layer as f64 * col_w + node_w).max(680.0);
    let height = top + max_rows as f64 * row_h + 64.0;

    let mut centers: BTreeMap<String, (f64, f64)> = BTreeMap::new();
    for (layer, names) in &by_layer {
        let x = margin_x + (max_layer - layer) as f64 * col_w + node_w / 2.0;
        for (i, name) in names.iter().enumerate() {
            let y = top + i as f64 * row_h + node_h / 2.0;
            centers.insert(name.clone(), (x, y));
        }
    }

    let mut svg = String::new();
    svg.push_str(&format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{width:.0}\" height=\"{height:.0}\" viewBox=\"0 0 {width:.0} {height:.0}\" font-family=\"sans-serif\">\n"
    ));
    svg.push_str("<defs>\n");
    svg.push_str("<marker id=\"arrow\" viewBox=\"0 0 10 10\" refX=\"9\" refY=\"5\" markerWidth=\"7\" markerHeight=\"7\" orient=\"auto-start-reverse\"><path d=\"M0,0 L10,5 L0,10 z\" fill=\"#333\"/></marker>\n");
    svg.push_str("<marker id=\"blunt\" viewBox=\"0 0 10 10\" refX=\"1\" refY=\"5\" markerWidth=\"7\" markerHeight=\"7\" orient=\"auto\"><path d=\"M1,0 L1,10\" stroke=\"#333\" stroke-width=\"2.5\"/></marker>\n");
    svg.push_str("<marker id=\"dot\" viewBox=\"0 0 10 10\" refX=\"5\" refY=\"5\" markerWidth=\"7\" markerHeight=\"7\" orient=\"auto\"><circle cx=\"5\" cy=\"5\" r=\"3.2\" fill=\"#fff\" stroke=\"#777\" stroke-width=\"1.8\"/></marker>\n");
    svg.push_str("</defs>\n");
    svg.push_str(&format!(
        "<text x=\"{margin_x}\" y=\"30\" font-size=\"18\" font-weight=\"bold\">BrakeCheck drug-path subgraph: who can reach {}</text>\n",
        xml_escape(&pre.readout)
    ));
    let subtitle = if sub.shown_drugs < sub.total_drugs {
        format!(
            "Showing top {} of {} drugs (shortest distance first); complete unfiltered set in paths.tsv and report.md ({} genes).",
            sub.shown_drugs,
            sub.total_drugs,
            pre.genes.len(),
        )
    } else {
        format!(
            "Only the drug paths are drawn ({} drugs). The complete pre-image ({} genes) is in report.md.",
            sub.total_drugs,
            pre.genes.len(),
        )
    };
    svg.push_str(&format!(
        "<text x=\"{margin_x}\" y=\"52\" font-size=\"12\" fill=\"#555\">{}</text>\n",
        xml_escape(&subtitle)
    ));
    for layer in 0..=max_layer {
        let x = margin_x + (max_layer - layer) as f64 * col_w + node_w / 2.0;
        let label = if layer == 0 {
            "readout".to_string()
        } else {
            format!("distance {layer}")
        };
        svg.push_str(&format!(
            "<text x=\"{x:.0}\" y=\"76\" font-size=\"11\" fill=\"#777\" text-anchor=\"middle\">{label}</text>\n"
        ));
    }
    for (from, to, sign, is_drug, _) in &sub.edges {
        let (x1, y1) = centers[from];
        let (x2, y2) = centers[to];
        let (marker, stroke) = if *sign < 0 {
            ("blunt", "#333")
        } else if *sign > 0 {
            ("arrow", "#333")
        } else {
            ("dot", "#777")
        };
        let dash = if *is_drug {
            " stroke-dasharray=\"5,4\""
        } else {
            ""
        };
        if x1 < x2 {
            svg.push_str(&format!(
                "<line x1=\"{:.0}\" y1=\"{y1:.0}\" x2=\"{:.0}\" y2=\"{y2:.0}\" stroke=\"{stroke}\" stroke-width=\"1.4\"{dash} marker-end=\"url(#{marker})\"/>\n",
                x1 + node_w / 2.0,
                x2 - node_w / 2.0,
            ));
        } else {
            let sx = x1;
            let sy = if y2 >= y1 {
                y1 + node_h / 2.0
            } else {
                y1 - node_h / 2.0
            };
            let ex = x2;
            let ey = if y2 >= y1 {
                y2 - node_h / 2.0
            } else {
                y2 + node_h / 2.0
            };
            let cx = (sx + ex) / 2.0 + 36.0;
            let cy = (sy + ey) / 2.0;
            svg.push_str(&format!(
                "<path d=\"M{sx:.0},{sy:.0} Q{cx:.0},{cy:.0} {ex:.0},{ey:.0}\" fill=\"none\" stroke=\"{stroke}\" stroke-width=\"1.4\"{dash} marker-end=\"url(#{marker})\"/>\n"
            ));
        }
    }
    for (node, kind) in &sub.kinds {
        let (x, y) = centers[node];
        let fill = match *kind {
            "drug" => "#fde68a",
            "readout" => "#bbf7d0",
            _ => "#e0e7ff",
        };
        svg.push_str(&format!(
            "<rect x=\"{:.0}\" y=\"{:.0}\" width=\"{node_w:.0}\" height=\"{node_h:.0}\" rx=\"6\" fill=\"{fill}\" stroke=\"#333\"/>\n",
            x - node_w / 2.0,
            y - node_h / 2.0,
        ));
        svg.push_str(&format!(
            "<text x=\"{x:.0}\" y=\"{:.0}\" font-size=\"12\" text-anchor=\"middle\" dominant-baseline=\"central\">{}</text>\n",
            y + 1.0,
            xml_escape(node),
        ));
    }
    let ly = top + max_rows as f64 * row_h + 28.0;
    svg.push_str(&format!(
        "<line x1=\"{margin_x}\" y1=\"{ly:.0}\" x2=\"{:.0}\" y2=\"{ly:.0}\" stroke=\"#333\" stroke-width=\"1.4\" marker-end=\"url(#arrow)\"/><text x=\"{:.0}\" y=\"{:.0}\" font-size=\"12\">activates</text>\n",
        margin_x + 44.0, margin_x + 52.0, ly + 4.0,
    ));
    svg.push_str(&format!(
        "<line x1=\"{:.0}\" y1=\"{ly:.0}\" x2=\"{:.0}\" y2=\"{ly:.0}\" stroke=\"#333\" stroke-width=\"1.4\" marker-end=\"url(#blunt)\"/><text x=\"{:.0}\" y=\"{:.0}\" font-size=\"12\">inhibits</text>\n",
        margin_x + 130.0, margin_x + 174.0, margin_x + 182.0, ly + 4.0,
    ));
    svg.push_str(&format!(
        "<line x1=\"{:.0}\" y1=\"{ly:.0}\" x2=\"{:.0}\" y2=\"{ly:.0}\" stroke=\"#777\" stroke-width=\"1.4\" stroke-dasharray=\"5,4\" marker-end=\"url(#dot)\"/><text x=\"{:.0}\" y=\"{:.0}\" font-size=\"12\">unknown direction</text>\n",
        margin_x + 250.0, margin_x + 294.0, margin_x + 302.0, ly + 4.0,
    ));
    svg.push_str(&format!(
        "<line x1=\"{:.0}\" y1=\"{ly:.0}\" x2=\"{:.0}\" y2=\"{ly:.0}\" stroke=\"#333\" stroke-width=\"1.4\" stroke-dasharray=\"5,4\" marker-end=\"url(#arrow)\"/><text x=\"{:.0}\" y=\"{:.0}\" font-size=\"12\">drug action</text>\n",
        margin_x + 430.0, margin_x + 474.0, margin_x + 482.0, ly + 4.0,
    ));
    svg.push_str("</svg>\n");

    format!(
        "<!DOCTYPE html>\n<html lang=\"en\">\n<head><meta charset=\"utf-8\">\n<title>BrakeCheck drug-path subgraph for {}</title></head>\n<body>\n{}\n</body>\n</html>\n",
        xml_escape(&pre.readout),
        svg,
    )
}

/// The gene layer as one self-contained inline-SVG HTML file.
pub fn subgraph_paths_html(pre: &Preimage) -> String {
    let mut edge_set: BTreeSet<(String, String, i8)> = BTreeSet::new();
    for g in pre.genes.values() {
        for w in g.witnesses.values() {
            let mut chain = vec![g.gene.clone()];
            chain.extend(w.iter().map(|(n, _, _)| n.clone()));
            for (i, (_, sign, _)) in w.iter().enumerate() {
                edge_set.insert((chain[i].clone(), chain[i + 1].clone(), *sign));
            }
        }
    }

    let max_distance = pre.genes.values().map(|g| g.distance).max().unwrap_or(0);
    let mut by_distance: BTreeMap<usize, Vec<String>> = BTreeMap::new();
    for g in pre.genes.values() {
        by_distance
            .entry(g.distance)
            .or_default()
            .push(g.gene.clone());
    }
    for names in by_distance.values_mut() {
        names.sort();
    }

    let (node_w, node_h) = (96.0f64, 20.0f64);
    let (pitch_x, pitch_y) = (104.0f64, 28.0f64);
    let (margin_x, top) = (24.0f64, 92.0f64);
    let cols_for = |n: usize| if n <= 24 { n.max(1) } else { 24 };
    let max_cols = by_distance
        .values()
        .map(|v| cols_for(v.len()))
        .max()
        .unwrap_or(1);
    let width = margin_x * 2.0 + max_cols as f64 * pitch_x;

    let mut centers: BTreeMap<String, (f64, f64)> = BTreeMap::new();
    let mut band_tops: Vec<(String, f64, usize)> = Vec::new();
    let mut y = top;
    {
        let label = format!("readout: {}", pre.readout);
        band_tops.push((label, y, 1));
        centers.insert(
            pre.readout.clone(),
            (margin_x + node_w / 2.0, y + 20.0 + node_h / 2.0),
        );
        y += 20.0 + pitch_y + 10.0;
    }
    for d in 1..=max_distance {
        let names = by_distance.get(&d).cloned().unwrap_or_default();
        if names.is_empty() {
            continue;
        }
        let cols = cols_for(names.len());
        band_tops.push((
            format!("distance {d}: {} genes", names.len()),
            y,
            names.len(),
        ));
        let grid_y = y + 20.0;
        for (i, name) in names.iter().enumerate() {
            let cx = margin_x + (i % cols) as f64 * pitch_x + node_w / 2.0;
            let cy = grid_y + (i / cols) as f64 * pitch_y + node_h / 2.0;
            centers.insert(name.clone(), (cx, cy));
        }
        let rows = names.len().div_ceil(cols).max(1);
        y = grid_y + rows as f64 * pitch_y + 10.0;
    }
    let height = y + 44.0;

    let mut svg = String::new();
    svg.push_str(&format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{width:.0}\" height=\"{height:.0}\" viewBox=\"0 0 {width:.0} {height:.0}\" font-family=\"sans-serif\">\n"
    ));
    svg.push_str(&format!(
        "<text x=\"{margin_x}\" y=\"30\" font-size=\"18\" font-weight=\"bold\">BrakeCheck pre-image picture: every gene that can reach {}</text>\n",
        xml_escape(&pre.readout)
    ));
    svg.push_str(&format!(
        "<text x=\"{margin_x}\" y=\"52\" font-size=\"12\" fill=\"#555\">All {} pre-image genes plus the readout are drawn ({} nodes); nothing is trimmed. Edges are the shortest simple-path witnesses. The complete table is in report.md and paths_genes.tsv.</text>\n",
        pre.genes.len(),
        pre.genes.len() + 1,
    ));
    svg.push_str(&format!(
        "<line x1=\"{margin_x}\" y1=\"68\" x2=\"{:.0}\" y2=\"68\" stroke=\"#64748b\" stroke-width=\"1.6\"/><text x=\"{:.0}\" y=\"72\" font-size=\"12\">activates</text>\n",
        margin_x + 44.0, margin_x + 52.0,
    ));
    svg.push_str(&format!(
        "<line x1=\"{:.0}\" y1=\"68\" x2=\"{:.0}\" y2=\"68\" stroke=\"#dc2626\" stroke-width=\"1.6\" stroke-dasharray=\"4,3\"/><text x=\"{:.0}\" y=\"72\" font-size=\"12\">inhibits</text>\n",
        margin_x + 140.0, margin_x + 184.0, margin_x + 192.0,
    ));
    for (label, band_y, _) in &band_tops {
        svg.push_str(&format!(
            "<text x=\"{margin_x}\" y=\"{:.0}\" font-size=\"12\" font-weight=\"bold\" fill=\"#444\">{}</text>\n",
            band_y + 14.0,
            xml_escape(label),
        ));
    }
    for (from, to, sign) in &edge_set {
        let (x1, y1) = centers[from];
        let (x2, y2) = centers[to];
        let (stroke, dash) = if *sign < 0 {
            ("#dc2626", " stroke-dasharray=\"4,3\"")
        } else {
            ("#64748b", "")
        };
        svg.push_str(&format!(
            "<line x1=\"{x1:.0}\" y1=\"{y1:.0}\" x2=\"{x2:.0}\" y2=\"{y2:.0}\" stroke=\"{stroke}\" stroke-width=\"1\" opacity=\"0.55\"{dash}/>\n"
        ));
    }
    for (name, (x, y)) in &centers {
        let is_readout = *name == pre.readout;
        let fill = if is_readout { "#bbf7d0" } else { "#e0e7ff" };
        svg.push_str(&format!(
            "<rect x=\"{:.0}\" y=\"{:.0}\" width=\"{node_w:.0}\" height=\"{node_h:.0}\" rx=\"4\" fill=\"{fill}\" stroke=\"#666\" stroke-width=\"0.6\"/>\n",
            x - node_w / 2.0,
            y - node_h / 2.0,
        ));
        svg.push_str(&format!(
            "<text x=\"{x:.0}\" y=\"{:.0}\" font-size=\"9\" text-anchor=\"middle\" dominant-baseline=\"central\">{}</text>\n",
            y + 1.0,
            xml_escape(name),
        ));
    }
    svg.push_str("</svg>\n");

    format!(
        "<!DOCTYPE html>\n<html lang=\"en\">\n<head><meta charset=\"utf-8\">\n<title>BrakeCheck pre-image picture for {}</title></head>\n<body>\n{}\n</body>\n</html>\n",
        xml_escape(&pre.readout),
        svg,
    )
}

fn hop_verb(sign: i8) -> &'static str {
    if sign < 0 {
        "switches off"
    } else {
        "switches on"
    }
}

fn describe_chain(start: &str, witness: &Witness) -> String {
    let mut clauses: Vec<String> = Vec::new();
    let mut from = start.to_string();
    for (gene, sign, _) in witness {
        clauses.push(format!("{from} {} {gene}", hop_verb(*sign)));
        from = gene.clone();
    }
    match clauses.len() {
        0 => String::new(),
        1 => clauses.pop().unwrap(),
        _ => {
            let last = clauses.pop().unwrap();
            format!("{}, and {last}", clauses.join(", "))
        }
    }
}

fn tissue_sentence(tissue: &TissueMap, genes: &[String]) -> String {
    let complete = tissue.complete_tissues(genes);
    if complete.is_empty() {
        return "No single tissue expresses every gene on this route.".to_string();
    }
    if complete.len() <= 6 {
        return format!(
            "Every gene on this route is expressed in {}.",
            complete.join(", ")
        );
    }
    format!(
        "Every gene on this route is expressed in {}, and {} other tissues.",
        complete[..6].join(", "),
        complete.len() - 6
    )
}

/// Plain-language summary: top routes truly sorted shortest-witness-first
/// (then drug name) and deduplicated so no drug–target–sign repeats.
pub fn summary_text(
    pre: &Preimage,
    drug_paths: Option<&[DrugPath]>,
    tissue: Option<&TissueMap>,
) -> String {
    let readout = &pre.readout;
    let mut s = format!("Routes into {readout} from the published wiring, shortest first.\n\n");
    match drug_paths {
        Some(paths) => {
            let mut ranked: Vec<&DrugPath> = paths.iter().collect();
            ranked.sort_by(|a, b| {
                (
                    a.witness_hops(),
                    a.target_distance,
                    a.drug.as_str(),
                    a.target.as_str(),
                    a.path_sign,
                )
                    .cmp(&(
                        b.witness_hops(),
                        b.target_distance,
                        b.drug.as_str(),
                        b.target.as_str(),
                        b.path_sign,
                    ))
            });
            let mut emitted: BTreeSet<(&str, &str, i8, i8)> = BTreeSet::new();
            let mut count = 0usize;
            for p in ranked {
                if !emitted.insert((
                    p.drug.as_str(),
                    p.target.as_str(),
                    p.action_sign,
                    p.path_sign,
                )) {
                    continue;
                }
                let verb = match p.action_sign {
                    -1 => "blocks",
                    1 => "switches on",
                    _ => "acts on",
                };
                if p.target_distance == 0 {
                    s.push_str(&format!(
                        "In the published wiring, {} {verb} {} itself. ",
                        p.drug, p.target
                    ));
                    match p.net_effect() {
                        Some(1) => s.push_str(&format!(
                            "So {} points {readout} up directly, with no gene in between.",
                            p.drug
                        )),
                        Some(-1) => s.push_str(&format!(
                            "So {} points {readout} down directly, with no gene in between.",
                            p.drug
                        )),
                        _ => s.push_str(&format!(
                            "The action filed for {} names no direction, so this route's net effect is not called.",
                            p.drug
                        )),
                    }
                } else {
                    s.push_str(&format!(
                        "In the published wiring, {} {verb} {}. {}. ",
                        p.drug,
                        p.target,
                        describe_chain(&p.target, &p.witness)
                    ));
                    match p.net_effect() {
                        Some(1) => s.push_str(&format!(
                            "So along this route, {} points {readout} up.",
                            p.drug
                        )),
                        Some(-1) => s.push_str(&format!(
                            "So along this route, {} points {readout} down.",
                            p.drug
                        )),
                        _ => s.push_str(&format!(
                            "The action filed for {} names no direction, so this route's net effect is not called.",
                            p.drug
                        )),
                    }
                }
                if let Some(t) = tissue {
                    s.push_str(&format!(" {}", tissue_sentence(t, &p.genes())));
                }
                s.push_str("\n\n");
                count += 1;
                if count >= 5 {
                    break;
                }
            }
        }
        None => {
            let mut genes: Vec<&Influence> = pre.genes.values().collect();
            genes.sort_by(|a, b| (a.distance, a.gene.as_str()).cmp(&(b.distance, b.gene.as_str())));
            for g in genes.iter().take(5) {
                for witness in g.witnesses.values() {
                    s.push_str(&format!(
                        "In the published wiring, {}.\n\n",
                        describe_chain(&g.gene, witness)
                    ));
                }
            }
        }
    }
    s.push_str(&footer());
    s
}

/// Portable POSIX shell script (`reproduce.sh`) that works on both Linux
/// (`sha256sum`) and macOS (`shasum -a 256`), verifies pinned data hashes
/// BEFORE rebuilding into an isolated `./store-repro` (never wiping the
/// user's `store/` or recorded claims!), and compares SHA-256 hashes of
/// deterministic data artifacts against `manifest.json`.
pub fn reproduce_script(pre: &Preimage, max_hops: usize, prov: &Provenance) -> String {
    let readout = &pre.readout;
    let tissue_filter = match &prov.tissue {
        TissueStamp::Present { filter, .. } => filter.as_deref(),
        TissueStamp::Absent => None,
    };
    let mechanisms_pin: Option<(&str, &str)> = match &prov.drug_source {
        Some(DrugSource::MechanismsFile { sha256 }) => {
            Some(("data/opentargets_drug_mechanisms.json", sha256.as_str()))
        }
        Some(DrugSource::FullMechanismsFile { sha256 }) => {
            Some(("data/opentargets_mechanisms_full.json", sha256.as_str()))
        }
        _ => None,
    };

    let mut s = String::new();
    s.push_str("#!/bin/sh\n");
    s.push_str(&format!(
        "# Reproduce this BrakeCheck influence run: who can reach {readout}?\n"
    ));
    s.push_str(&format!(
        "# Run folder generated {} (UTC) by {}.\n",
        prov.generated_stamp, prov.tool
    ));
    s.push_str(
        "#\n\
         # Run from the root of a brakecheck checkout with filed data in place.\n\
         # Builds an isolated store at ./store-repro so your ./store (and any\n\
         # recorded Claim nodes) is never overwritten.\n\
         set -e\n\n\
         sha256_file() {\n\
         \x20   if command -v sha256sum >/dev/null 2>&1; then\n\
         \x20       sha256sum \"$1\" | cut -d' ' -f1\n\
         \x20   else\n\
         \x20       shasum -a 256 \"$1\" | cut -d' ' -f1\n\
         \x20   fi\n\
         }\n\n",
    );

    s.push_str(
        "# --- Pins: the tool and data versions this run used ---\n\
         # OmniPath is a living web service with no immutable release for\n\
         # this query, so the content hash below is the real lock: step 1\n\
         # verifies the inputs BEFORE rebuilding or analyzing.\n",
    );
    s.push_str(&format!("TOOL_VERSION=\"{}\"\n", prov.tool_version));
    match &prov.git_commit {
        Some(commit) => s.push_str(&format!("TOOL_COMMIT=\"{commit}\"\n")),
        None => s.push_str(
            "# TOOL_COMMIT: not recorded (the tool was built outside a git\n\
             # checkout, so no commit could be captured; manifest.json agrees).\n",
        ),
    }
    s.push_str(&format!("EDGES_SHA256=\"{}\"\n", prov.edges_sha256));
    match &prov.drug_source {
        Some(DrugSource::Release(release)) => {
            s.push_str(&format!("OT_RELEASE=\"{release}\"\n"));
        }
        Some(DrugSource::MechanismsFile { sha256 })
        | Some(DrugSource::FullMechanismsFile { sha256 }) => {
            s.push_str(&format!("MECHANISMS_SHA256=\"{sha256}\"\n"));
        }
        None => {}
    }
    s.push('\n');

    // Step 1: Verify inputs BEFORE touching anything!
    s.push_str("# 1. Verify source data hashes BEFORE rebuilding or analyzing.\n");
    s.push_str(
        "edges_actual=$(sha256_file data/edges.json)\n\
         if [ \"$edges_actual\" != \"$EDGES_SHA256\" ]; then\n\
         \x20   echo \"SOURCE DATA HAS MOVED: data/edges.json hashes to $edges_actual, not the pinned $EDGES_SHA256. The source data has moved since the original run and the reproduction will differ. Stopping before the analysis.\" >&2\n\
         \x20   exit 1\n\
         fi\n",
    );
    if let Some((mech_path, _)) = mechanisms_pin {
        s.push_str(&format!(
            "mechanisms_actual=$(sha256_file {mech_path})\n\
             if [ \"$mechanisms_actual\" != \"$MECHANISMS_SHA256\" ]; then\n\
             \x20   echo \"SOURCE DATA HAS MOVED: {mech_path} hashes to $mechanisms_actual, not the pinned $MECHANISMS_SHA256. The source data has moved since the original run and the reproduction will differ. Stopping before the analysis.\" >&2\n\
             \x20   exit 1\n\
             fi\n"
        ));
    }
    s.push('\n');

    // Step 2: Install exact locked binary.
    s.push_str(
        "# 2. Install the locked CLI binary (verify version matches TOOL_VERSION).\n\
         cargo install --locked --path crates/brakecheck-cli\n\n",
    );

    // Step 3: Build isolated store matching the exact drug layer that ran.
    match prov.drug_layer {
        Some((drugs, diseases)) => {
            let load_cmd = match &prov.drug_source {
                Some(DrugSource::FullMechanismsFile { .. }) => {
                    "brakecheck-cli --store ./store-repro load --mechanisms data/opentargets_mechanisms_full.json --diseases data/opentargets_diseases_full.json"
                }
                Some(DrugSource::MechanismsFile { .. }) => {
                    "brakecheck-cli --store ./store-repro load --mechanisms data/opentargets_drug_mechanisms.json --diseases data/opentargets_diseases.json"
                }
                _ => "brakecheck-cli --store ./store-repro load",
            };
            s.push_str(&format!(
                "# 3. Build an isolated Relate store matching the original {drugs} drugs and {diseases} diseases.\n\
                 {load_cmd}\n\n"
            ));
        }
        None => {
            s.push_str("# 3. No drug layer to load: this run used --no-drugs.\n\n");
        }
    }

    // Step 4: Run analysis against ./store-repro (or --no-drugs).
    s.push_str("# 4. Re-run the analysis with this run's exact flags.\n");
    let mut cmd = if prov.drug_layer.is_some() {
        format!("brakecheck-cli --store ./store-repro influence --readout {readout} --max-hops {max_hops}")
    } else {
        format!("brakecheck-cli influence --readout {readout} --max-hops {max_hops}")
    };
    if let Some(name) = tissue_filter {
        if name
            .chars()
            .any(|c| !(c.is_ascii_alphanumeric() || c == '_' || c == '-'))
        {
            let escaped = name.replace('\'', "'\\''");
            cmd.push_str(&format!(" --tissue '{escaped}'"));
        } else {
            cmd.push_str(&format!(" --tissue {name}"));
        }
    }
    if prov.drug_layer.is_none() {
        cmd.push_str(" --no-drugs");
    }
    s.push_str(&cmd);
    s.push_str("\n\n");

    // Step 5: Honest note on deterministic vs timestamped artifacts.
    s.push_str(
        "# 5. Final check: compare deterministic data artifacts (paths_genes.tsv,\n\
         #    paths.tsv, summary.txt, subgraph_*.html, subgraph_drugs.dot) against\n\
         #    this folder's manifest.json — their SHA-256 hashes match byte for byte.\n\
         #    (report.md, drugs.md, and reproduce.sh embed the UTC run timestamp.)\n",
    );
    s
}

/// Write artifacts into `dir` (backwards-compatible wrapper with empty weights & no warnings).
pub fn write_artifacts(
    dir: &Path,
    pre: &Preimage,
    drug_paths: Option<&[DrugPath]>,
    max_hops: usize,
    prov: &Provenance,
    tissue: Option<&TissueMap>,
) -> Result<Vec<String>> {
    write_artifacts_full(
        dir,
        pre,
        drug_paths,
        max_hops,
        prov,
        tissue,
        None,
        &EdgeWeights::new(),
    )
}

/// Write artifacts with safety warnings (backwards-compatible wrapper).
pub fn write_artifacts_with_warnings(
    dir: &Path,
    pre: &Preimage,
    drug_paths: Option<&[DrugPath]>,
    max_hops: usize,
    prov: &Provenance,
    tissue: Option<&TissueMap>,
    warnings: Option<&BTreeMap<String, Vec<DrugWarning>>>,
) -> Result<Vec<String>> {
    write_artifacts_full(
        dir,
        pre,
        drug_paths,
        max_hops,
        prov,
        tissue,
        warnings,
        &EdgeWeights::new(),
    )
}

/// Full artifact writer using Relate edge weights and drug safety warnings.
#[allow(clippy::too_many_arguments)]
pub fn write_artifacts_full(
    dir: &Path,
    pre: &Preimage,
    drug_paths: Option<&[DrugPath]>,
    max_hops: usize,
    prov: &Provenance,
    tissue: Option<&TissueMap>,
    warnings: Option<&BTreeMap<String, Vec<DrugWarning>>>,
    weights: &EdgeWeights,
) -> Result<Vec<String>> {
    std::fs::create_dir_all(dir)?;
    let mut written: Vec<String> = Vec::new();
    let put = |name: &str, text: String, written: &mut Vec<String>| -> Result<()> {
        std::fs::write(dir.join(name), text)?;
        written.push(name.to_string());
        Ok(())
    };
    put(
        "report.md",
        report_markdown(pre, max_hops, prov),
        &mut written,
    )?;
    put("paths_genes.tsv", paths_genes_tsv(pre), &mut written)?;
    put(
        "subgraph_paths.html",
        subgraph_paths_html(pre),
        &mut written,
    )?;
    if let Some(paths) = drug_paths {
        put(
            "drugs.md",
            drugs_markdown_full(pre, paths, max_hops, prov, tissue, warnings, weights),
            &mut written,
        )?;
        put("paths.tsv", paths_tsv(paths), &mut written)?;
        put(
            "subgraph_drugs.html",
            subgraph_drugs_html(pre, paths),
            &mut written,
        )?;
        put(
            "subgraph_drugs.dot",
            subgraph_drugs_dot(pre, paths),
            &mut written,
        )?;
    }
    put(
        "summary.txt",
        summary_text(pre, drug_paths, tissue),
        &mut written,
    )?;
    put(
        "reproduce.sh",
        reproduce_script(pre, max_hops, prov),
        &mut written,
    )?;
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        let _ = std::fs::set_permissions(
            dir.join("reproduce.sh"),
            std::fs::Permissions::from_mode(0o755),
        );
    }
    Ok(written)
}
