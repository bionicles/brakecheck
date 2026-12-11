//! Artifact writing for the `influence` command. The output
//! folder splits the gene layer from the drug layer:
//!
//! - `report.md` — the gene pre-image only, always complete:
//!   every gene, at every distance, with sign class and witness
//!   paths. Its header carries a provenance stamp (edge-file
//!   counts, store drug-layer counts, tool version, run time).
//! - `paths_genes.tsv` — the same set as a table.
//! - `subgraph_paths.html` — a picture of the gene layer: every
//!   pre-image gene layered by distance, witness paths as edges.
//! - `drugs.md` + `paths.tsv` + `subgraph_drugs.html` +
//!   `subgraph_drugs.dot` — the drug layer: which store drugs
//!   touch the set, their full paths, and the predicted net
//!   effect. Drugs that target the readout itself are distance-0
//!   paths (the readout alone) and lead drugs.md in their own
//!   Direct section. Skipped entirely under `--no-drugs`.
//! - `summary.txt` — the top routes in plain sentences.
//! - `reproduce.sh` — ready-to-paste shell commands that
//!   reproduce this run from a public-repo checkout: install,
//!   rebuild the store, verify the data against the pinned
//!   hashes, rerun the analysis with this run's flags. The
//!   manifest records the literal command that ran (this
//!   machine's paths); this script is its canonical
//!   translation to the repo layout, with the versions locked.
//! - `manifest.json` — written last by the caller (see the
//!   manifest module): the machine-checkable version of the
//!   provenance facts, with a hash of every artifact.
//!
//! report.md, drugs.md, and summary.txt each end with the one
//! shared line, `crate::DISCLAIMER`, as a footer; no other
//! framing text appears in the folder.
//!
//! The pictures never silently trim: the gene picture draws
//! every pre-image gene, and the report header states how many
//! nodes it holds against the full set. The drug pictures show
//! only the drug-path subgraph, and say so.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::path::Path;

use serde::{Deserialize, Serialize};

use crate::ladder::{format_witness, Influence, Preimage, Witness};
use crate::queries::DrugTargetAction;
use crate::tissue::TissueMap;
use crate::warnings::{DrugWarning, WarningsMap};
use crate::Result;

/// Provenance stamp for a run: what produced this folder, from
/// what data, when. Makes the folder self-describing out of
/// context.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Provenance {
    /// Run time as YYYYMMDD-HHMMSS (UTC).
    pub generated_stamp: String,
    /// Tool name and version, e.g. "brakecheck-cli 0.1.0".
    pub tool: String,
    /// Edges in the edge file the traversal ran on.
    pub edge_count: usize,
    /// Genes in that edge file.
    pub gene_count: usize,
    /// (drugs, diseases) in the store, or None when no drug
    /// layer was computed (`--no-drugs`).
    pub drug_layer: Option<(usize, usize)>,
    /// Tissue sidecar state for this run.
    pub tissue: TissueStamp,
    /// Tool version alone (the `tool` field joins name and
    /// version for display); reproduce.sh pins it separately.
    pub tool_version: String,
    /// Source commit the tool was built from, when the build
    /// captured one (the manifest's tool.git_commit value).
    pub git_commit: Option<String>,
    /// SHA-256 of the edge file actually read (the manifest's
    /// inputs.edges.sha256 value). reproduce.sh pins it as the
    /// data lock.
    pub edges_sha256: String,
    /// Where the drug layer came from, when a drug layer exists
    /// and its source could be identified at run time.
    pub drug_source: Option<DrugSource>,
}

/// The identified source of a run's drug layer, for the
/// reproduce.sh pins. The store itself does not record what
/// built it, so this is the best identifier available at run
/// time, and the script's comments say which kind it is.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub enum DrugSource {
    /// An Open Targets release the drug layer was pulled from.
    Release(String),
    /// The filed demo mechanisms file (`data/opentargets_drug_mechanisms.json`)
    /// as it stood at run time, identified by its own SHA-256.
    MechanismsFile { sha256: String },
    /// The filed full mechanisms file (`data/opentargets_mechanisms_full.json`)
    /// as it stood at run time, identified by its own SHA-256.
    FullMechanismsFile { sha256: String },
}

/// Tissue sidecar state, stamped into the provenance header.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub enum TissueStamp {
    /// No sidecar next to the data; the run has no tissue data.
    Absent,
    /// Sidecar loaded: this many genes across this many tissues.
    /// `filter` is the canonical tissue name when `--tissue`
    /// restricted the run to one tissue.
    Present { genes: usize, tissues: usize, filter: Option<String> },
}

fn provenance_lines(prov: &Provenance, max_hops: usize) -> String {
    let drug_line = match prov.drug_layer {
        Some((drugs, diseases)) => format!("{drugs} drugs, {diseases} diseases"),
        None => "no drug layer (--no-drugs)".to_string(),
    };
    let tissue_line = match &prov.tissue {
        TissueStamp::Absent => {
            "no tissue sidecar (opentargets_tissue_expression.json not present)".to_string()
        }
        TissueStamp::Present { genes, tissues, filter: None } => {
            format!("sidecar present: {genes} genes across {tissues} tissues")
        }
        TissueStamp::Present { genes, tissues, filter: Some(name) } => format!(
            "sidecar present: {genes} genes across {tissues} tissues; run filtered to {name}"
        ),
    };
    format!(
        "Provenance\n- generated: {} (UTC)\n- tool: {}\n- data: OmniPath signed interactions and Open Targets drug mechanisms, as filed with the tool\n- edge file: {} edges over {} genes\n- store drug layer: {drug_line}\n- tissue data: {tissue_line}\n- hop cap: {max_hops}\n",
        prov.generated_stamp, prov.tool, prov.edge_count, prov.gene_count,
    )
}

/// The one shared line, as the footer of the text artifacts.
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
/// - `0` means the action text names no directional effect
///   (binding agent, modulator, cross-linking agent, substrate, etc.).
pub fn action_sign(action: Option<&str>) -> i8 {
    let Some(a) = action else { return 0 };
    let a = a.to_ascii_uppercase();
    // Check INVERSE AGONIST before AGONIST: an inverse agonist suppresses
    // constitutive target activity (-1), opposite to an agonist (+1).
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

/// One drug path: drug -> target -> ... -> readout along one
/// shortest witness for one sign.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct DrugPath {
    pub drug: String,
    pub target: String,
    /// Action type from the TARGETS edge, e.g. "INHIBITOR".
    pub action: Option<String>,
    /// Mechanism text from the TARGETS edge.
    pub mechanism: Option<String>,
    /// Sign of the drug's action on its target (-1/0/+1).
    pub action_sign: i8,
    /// The target gene's shortest distance to the readout.
    pub target_distance: usize,
    /// Net sign of the target's influence on the readout along
    /// this witness.
    pub path_sign: i8,
    /// The target's witness path to the readout.
    pub witness: Witness,
}

impl DrugPath {
    /// Net predicted effect on the readout: action sign times
    /// path sign. None when the drug's action sign is unknown.
    pub fn net_effect(&self) -> Option<i8> {
        if self.action_sign == 0 {
            None
        } else {
            Some(self.action_sign * self.path_sign)
        }
    }

    /// The gene chain of this path: target, ..., readout.
    pub fn genes(&self) -> Vec<String> {
        let mut v = vec![self.target.clone()];
        v.extend(self.witness.iter().map(|(g, _, _)| g.clone()));
        v
    }
}

/// Join the store's drug layer onto the pre-image: one DrugPath
/// per (drug, target, sign) whose target is in the set. A drug
/// that targets the readout itself is in the set at distance 0:
/// its path is the readout alone, the empty witness, with path
/// sign +1 (the identity: no edge is traversed, so the net
/// effect is the drug's action sign alone). Without this case
/// the most direct drugs of all would be silently absent,
/// because the readout is excluded from its own pre-image.
pub fn build_drug_paths(
    pre: &Preimage,
    actions: &[DrugTargetAction],
) -> Vec<DrugPath> {
    let mut out = Vec::new();
    for a in actions {
        if a.target == pre.readout {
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
            continue;
        }
        let Some(inf) = pre.genes.get(&a.target) else { continue };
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

/// (activates only, inhibits only, both signs) over a gene slice.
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

/// The gene layer as Markdown: the complete pre-image in
/// distance order, with the provenance stamp in the header.
pub fn report_markdown(pre: &Preimage, max_hops: usize, prov: &Provenance) -> String {
    let readout = &pre.readout;
    let all: Vec<&Influence> = pre.genes.values().collect();
    let (act, inh, both) = class_counts(&all);

    let mut s = String::new();
    s.push_str(&format!("# BrakeCheck influence report: who can reach {readout}?\n\n"));
    s.push_str(&provenance_lines(prov, max_hops));
    s.push('\n');
    s.push_str(&format!(
        "{} genes can reach {readout} within {max_hops} hops \
         ({act} activates only, {inh} inhibits only, {both} both signs).\n\n",
        all.len(),
    ));
    s.push_str(&format!(
        "This report is the gene layer only, and it is complete: every gene in \
         the pre-image, at every distance, with its sign class and a shortest \
         witness path per sign. subgraph_paths.html draws every pre-image \
         gene: {} nodes (all {} pre-image genes plus the readout) against a \
         full set of {} genes, so the picture holds the whole set and nothing \
         is trimmed. paths_genes.tsv is the same set as a table. ",
        all.len() + 1,
        all.len(),
        all.len(),
    ));
    match prov.drug_layer {
        Some(_) => s.push_str("The drug layer is in drugs.md.\n\n"),
        None => s.push_str(
            "No drug layer was computed (--no-drugs), so this folder has no drug artifacts.\n\n",
        ),
    }
    s.push_str("Counts by distance:\n\n");
    for d in 1..=max_hops {
        let at_d: Vec<&Influence> = pre.genes.values().filter(|g| g.distance == d).collect();
        let (a, i, b) = class_counts(&at_d);
        s.push_str(&format!(
            "- distance {d}: {} genes ({a} activates only, {i} inhibits only, {b} both signs)\n",
            at_d.len()
        ));
    }
    s.push('\n');

    for d in 1..=max_hops {
        let at_d: Vec<&Influence> = pre.genes.values().filter(|g| g.distance == d).collect();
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
            s.push_str(&format!("- {} ({}): {}\n", g.gene, g.sign_class(), parts.join("; ")));
        }
        s.push('\n');
    }

    s.push_str(&footer());
    s
}

/// A drug's overall stance toward the readout, over all its
/// paths: the set of called net effects decides the group.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum NetGroup {
    /// At least one path nets +1 and another nets -1: the drug
    /// argues both ways. A conflict, not a candidate.
    BothWays,
    Down,
    Up,
    /// No path has a called net effect (unknown action signs).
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

/// Paths grouped by drug name, drugs sorted by name.
fn paths_by_drug<'a>(drug_paths: &[&'a DrugPath]) -> Vec<(String, Vec<&'a DrugPath>)> {
    let mut by_drug: BTreeMap<&str, Vec<&DrugPath>> = BTreeMap::new();
    for p in drug_paths {
        by_drug.entry(p.drug.as_str()).or_default().push(p);
    }
    by_drug.into_iter().map(|(d, ps)| (d.to_string(), ps)).collect()
}

/// Genes (other than the readout) that two different drugs push
/// the readout through in opposite directions: gene -> (drugs
/// pushing down through it, drugs pushing up through it).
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
        let Some(up_drugs) = up.get(gene) else { continue };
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

/// One compact line per path for the group sections:
/// "DRUG -> A -> R (nets -1)".
fn compact_path_line(p: &DrugPath) -> String {
    let net = match p.net_effect() {
        Some(n) => format!("nets {}", sign_arrow(n)),
        None => "net not called".to_string(),
    };
    format!("{} -> {} ({net})", p.drug, format_witness(&p.target, &p.witness))
}

/// The drug layer as Markdown: a Direct section first (drugs
/// that target the readout itself, distance 0), then a conflicts
/// view over the walked routes (drugs grouped by net effect,
/// both-ways drugs at the top), then the full per-distance
/// detail, then (when tissue data is present) the paths grouped
/// by the tissues where they are complete.
pub fn drugs_markdown(
    pre: &Preimage,
    drug_paths: &[DrugPath],
    max_hops: usize,
    prov: &Provenance,
    tissue: Option<&TissueMap>,
) -> String {
    drugs_markdown_with_warnings(pre, drug_paths, max_hops, prov, tissue, None)
}

/// Same as [`drugs_markdown`], additionally annotating drugs that
/// carry FDA Black Box Warnings or market-withdrawal notices from
/// `opentargets_drug_warnings.json`.
pub fn drugs_markdown_with_warnings(
    pre: &Preimage,
    drug_paths: &[DrugPath],
    max_hops: usize,
    prov: &Provenance,
    tissue: Option<&TissueMap>,
    warnings: Option<&BTreeMap<String, Vec<DrugWarning>>>,
) -> String {
    let readout = &pre.readout;
    let n_drugs: BTreeSet<&str> = drug_paths.iter().map(|p| p.drug.as_str()).collect();
    let n_pairs: BTreeSet<(&str, &str)> =
        drug_paths.iter().map(|p| (p.drug.as_str(), p.target.as_str())).collect();
    let badge_for = |drug: &str| -> String {
        warnings
            .and_then(|w| w.get(drug))
            .and_then(|ws| WarningsMap::severity_badge(ws))
            .map(|b| format!(" [{b}]"))
            .unwrap_or_default()
    };
    // Direct paths (distance 0: the drug targets the readout
    // itself) are reported in their own section first and are
    // NOT folded into the walked-route grouping below: the
    // direct hit is the headline fact about such a drug, and
    // merging its effect into the both-ways tally would bury it.
    let direct_paths: Vec<&DrugPath> =
        drug_paths.iter().filter(|p| p.target_distance == 0).collect();
    let walked_paths: Vec<&DrugPath> =
        drug_paths.iter().filter(|p| p.target_distance > 0).collect();
    let n_direct_drugs: BTreeSet<&str> =
        direct_paths.iter().map(|p| p.drug.as_str()).collect();

    // Precompute tissue-completeness once per unique gene chain so the
    // per-distance and per-tissue sections run in O(unique_chains) instead
    // of recomputing set intersections for every (tissue, drug_path) pair.
    let tissue_cache: HashMap<Vec<String>, Vec<String>> = match tissue {
        Some(t) => {
            let mut cache: HashMap<Vec<String>, Vec<String>> = HashMap::new();
            for p in drug_paths {
                let genes = p.genes();
                cache.entry(genes).or_insert_with_key(|g| t.complete_tissues(g));
            }
            cache
        }
        None => HashMap::new(),
    };

    let mut s = String::new();
    s.push_str(&format!("# BrakeCheck drug layer: drugs that can reach {readout}\n\n"));
    s.push_str(&provenance_lines(prov, max_hops));
    s.push('\n');
    s.push_str(&format!(
        "{} drugs in the store target {readout} itself or a gene in its pre-image \
         ({} drug targets, {} drug paths; {} direct). The gene layer is in report.md; \
         paths.tsv is this layer as a table; subgraph_drugs.html and \
         subgraph_drugs.dot draw these drug paths only.\n\n",
        n_drugs.len(),
        n_pairs.len(),
        drug_paths.len(),
        n_direct_drugs.len(),
    ));

    // --- Direct hits first: drugs whose TARGETS edge lands on
    // the readout itself, distance 0, no intermediate genes.
    if !direct_paths.is_empty() {
        s.push_str(&format!("## Direct: drugs that target {readout} itself\n\n"));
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

    // --- Safety warnings summary (only emitted when warnings sidecar matches >= 1 hit)
    if let Some(wmap) = warnings {
        let mut withdrawn_drugs: Vec<&str> = Vec::new();
        let mut blackbox_drugs: Vec<&str> = Vec::new();
        for &d in &n_drugs {
            if let Some(ws) = wmap.get(d) {
                if ws.iter().any(DrugWarning::is_withdrawn) {
                    withdrawn_drugs.push(d);
                }
                if ws.iter().any(DrugWarning::is_black_box) {
                    blackbox_drugs.push(d);
                }
            }
        }
        if !withdrawn_drugs.is_empty() || !blackbox_drugs.is_empty() {
            s.push_str("## Safety warnings (Open Targets drug_warning sidecar)\n\n");
            s.push_str(&format!(
                "Among the {} drugs reaching {readout}, {} carry a market **Withdrawn** notice \
                 and {} carry an FDA **Black Box Warning** (flagged inline below).\n\n",
                n_drugs.len(),
                withdrawn_drugs.len(),
                blackbox_drugs.len(),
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
                        let details: Vec<String> = ws.iter().take(3).map(DrugWarning::format_short).collect();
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

    // --- Conflicts view: walked routes only, grouped by net
    // effect, the both-ways group first and clearly labeled.
    let grouped = paths_by_drug(&walked_paths);
    let in_group = |g: NetGroup| -> Vec<&(String, Vec<&DrugPath>)> {
        grouped.iter().filter(|(_, ps)| net_group(ps) == g).collect()
    };
    s.push_str("## Conflicts: drugs that argue both ways\n\n");
    let both_ways = in_group(NetGroup::BothWays);
    if both_ways.is_empty() {
        s.push_str(&format!(
            "None in this run: no drug reaches {readout} with both net signs.\n\n"
        ));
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
    for (group, title) in [
        (NetGroup::Down, format!("## Drugs that push {readout} down")),
        (NetGroup::Up, format!("## Drugs that push {readout} up")),
        (NetGroup::NotCalled, "## Drugs whose net effect is not called".to_string()),
    ] {
        let members = in_group(group);
        if members.is_empty() {
            continue;
        }
        s.push_str(&format!("{title}\n\n"));
        for (_, paths) in members {
            for p in paths {
                s.push_str(&format!("- {}\n", compact_path_line(p)));
            }
        }
        s.push('\n');
    }

    for d in 1..=max_hops {
        // Group this distance's paths by (drug, target); sort by
        // sign agreement, then drug, then target.
        let mut entries: BTreeMap<(&str, &str), Vec<&DrugPath>> = BTreeMap::new();
        for p in drug_paths.iter().filter(|p| p.target_distance == d) {
            entries.entry((p.drug.as_str(), p.target.as_str())).or_default().push(p);
        }
        if entries.is_empty() {
            continue;
        }
        s.push_str(&format!("## Drugs whose target is at distance {d}\n\n"));
        let mut keyed: Vec<(usize, &str, &str, Vec<&DrugPath>)> = entries
            .into_iter()
            .map(|((drug, target), paths)| {
                let nets: BTreeSet<Option<i8>> = paths.iter().map(|p| p.net_effect()).collect();
                // 0: every path agrees on one called effect;
                // 1: effect not called (unknown action);
                // 2: paths disagree.
                let rank = if nets.len() == 1 {
                    if nets.contains(&None) { 1 } else { 0 }
                } else {
                    2
                };
                (rank, drug, target, paths)
            })
            .collect();
        keyed.sort_by(|a, b| (a.0, a.1, a.2).cmp(&(b.0, b.1, b.2)));
        for (_, drug, target, paths) in keyed {
            let first = paths[0];
            let action = first.action.as_deref().unwrap_or("action not filed");
            let mech = first.mechanism.as_deref().unwrap_or("mechanism not filed");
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
                    } else {
                        s.push_str(&format!(
                            "    - tissue-complete in: {}\n",
                            complete.join(", ")
                        ));
                    }
                }
            }
        }
        s.push('\n');
    }

    // --- The same paths grouped by tissue: a path appears
    // under every tissue where every gene on it is expressed.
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

/// The pre-image as TSV: one row per gene. Columns: gene,
/// distance, sign_class, witness_plus, witness_minus (the full
/// gene chain for that sign, joined with ">"; empty when the
/// gene does not reach the readout with that sign).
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
            g.gene,
            g.distance,
            g.sign_class(),
            chain(g, 1),
            chain(g, -1),
        ));
    }
    s
}

fn tsv_cell(text: &str) -> String {
    text.replace(['\t', '\r', '\n'], " ")
}

/// The drug paths as TSV: one row per drug path. TSV over JSON
/// because the rows are flat scalars plus two list fields that
/// join cleanly (genes with ">", hop signs with ","), so the file
/// stays greppable, diffable, and loadable anywhere with no
/// parser. Columns: drug, target, action, mechanism,
/// target_distance, path_sign, net_effect (+1/-1, "unknown" when
/// the action sign is not called), path_genes, hop_signs.
pub fn paths_tsv(drug_paths: &[DrugPath]) -> String {
    let mut rows: Vec<&DrugPath> = drug_paths.iter().collect();
    rows.sort_by(|a, b| {
        (a.target_distance, a.drug.as_str(), a.target.as_str(), a.path_sign)
            .cmp(&(b.target_distance, b.drug.as_str(), b.target.as_str(), b.path_sign))
    });
    let mut s = String::from(
        "drug\ttarget\taction\tmechanism\ttarget_distance\tpath_sign\tnet_effect\tpath_genes\thop_signs\n",
    );
    for p in rows {
        let net = match p.net_effect() {
            Some(n) => sign_arrow(n).to_string(),
            None => "unknown".to_string(),
        };
        let hop_signs: Vec<String> =
            p.witness.iter().map(|(_, sign, _)| sign_arrow(*sign).to_string()).collect();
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

/// The drug-path subgraph, assembled once for both drug
/// pictures: node -> layer (distance from the readout; readout
/// 0, a drug sits one layer beyond its farthest target), and the
/// deduped edges (from, to, sign, is_drug_edge, label).
struct Subgraph {
    layers: BTreeMap<String, usize>,
    kinds: BTreeMap<String, &'static str>, // "drug" | "gene" | "readout"
    edges: Vec<(String, String, i8, bool, String)>,
}

fn build_subgraph(pre: &Preimage, drug_paths: &[DrugPath]) -> Subgraph {
    let mut layers: BTreeMap<String, usize> = BTreeMap::new();
    let mut kinds: BTreeMap<String, &'static str> = BTreeMap::new();
    layers.insert(pre.readout.clone(), 0);
    kinds.insert(pre.readout.clone(), "readout");

    let mut drug_layer: BTreeMap<String, usize> = BTreeMap::new();
    let mut edge_set: BTreeSet<(String, String, i8, bool, String)> = BTreeSet::new();
    for p in drug_paths {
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
            edge_set.insert((genes[i].clone(), genes[i + 1].clone(), *sign, false, String::new()));
        }
    }
    for (drug, layer) in drug_layer {
        layers.insert(drug.clone(), layer);
        kinds.insert(drug, "drug");
    }
    Subgraph { layers, kinds, edges: edge_set.into_iter().collect() }
}

fn dot_escape(text: &str) -> String {
    text.replace('\\', "\\\\").replace('"', "\\\"")
}

/// The drug-path subgraph as Graphviz DOT. Arrowheads follow the
/// house style: normal = activates, tee (blunt) = inhibits.
pub fn subgraph_drugs_dot(pre: &Preimage, drug_paths: &[DrugPath]) -> String {
    let sub = build_subgraph(pre, drug_paths);
    let mut s = String::new();
    s.push_str(&format!(
        "// BrakeCheck drug-path subgraph for readout {}. NOT the complete pre-image; see report.md.\n",
        pre.readout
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
        let arrow = if *sign < 0 { "tee" } else { "normal" };
        let style = if *is_drug { ", style=dashed" } else { "" };
        let label = if label.is_empty() {
            String::new()
        } else {
            format!(", label=\"{}\"", dot_escape(label))
        };
        s.push_str(&format!(
            "  \"{}\" -> \"{}\" [arrowhead={arrow}{style}{label}];\n",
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

/// The drug-path subgraph as one self-contained HTML file with
/// an inline SVG picture: nodes layered by distance from the
/// readout (readout at the right, influence flowing rightward
/// into it), arrowhead = activates, blunt end = inhibits, dashed
/// = a drug's action on its target. No external references.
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
    let width = margin_x * 2.0 + max_layer as f64 * col_w + node_w;
    let height = top + max_rows as f64 * row_h + 64.0;

    // Node centers: layer 0 (readout) at the right.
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
    svg.push_str("</defs>\n");
    svg.push_str(&format!(
        "<text x=\"{margin_x}\" y=\"30\" font-size=\"18\" font-weight=\"bold\">BrakeCheck drug-path subgraph: who can reach {}</text>\n",
        xml_escape(&pre.readout)
    ));
    svg.push_str(&format!(
        "<text x=\"{margin_x}\" y=\"52\" font-size=\"12\" fill=\"#555\">Only the drug paths are drawn. The complete pre-image ({} genes) is in report.md.</text>\n",
        pre.genes.len()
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
        let marker = if *sign < 0 { "blunt" } else { "arrow" };
        let dash = if *is_drug { " stroke-dasharray=\"5,4\"" } else { "" };
        if x1 < x2 {
            svg.push_str(&format!(
                "<line x1=\"{:.0}\" y1=\"{y1:.0}\" x2=\"{:.0}\" y2=\"{y2:.0}\" stroke=\"#333\" stroke-width=\"1.4\"{dash} marker-end=\"url(#{marker})\"/>\n",
                x1 + node_w / 2.0,
                x2 - node_w / 2.0,
            ));
        } else {
            // Same-layer or backward edge: draw a gentle arc instead of crossing backward through boxes.
            let sx = x1;
            let sy = if y2 >= y1 { y1 + node_h / 2.0 } else { y1 - node_h / 2.0 };
            let ex = x2;
            let ey = if y2 >= y1 { y2 - node_h / 2.0 } else { y2 + node_h / 2.0 };
            let cx = (sx + ex) / 2.0 + 36.0;
            let cy = (sy + ey) / 2.0;
            svg.push_str(&format!(
                "<path d=\"M{sx:.0},{sy:.0} Q{cx:.0},{cy:.0} {ex:.0},{ey:.0}\" fill=\"none\" stroke=\"#333\" stroke-width=\"1.4\"{dash} marker-end=\"url(#{marker})\"/>\n"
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
        "<line x1=\"{:.0}\" y1=\"{ly:.0}\" x2=\"{:.0}\" y2=\"{ly:.0}\" stroke=\"#333\" stroke-width=\"1.4\" marker-end=\"url(#blunt)\"/><text x=\"{:.0}\" y=\"{:.0}\" font-size=\"12\">inhibits (blunt end)</text>\n",
        margin_x + 150.0, margin_x + 194.0, margin_x + 202.0, ly + 4.0,
    ));
    svg.push_str(&format!(
        "<line x1=\"{:.0}\" y1=\"{ly:.0}\" x2=\"{:.0}\" y2=\"{ly:.0}\" stroke=\"#333\" stroke-width=\"1.4\" stroke-dasharray=\"5,4\" marker-end=\"url(#arrow)\"/><text x=\"{:.0}\" y=\"{:.0}\" font-size=\"12\">drug action on its target</text>\n",
        margin_x + 330.0, margin_x + 374.0, margin_x + 382.0, ly + 4.0,
    ));
    svg.push_str("</svg>\n");

    format!(
        "<!DOCTYPE html>\n<html lang=\"en\">\n<head><meta charset=\"utf-8\">\n<title>BrakeCheck drug-path subgraph for {}</title></head>\n<body>\n{}\n</body>\n</html>\n",
        xml_escape(&pre.readout),
        svg,
    )
}

/// The gene layer as one self-contained HTML file: EVERY
/// pre-image gene drawn, layered in distance bands (readout on
/// top, distance increasing downward), genes in a grid inside
/// each band, witness-path edges under the nodes (solid slate =
/// activates, dashed red = inhibits). Nothing is trimmed; the
/// header text states the node count against the full set.
pub fn subgraph_paths_html(pre: &Preimage) -> String {
    // Witness-path edges, deduped: (from, to, sign).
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
        by_distance.entry(g.distance).or_default().push(g.gene.clone());
    }
    for names in by_distance.values_mut() {
        names.sort();
    }

    let (node_w, node_h) = (96.0f64, 20.0f64);
    let (pitch_x, pitch_y) = (104.0f64, 28.0f64);
    let (margin_x, top) = (24.0f64, 92.0f64);
    let cols_for = |n: usize| if n <= 24 { n.max(1) } else { 24 };
    let max_cols = by_distance.values().map(|v| cols_for(v.len())).max().unwrap_or(1);
    let width = margin_x * 2.0 + max_cols as f64 * pitch_x;

    // Band layout: readout band, then one band per distance.
    // Returns (centers, total height).
    let mut centers: BTreeMap<String, (f64, f64)> = BTreeMap::new();
    let mut band_tops: Vec<(String, f64, usize)> = Vec::new(); // (label, y, count)
    let mut y = top;
    {
        let label = format!("readout: {}", pre.readout);
        band_tops.push((label, y, 1));
        centers.insert(pre.readout.clone(), (margin_x + node_w / 2.0, y + 20.0 + node_h / 2.0));
        y += 20.0 + pitch_y + 10.0;
    }
    for d in 1..=max_distance {
        let names = by_distance.get(&d).cloned().unwrap_or_default();
        let cols = cols_for(names.len());
        band_tops.push((format!("distance {d}: {} genes", names.len()), y, names.len()));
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
        "<text x=\"{margin_x}\" y=\"52\" font-size=\"12\" fill=\"#555\">All {} pre-image genes plus the readout are drawn ({} nodes); nothing is trimmed. Edges are the shortest witness paths. The complete table is in report.md and paths_genes.tsv.</text>\n",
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
    // Nodes: readout first-class, genes small.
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
    if sign < 0 { "switches off" } else { "switches on" }
}

/// A witness chain as one sentence body: "IL4R switches on
/// JAK2, and JAK2 switches on STAT6". Accurate because each
/// clause names one filed edge and its sign, nothing more.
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
        return "No single tissue in the sidecar expresses every gene on this route.".to_string();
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

/// The plain-language summary: the top routes into the readout
/// as ordinary sentences, each scoped to the published wiring in
/// the sentence itself. With drugs: the top drug routes
/// (shortest first). Without: the top gene routes. No banner;
/// the folder's only framing is the provenance stamp in
/// report.md, plus the shared footer line.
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
                (a.target_distance, a.drug.as_str(), a.target.as_str(), a.path_sign).cmp(&(
                    b.target_distance,
                    b.drug.as_str(),
                    b.target.as_str(),
                    b.path_sign,
                ))
            });
            for p in ranked.iter().take(5) {
                let verb = match p.action_sign {
                    -1 => "blocks",
                    1 => "switches on",
                    _ => "acts on",
                };
                if p.target_distance == 0 {
                    // A direct hit: no chain to describe, the
                    // drug acts on the readout itself.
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

/// The reproduction script: canonical shell commands that
/// rerun this exact analysis from the root of a public
/// brakecheck checkout, generated from the same provenance
/// values the manifest is built from (tool version and commit,
/// the edges hash, readout, hop cap, tissue filter, drug-layer
/// counts, run stamp). The manifest keeps the literal command
/// line that ran, with this machine's paths; this script is
/// the portable translation of it, so it uses the installed
/// binary name and repo-root-relative paths throughout, and
/// load's default mechanisms file. It also LOCKS the data: a
/// pins block at the top records the tool and data versions,
/// and a verification step rehashes the data files and stops
/// the script before the analysis if they have moved. The
/// store a run read does not record which mechanisms file
/// built it, so the drug layer is pinned by the best identifier
/// available (a release name, or the filed mechanisms file's
/// own hash) and cross-checked by the store counts the script
/// names.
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
         # Canonical commands for the public repo layout: run them from the\n\
         # root of a brakecheck checkout, with the filed data in place. The\n\
         # literal command that produced this folder, with this machine's\n\
         # paths, is recorded in manifest.json (run.command_line).\n\
         set -e\n\n",
    );

    // --- Pins: the versions this run actually used.
    s.push_str(
        "# --- Pins: the tool and data versions this run used ---\n\
         # OmniPath is a living web service with no immutable release for\n\
         # this query, so the content hash below is the real lock: if the\n\
         # source data moves, the hash moves, and step 3 stops the script.\n",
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
            s.push_str(
                "# The drug layer is pinned here by the SHA-256 of the filed\n\
                 # mechanisms file that matches the store counts.\n",
            );
            s.push_str(&format!("MECHANISMS_SHA256=\"{sha256}\"\n"));
        }
        None if prov.drug_layer.is_some() => {
            s.push_str(
                "# Drug-layer source: not recorded for this run, so there is no\n\
                 # OT_RELEASE pin; the store counts named in step 2 are the check.\n",
            );
        }
        None => {}
    }
    s.push('\n');

    s.push_str(
        "# 1. Install the CLI (puts the brakecheck-cli command on your PATH).\n\
         #    For an exact reproduction, build the pinned tool version (and\n\
         #    commit, when one is pinned) rather than whatever is newest.\n\
         cargo install --path crates/brakecheck-cli\n\n",
    );
    match prov.drug_layer {
        Some((drugs, diseases)) => {
            let load_cmd = match &prov.drug_source {
                Some(DrugSource::FullMechanismsFile { .. }) => {
                    "brakecheck-cli load --mechanisms data/opentargets_mechanisms_full.json --diseases data/opentargets_diseases_full.json"
                }
                _ => "brakecheck-cli load",
            };
            let mech_name = mechanisms_pin
                .map(|(p, _)| p)
                .unwrap_or("data/opentargets_drug_mechanisms.json");
            s.push_str(&format!(
                "# 2. Rebuild the store this run read: store/ from data/edges.json\n\
                 #    plus the drug layer from {mech_name}.\n\
                 #    The store this run read held {drugs} drugs and {diseases} diseases\n\
                 #    (manifest.json, inputs.store); if your store was built from a\n\
                 #    different mechanisms file, pass it here with --mechanisms.\n\
                 {load_cmd}\n\n"
            ));
        }
        None => {
            s.push_str(
                "# 2. No store to rebuild: this run used --no-drugs and read no\n\
                 #    drug layer.\n\n",
            );
        }
    }

    // --- Verification: rehash the inputs, stop before the
    // analysis if they have moved.
    s.push_str(
        "# 3. Verify the data is the data this run used, before analysing.\n",
    );
    s.push_str(
        "edges_actual=$(sha256sum data/edges.json | cut -d' ' -f1)\n\
         if [ \"$edges_actual\" != \"$EDGES_SHA256\" ]; then\n\
         \x20   echo \"SOURCE DATA HAS MOVED: data/edges.json hashes to $edges_actual, not the pinned $EDGES_SHA256. The source data has moved since the original run and the reproduction will differ. Stopping before the analysis.\" >&2\n\
         \x20   exit 1\n\
         fi\n",
    );
    if let Some((mech_path, _)) = mechanisms_pin {
        s.push_str(&format!(
            "mechanisms_actual=$(sha256sum {mech_path} | cut -d' ' -f1)\n\
             if [ \"$mechanisms_actual\" != \"$MECHANISMS_SHA256\" ]; then\n\
             \x20   echo \"SOURCE DATA HAS MOVED: {mech_path} hashes to $mechanisms_actual, not the pinned $MECHANISMS_SHA256. The source data has moved since the original run and the reproduction will differ. Stopping before the analysis.\" >&2\n\
             \x20   exit 1\n\
             fi\n"
        ));
    }
    s.push('\n');

    s.push_str("# 4. The analysis itself, with this run's flags.\n");
    if tissue_filter.is_some() {
        s.push_str(
            "#    (--tissue needs data/opentargets_tissue_expression.json next to\n\
             #    the edge file.)\n",
        );
    }
    let mut cmd = format!("brakecheck-cli influence --readout {readout} --max-hops {max_hops}");
    if let Some(name) = tissue_filter {
        if name.chars().any(|c| !(c.is_ascii_alphanumeric() || c == '_' || c == '-')) {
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
    s.push_str(
        "# 5. Final check: the run above wrote a new influence folder. Its\n\
         #    manifest.json should agree with this folder's: the input hashes\n\
         #    were already verified in step 3, and the counts and artifact\n\
         #    hashes should match too. Any remaining difference is a real\n\
         #    difference in the reproduction, not noise.\n",
    );
    s
}

/// Write the artifacts into `dir` (created if needed) and
/// return the file names written, in write order. Gene
/// artifacts always: report.md, paths_genes.tsv,
/// subgraph_paths.html, summary.txt. Drug artifacts only when
/// `drug_paths` is Some: drugs.md, paths.tsv,
/// subgraph_drugs.html, subgraph_drugs.dot. reproduce.sh is
/// written for every run. The caller writes manifest.json
/// last, over the returned names.
pub fn write_artifacts(
    dir: &Path,
    pre: &Preimage,
    drug_paths: Option<&[DrugPath]>,
    max_hops: usize,
    prov: &Provenance,
    tissue: Option<&TissueMap>,
) -> Result<Vec<String>> {
    write_artifacts_with_warnings(dir, pre, drug_paths, max_hops, prov, tissue, None)
}

/// Same as [`write_artifacts`], additionally passing per-drug regulatory
/// safety warnings (`drug_name -> Vec<DrugWarning>`) to annotate `drugs.md`.
pub fn write_artifacts_with_warnings(
    dir: &Path,
    pre: &Preimage,
    drug_paths: Option<&[DrugPath]>,
    max_hops: usize,
    prov: &Provenance,
    tissue: Option<&TissueMap>,
    warnings: Option<&BTreeMap<String, Vec<DrugWarning>>>,
) -> Result<Vec<String>> {
    std::fs::create_dir_all(dir)?;
    let mut written: Vec<String> = Vec::new();
    let put = |name: &str, text: String, written: &mut Vec<String>| -> Result<()> {
        std::fs::write(dir.join(name), text)?;
        written.push(name.to_string());
        Ok(())
    };
    put("report.md", report_markdown(pre, max_hops, prov), &mut written)?;
    put("paths_genes.tsv", paths_genes_tsv(pre), &mut written)?;
    put("subgraph_paths.html", subgraph_paths_html(pre), &mut written)?;
    if let Some(paths) = drug_paths {
        put(
            "drugs.md",
            drugs_markdown_with_warnings(pre, paths, max_hops, prov, tissue, warnings),
            &mut written,
        )?;
        put("paths.tsv", paths_tsv(paths), &mut written)?;
        put("subgraph_drugs.html", subgraph_drugs_html(pre, paths), &mut written)?;
        put("subgraph_drugs.dot", subgraph_drugs_dot(pre, paths), &mut written)?;
    }
    put("summary.txt", summary_text(pre, drug_paths, tissue), &mut written)?;
    put("reproduce.sh", reproduce_script(pre, max_hops, prov), &mut written)?;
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
