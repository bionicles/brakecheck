//! High-level library API for running a complete BrakeCheck
//! analysis (Q1 shortest signed path, Q2 inbound/outbound pushback
//! & bounded feedback loops, Q3 mechanism claim verification +
//! prior graph-memory recall, qualitative sign propagation &
//! edge-deletion sensitivity, approved indications, and qualified
//! FDA safety warnings) in one structured call.
//!
//! All data can be read directly from the embedded Relate store
//! (including the signed network via [`crate::ladder::load_graph_from_store`]
//! and warnings via [`crate::queries::drug_warnings_from_store`]).

use relate::Connection;
use serde::{Deserialize, Serialize};

use crate::ladder::{self, Adj, Counterfactual, Prediction};
use crate::queries::{
    self, Brake, DrugTargetAction, FeedbackLoop, PathResult, StoredClaim, Verdict,
};
use crate::report::action_sign;
use crate::resolve::ResolutionRecord;
use crate::warnings::{DrugWarning, WarningsMap};
use crate::Result;

/// Options for [`run_check`].
#[derive(Debug, Clone)]
pub struct CheckOptions {
    /// Canonical drug name in the store (e.g. `"DUPILUMAB"`).
    pub drug: String,
    /// Canonical readout gene symbol in the store (e.g. `"STAT6"`).
    pub readout: String,
    /// Perturbation sign on the drug's target (`Some(-1)` blocks,
    /// `Some(1)` activates). When `None`, inferred automatically
    /// from the drug's Open Targets `TARGETS.action` edge on the
    /// Q1 path target (falling back to `-1` if unknown).
    pub direction: Option<i8>,
    /// Claimed conduit gene(s) to verify in Q3 ("drug works through
    /// `<gene>` to reach `<readout>`"). When empty, no new claims are
    /// synthesized (only prior claims recorded in Relate are recalled).
    pub through: Vec<String>,
    /// Optional edge `(from, to)` to delete in sensitivity analysis.
    /// Defaults to the final hop of the Q1 path when `None`.
    pub remove_edge: Option<(String, String)>,
    /// Persist Q3 verdicts back into Relate as `(:Claim)` nodes linked
    /// to `(:Drug)`, `(:Gene)`, and evidence `(:Paper)` nodes.
    pub write_back: bool,
    /// Audit trail of any alias resolutions applied to inputs.
    pub resolutions: Vec<ResolutionRecord>,
}

impl CheckOptions {
    pub fn new(drug: impl Into<String>, readout: impl Into<String>) -> Self {
        Self {
            drug: drug.into(),
            readout: readout.into(),
            direction: None,
            through: Vec::new(),
            remove_edge: None,
            write_back: true,
            resolutions: Vec::new(),
        }
    }
}

/// One verified mechanism claim from Q3.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ClaimCheckReport {
    pub text: String,
    pub through: String,
    pub verdict: Verdict,
    pub direct_hops: Option<usize>,
    pub through_hops: Option<usize>,
    /// Whether this claim was written back to Relate:
    /// `Some(true)` = newly created, `Some(false)` = already on record,
    /// `None` = not written (`--no-write` or trivial endpoint).
    pub written_back: Option<bool>,
}

/// Qualitative sign propagation + 1-hop horizon check + edge-deletion sensitivity
/// (inspired by Pearl's intervention and counterfactual rungs).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct LadderReport {
    pub target: String,
    pub direction: i8,
    pub direction_inferred: bool,
    /// True if the drug has conflicting Open Targets action signs on `target`
    /// (e.g. both AGONIST and ANTAGONIST, like dilevalol on ADRB2).
    pub conflicting_target_actions: bool,
    pub horizon: usize,
    pub rung2: Prediction,
    pub rung2_plus_one: Prediction,
    pub rung3: Option<Counterfactual>,
}

/// Full structured BrakeCheck report returned by [`run_check`].
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct CheckReport {
    pub drug: String,
    pub drug_ids: Vec<String>,
    pub readout: String,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub resolutions: Vec<ResolutionRecord>,
    pub indications: Vec<(String, String)>,
    pub target_actions: Vec<DrugTargetAction>,
    pub warnings: Vec<DrugWarning>,
    pub warning_badge: Option<String>,
    pub path: PathResult,
    /// Inbound `INHIBITS` edges landing directly ON path nodes (what fights the path).
    pub brakes_landing_on_path: Vec<Brake>,
    /// Outbound `INHIBITS` edges leaving path nodes toward downstream genes.
    pub outbound_inhibits: Vec<Brake>,
    /// All `INHIBITS` edges touching any path node (`brakes_landing_on_path` + `outbound_inhibits`).
    pub brakes: Vec<Brake>,
    /// Bounded short feedback cycles (`<= FEEDBACK_MAX_HOPS` return path) from
    /// a downstream path node back to an upstream path node.
    pub feedback_loops: Vec<FeedbackLoop>,
    /// Newly checked claims from `--through`.
    pub claims: Vec<ClaimCheckReport>,
    /// Previously persisted claims recalled from Relate for this `(drug, readout)` pair.
    pub prior_claims: Vec<StoredClaim>,
    /// Direct 0-hop action sign (`-1`, `0`, `+1`) when `path.is_direct()`.
    pub direct_action_sign: Option<i8>,
    /// Sign propagation & edge-deletion sensitivity (`None` for 0-hop direct targets).
    pub ladder: Option<LadderReport>,
    pub disclaimer: String,
}

/// Run the full BrakeCheck pipeline (Q1 + Q2 + Q3 + prior claim recall +
/// sign propagation & edge-deletion sensitivity + safety warnings) for one
/// canonical `(drug, readout)` pair.
pub fn run_check(
    conn: &mut Connection,
    adj: &Adj,
    warnings_map: Option<&WarningsMap>,
    opts: &CheckOptions,
) -> Result<CheckReport> {
    let drug = &opts.drug;
    let readout = &opts.readout;

    let drug_ids = queries::drug_ids(conn, drug)?;
    let indications = queries::drug_indications(conn, drug)?;
    let target_actions = queries::drug_target_actions(conn, drug)?;

    // Prefer warnings stored in Relate (`:HAS_WARNING`); fall back to
    // sidecar WarningsMap when querying a minimal store built without warnings.
    let mut warnings = queries::drug_warnings_from_store(conn, drug)?;
    if warnings.is_empty() {
        if let Some(wm) = warnings_map {
            warnings = wm.warnings_for_ids(&drug_ids);
        }
    }
    let warning_badge = WarningsMap::severity_badge(&warnings);

    // Recall prior claims already in Relate BEFORE any new writes in this call.
    let prior_claims = queries::recall_claims(conn, Some(drug), None, Some(readout), None)?;

    // --- Q1: shortest signed path across all targets of this drug ---
    let path = queries::q1_path(conn, drug, readout)?
        .ok_or_else(|| format!("no signed path found from any target of {drug} to {readout}"))?;
    if !path.papers.iter().all(|p| !p.is_empty()) {
        return Err("a hop on the shortest path has no paper reference".into());
    }

    // --- Q2: inbound brakes + outbound inhibits + bounded short feedback loops ---
    let (brakes, feedback_loops) =
        queries::q2_pushback_detailed(conn, &path.hops, queries::FEEDBACK_MAX_HOPS)?;
    let brakes_landing_on_path: Vec<Brake> = brakes
        .iter()
        .filter(|b| path.hops.contains(&b.to_gene))
        .cloned()
        .collect();
    let outbound_inhibits: Vec<Brake> = brakes
        .iter()
        .filter(|b| !path.hops.contains(&b.to_gene))
        .cloned()
        .collect();

    // --- Q3: claim check (only for explicit caller-supplied `--through` genes) ---
    let mut claims = Vec::new();
    for through in &opts.through {
        let (verdict, detail) = queries::q3_claim_check(conn, drug, readout, through)?;
        let text = queries::claim_text(drug, readout, through);
        let written_back = if opts.write_back && verdict != Verdict::TrivialEndpoint {
            let (_t, _recorded, created) = queries::record_claim_with_detail(
                conn,
                drug,
                readout,
                through,
                verdict,
                detail.direct_hops,
                detail.through_hops,
            )?;
            Some(created)
        } else {
            None
        };
        claims.push(ClaimCheckReport {
            text,
            through: through.clone(),
            verdict,
            direct_hops: detail.direct_hops,
            through_hops: detail.through_hops,
            written_back,
        });
    }

    // --- Sign propagation & edge-deletion sensitivity (skipped for 0-hop direct targets) ---
    let target = path
        .hops
        .first()
        .cloned()
        .ok_or_else(|| format!("drug {drug} returned an empty path"))?;

    // Check all Open Targets action signs filed on this target (handles multi-action drugs like dilevalol).
    let target_signs: Vec<i8> = target_actions
        .iter()
        .filter(|a| a.target == target)
        .map(|a| action_sign(a.action.as_deref()))
        .filter(|&s| s != 0)
        .collect();
    let has_pos = target_signs.contains(&1);
    let has_neg = target_signs.contains(&-1);
    let conflicting_target_actions = has_pos && has_neg;
    let inferred_sign = match (has_pos, has_neg) {
        (true, false) => Some(1),
        (false, true) => Some(-1),
        _ => None,
    };

    let (direct_action_sign, ladder) = if path.is_direct() {
        let ds = opts.direction.or(inferred_sign).unwrap_or(0);
        (Some(ds), None)
    } else {
        let (direction, direction_inferred) = match opts.direction {
            Some(d) => (d, false),
            None => match inferred_sign {
                Some(s) => (s, true),
                None => (-1, false),
            },
        };
        let horizon = path.hop_count() + queries::SLACK;
        let rung2 = ladder::rung2_predict(adj, &target, direction, readout, horizon);
        let rung2_plus_one = ladder::rung2_predict(adj, &target, direction, readout, horizon + 1);

        let remove_pair: Option<(String, String)> = opts.remove_edge.clone().or_else(|| {
            if path.hops.len() >= 2 {
                Some((
                    path.hops[path.hops.len() - 2].clone(),
                    path.hops[path.hops.len() - 1].clone(),
                ))
            } else {
                None
            }
        });
        let rung3 = remove_pair.map(|(from, to)| {
            ladder::rung3_counterfactual(adj, &target, direction, readout, (&from, &to), horizon)
        });

        (
            None,
            Some(LadderReport {
                target,
                direction,
                direction_inferred,
                conflicting_target_actions,
                horizon,
                rung2,
                rung2_plus_one,
                rung3,
            }),
        )
    };

    Ok(CheckReport {
        drug: drug.clone(),
        drug_ids,
        readout: readout.clone(),
        resolutions: opts.resolutions.clone(),
        indications,
        target_actions,
        warnings,
        warning_badge,
        path,
        brakes_landing_on_path,
        outbound_inhibits,
        brakes,
        feedback_loops,
        claims,
        prior_claims,
        direct_action_sign,
        ladder,
        disclaimer: crate::DISCLAIMER.to_string(),
    })
}
