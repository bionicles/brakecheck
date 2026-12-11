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
    /// Q1 path target (uncalled if unknown).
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
    #[serde(default)]
    pub witness: Option<Vec<String>>,
    /// Whether this claim was written back to Relate:
    /// `Some(true)` = newly created, `Some(false)` = already on record,
    /// `None` = not written (`--no-write` or trivial endpoint).
    pub written_back: Option<bool>,
}

/// How the intervention direction on the drug's primary target was determined.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum DirectionSource {
    /// Inferred automatically from a directional Open Targets `TARGETS.action`.
    InferredFromAction,
    /// Explicitly supplied by the caller (`--direction -1` or `--direction 1`).
    UserOverride,
    /// Target action has no directional sign (e.g. `BINDING AGENT` or missing)
    /// and caller provided no override; main intervention call is uncalled.
    UncalledUnknownAction,
    /// Drug carries conflicting target action signs on this target (both
    /// activating and inhibiting) and caller provided no override.
    UncalledConflictingActions,
}

/// Qualitative sign propagation + 1-hop horizon check + edge-deletion sensitivity
/// (inspired by Pearl's intervention and counterfactual rungs).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct LadderReport {
    pub target: String,
    /// Perturbation sign (`Some(-1)` or `Some(1)`), or `None` when the target
    /// action is unknown/conflicting and the caller supplied no override.
    pub direction: Option<i8>,
    pub direction_source: DirectionSource,
    pub direction_inferred: bool,
    pub direction_overridden: bool,
    /// True if the drug has conflicting Open Targets action signs on `target`
    /// (e.g. both AGONIST and ANTAGONIST, like dilevalol on ADRB2).
    pub conflicting_target_actions: bool,
    pub horizon: usize,
    /// Main directional prediction (`None` when `direction` is uncalled).
    pub rung2: Option<Prediction>,
    /// 1-hop extended horizon check (`None` when `direction` is uncalled).
    pub rung2_plus_one: Option<Prediction>,
    /// Edge-deletion sensitivity (`None` when `direction` is uncalled).
    pub rung3: Option<Counterfactual>,
    /// Labeled hypothetical blockade prediction when `direction` is uncalled.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hypothetical_if_blocked: Option<Prediction>,
    /// Labeled hypothetical activation prediction when `direction` is uncalled.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hypothetical_if_activated: Option<Prediction>,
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
    /// None when no target can reach the readout. Drug context remains available.
    pub path: Option<PathResult>,
    #[serde(default)]
    pub evidence_notes: std::collections::BTreeMap<String, String>,
    /// A caller's hypothetical never changes the filed direct action.
    pub direct_direction_override: Option<i8>,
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
    let path = queries::q1_path(conn, drug, readout)?;
    if path
        .as_ref()
        .is_some_and(|p| p.papers.iter().any(String::is_empty))
    {
        return Err("a hop on the shortest path has no paper reference".into());
    }
    let (brakes, feedback_loops) = match &path {
        Some(p) => queries::q2_pushback_for_path(conn, p, queries::FEEDBACK_MAX_HOPS)?,
        None => (vec![], vec![]),
    };
    let (brakes_landing_on_path, outbound_inhibits) = brakes
        .iter()
        .cloned()
        .partition(|b| path.as_ref().is_some_and(|p| p.hops.contains(&b.to_gene)));
    let papers = path
        .iter()
        .flat_map(|p| &p.papers)
        .chain(brakes.iter().map(|b| &b.paper))
        .chain(feedback_loops.iter().flat_map(|f| &f.return_papers));
    let evidence_notes = papers
        .filter_map(|paper| {
            queries::evidence_note(paper).map(|note| (paper.clone(), note.to_owned()))
        })
        .collect();

    // --- Q3: claim check (only for explicit caller-supplied `--through` genes) ---
    let targets = if opts.through.is_empty() {
        vec![]
    } else {
        queries::drug_targets(conn, drug)?
    };
    let mut claims = Vec::new();
    for through in &opts.through {
        let (verdict, detail) =
            queries::check_conduit(adj, &targets, path.as_ref(), readout, through)?;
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
            witness: detail.witness,
            written_back,
        });
    }

    // --- Sign propagation & edge-deletion sensitivity (skipped for 0-hop direct targets) ---
    let (direct_action_sign, ladder) = if let Some(path) = &path {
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

        if path.is_direct() {
            let ds = inferred_sign.unwrap_or(0);
            (Some(ds), None)
        } else {
            let (direction, direction_source) = match opts.direction {
                Some(d) => (Some(d), DirectionSource::UserOverride),
                None => match inferred_sign {
                    Some(s) => (Some(s), DirectionSource::InferredFromAction),
                    None if conflicting_target_actions => {
                        (None, DirectionSource::UncalledConflictingActions)
                    }
                    None => (None, DirectionSource::UncalledUnknownAction),
                },
            };
            let direction_inferred = direction_source == DirectionSource::InferredFromAction;
            let direction_overridden = direction_source == DirectionSource::UserOverride;
            let horizon = path.hop_count() + queries::SLACK;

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

            let (rung2, rung2_plus_one, rung3, hyp_block, hyp_act) = match direction {
                Some(dir) => {
                    let r2 = ladder::rung2_predict(adj, &target, dir, readout, horizon);
                    let r2_plus = ladder::rung2_predict(adj, &target, dir, readout, horizon + 1);
                    let r3 = remove_pair.map(|(from, to)| {
                        ladder::rung3_counterfactual(
                            adj,
                            &target,
                            dir,
                            readout,
                            (&from, &to),
                            horizon,
                        )
                    });
                    (Some(r2), Some(r2_plus), r3, None, None)
                }
                None => {
                    // Unknown or conflicting action without user override: do NOT silently
                    // assume blockade; expose two explicitly labeled hypotheticals instead.
                    let hb = ladder::rung2_predict(adj, &target, -1, readout, horizon);
                    let ha = ladder::rung2_predict(adj, &target, 1, readout, horizon);
                    (None, None, None, Some(hb), Some(ha))
                }
            };

            (
                None,
                Some(LadderReport {
                    target,
                    direction,
                    direction_source,
                    direction_inferred,
                    direction_overridden,
                    conflicting_target_actions,
                    horizon,
                    rung2,
                    rung2_plus_one,
                    rung3,
                    hypothetical_if_blocked: hyp_block,
                    hypothetical_if_activated: hyp_act,
                }),
            )
        }
    } else {
        (None, None)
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
        evidence_notes,
        direct_direction_override: direct_action_sign.and(opts.direction),
        direct_action_sign,
        ladder,
        disclaimer: crate::DISCLAIMER.to_string(),
    })
}
