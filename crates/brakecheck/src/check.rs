//! High-level library API for running a complete BrakeCheck
//! analysis (Q1 path, Q2 pushback, Q3 claim verification with
//! optional transactional write-back, Pearl's rungs 2 & 3, and
//! Open Targets drug safety warnings) in one structured call.
//!
//! All output types implement `serde::Serialize` and
//! `serde::Deserialize` so Rust applications, HTTP services, MCP
//! servers, and CLI `--json` callers can consume them directly.

use relate::Connection;
use serde::{Deserialize, Serialize};

use crate::ladder::{self, Adj, Counterfactual, Prediction};
use crate::queries::{self, Brake, DrugTargetAction, PathResult, Verdict};
use crate::report::action_sign;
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
    /// `<gene>` to reach `<readout>`"). When empty, checks the first
    /// intermediate gene on the Q1 path (if the path has >= 2 hops),
    /// plus `"GATA3"` as the filed counterexample for DUPILUMAB / STAT6.
    pub through: Vec<String>,
    /// Optional edge `(from, to)` to delete in Rung 3 counterfactual.
    /// Defaults to the final hop of the Q1 path when `None`.
    pub remove_edge: Option<(String, String)>,
    /// Persist Q3 verdicts back into Relate as `(:Claim)` nodes linked
    /// to `(:Drug)` and evidence `(:Paper)` nodes.
    pub write_back: bool,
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
    /// `None` = `--no-write` / `write_back: false`.
    pub written_back: Option<bool>,
}

/// Rung 2 (intervention) + horizon sensitivity + Rung 3 (counterfactual).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct LadderReport {
    pub target: String,
    pub direction: i8,
    pub direction_inferred: bool,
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
    pub indications: Vec<(String, String)>,
    pub target_actions: Vec<DrugTargetAction>,
    pub warnings: Vec<DrugWarning>,
    pub path: PathResult,
    pub brakes: Vec<Brake>,
    pub brakes_landing_on_path: Vec<Brake>,
    pub feedback_loops: Vec<(String, String)>,
    pub claims: Vec<ClaimCheckReport>,
    pub ladder: LadderReport,
    pub disclaimer: String,
}

/// Run the full BrakeCheck pipeline (Q1 + Q2 + Q3 + Ladder + safety
/// warnings) for one canonical `(drug, readout)` pair.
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
    let warnings = warnings_map
        .map(|wm| wm.warnings_for_ids(&drug_ids))
        .unwrap_or_default();

    // --- Q1: shortest signed path across all targets of this drug ---
    let path = queries::q1_path(conn, drug, readout)?
        .ok_or_else(|| format!("no signed path found from any target of {drug} to {readout}"))?;
    if !path.papers.iter().all(|p| !p.is_empty()) {
        return Err("a hop on the shortest path has no paper reference".into());
    }

    // --- Q2: pushback (INHIBITS edges touching path + feedback loops) ---
    let (brakes, feedback_loops) = queries::q2_pushback(conn, &path.hops)?;
    let brakes_landing_on_path: Vec<Brake> = brakes
        .iter()
        .filter(|b| path.hops.contains(&b.to_gene))
        .cloned()
        .collect();

    // --- Q3: claim check ---
    // Determine which conduit genes to check:
    // - Caller-specified `--through` genes, if any;
    // - Else, for paths with >= 2 hops (at least one intermediate gene),
    //   verify the first intermediate gene `path.hops[1]` (plus `"GATA3"`
    //   as the filed counterexample for DUPILUMAB / STAT6);
    // - For 0-hop (direct target) or 1-hop (direct edge) paths with no
    //   intermediate gene and no caller `--through`, Q3 records no
    //   intermediate conduit claims rather than crashing on self-paths.
    let mut claims_to_check: Vec<(String, Option<Verdict>)> = Vec::new();
    if !opts.through.is_empty() {
        for gene in &opts.through {
            claims_to_check.push((gene.clone(), None));
        }
    } else if path.hops.len() >= 3 {
        claims_to_check.push((path.hops[1].clone(), Some(Verdict::Supported)));
        if (drug.as_str(), readout.as_str()) == ("DUPILUMAB", "STAT6") {
            claims_to_check.push(("GATA3".to_string(), Some(Verdict::Contradicted)));
        }
    }

    let mut claims = Vec::new();
    for (through, expected_verdict) in claims_to_check {
        let (verdict, detail) = queries::q3_claim_check(conn, drug, readout, &through)?;
        if let Some(expected) = expected_verdict {
            if verdict != expected {
                return Err(format!(
                    "claim through {through} gave {verdict}, expected {expected}"
                )
                .into());
            }
        }
        let text = queries::claim_text(drug, readout, &through);
        let written_back = if opts.write_back {
            let (_t, _recorded, created) =
                queries::record_claim(conn, drug, readout, &through, verdict)?;
            Some(created)
        } else {
            None
        };
        claims.push(ClaimCheckReport {
            text,
            through,
            verdict,
            direct_hops: detail.direct_hops,
            through_hops: detail.through_hops,
            written_back,
        });
    }

    // --- Ladder: rungs 2 and 3 on the Q1 path's actual target (`path.hops[0]`) ---
    let target = path
        .hops
        .first()
        .cloned()
        .ok_or_else(|| format!("drug {drug} returned an empty path"))?;

    let (direction, direction_inferred) = match opts.direction {
        Some(d) => (d, false),
        None => {
            // Infer from the Open Targets action on this target; default to -1 if unknown.
            let inferred = target_actions
                .iter()
                .find(|a| a.target == target)
                .map(|a| action_sign(a.action.as_deref()))
                .filter(|&s| s != 0);
            match inferred {
                Some(s) => (s, true),
                None => (-1, false),
            }
        }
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

    Ok(CheckReport {
        drug: drug.clone(),
        drug_ids,
        readout: readout.clone(),
        indications,
        target_actions,
        warnings,
        path,
        brakes,
        brakes_landing_on_path,
        feedback_loops,
        claims,
        ladder: LadderReport {
            target,
            direction,
            direction_inferred,
            horizon,
            rung2,
            rung2_plus_one,
            rung3,
        },
        disclaimer: crate::DISCLAIMER.to_string(),
    })
}
