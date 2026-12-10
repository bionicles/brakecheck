//! Ladder layer (port of ladder.py): Pearl's ladder of causation on
//! the signed public graph, computed over `data/edges.json` so the
//! counterfactual can delete an edge without touching the store.
//!
//! Rung 1 (seeing) is Q1–Q3 in `queries`. This module adds:
//!
//! Rung 2 (doing) — set a node up (+1) or down (−1) and predict the
//! readout's direction: multiply the signs along every path from the
//! node to the readout. If every path agrees, that is the prediction.
//! If paths disagree, the answer is AMBIGUOUS and we say so. Sign
//! prediction is only sound on the monotone fragment, and this
//! literature graph is not monotone everywhere, so ambiguity is a
//! result, not a failure.
//!
//! Rung 3 (imagining) — re-run the same prediction with one edge
//! removed. If the prediction flips, the path vanishes, or an
//! ambiguity resolves, the removed edge was load-bearing for the
//! claim. The edge is removed from an in-memory copy only; the
//! store is never modified.
//!
//! These are predictions from the published graph, not clinical
//! claims. A +1 means "the graph says this readout goes up", nothing
//! about a patient.

use std::collections::{BTreeMap, HashMap, HashSet, VecDeque};
use std::path::Path;

use crate::omnipath::EdgeFile;
use crate::Result;

/// Paths longer than this are detours, not mechanisms (see the SLACK
/// rule in `queries`: near-shortest routes decide).
pub const MAX_HOPS: usize = 6;

/// Signed adjacency: gene -> [(target, +1/-1, paper)] in edge-file order.
pub type Adj = HashMap<String, Vec<(String, i8, String)>>;

/// Build the signed adjacency from the filed edge file.
pub fn load_graph(path: &Path) -> Result<Adj> {
    let file = EdgeFile::load(path)?;
    let mut adj: Adj = HashMap::new();
    for e in &file.edges {
        let sign: i8 = if e.sign == "ACTIVATES" { 1 } else { -1 };
        adj.entry(e.source.clone())
            .or_default()
            .push((e.target.clone(), sign, e.paper.clone()));
    }
    Ok(adj)
}

/// One shortest witness path for a sign: (gene, edge sign, paper) per
/// hop, starting with the first hop's target gene.
pub type Witness = Vec<(String, i8, String)>;

/// All signs by which `start` (set to `direction`) can reach
/// `readout` within max_hops, with one shortest witness path per sign.
///
/// Breadth-first over (node, sign) states: a state is new only the
/// first time that node is reached with that sign, so the search
/// stays small even on a 70k-edge graph and every witness is a
/// shortest path for its sign. Mirrors ladder.py's _reachable_signs
/// step for step, including queue order, so witnesses match.
fn reachable_signs(
    adj: &Adj,
    start: &str,
    direction: i8,
    readout: &str,
    max_hops: usize,
) -> (HashSet<i8>, BTreeMap<i8, Witness>) {
    type State = (String, i8);
    // parent[state] = (prev_node, prev_sign, edge_sign, paper)
    let mut parent: HashMap<State, Option<(String, i8, i8, String)>> = HashMap::new();
    let start_state: State = (start.to_string(), direction);
    parent.insert(start_state.clone(), None);
    let mut seen: HashSet<State> = HashSet::new();
    seen.insert(start_state.clone());
    let mut frontier: VecDeque<(String, i8, usize)> = VecDeque::new();
    frontier.push_back((start.to_string(), direction, 0));

    while let Some((node, sign, hops)) = frontier.pop_front() {
        if hops >= max_hops {
            continue;
        }
        if let Some(outs) = adj.get(&node) {
            for (target, edge_sign, paper) in outs {
                let new_sign = sign * edge_sign;
                let state: State = (target.clone(), new_sign);
                if !seen.contains(&state) {
                    seen.insert(state.clone());
                    parent.insert(
                        state,
                        Some((node.clone(), sign, *edge_sign, paper.clone())),
                    );
                    frontier.push_back((target.clone(), new_sign, hops + 1));
                }
            }
        }
    }

    let mut signs: HashSet<i8> = HashSet::new();
    for (node, sign) in &seen {
        if node == readout {
            signs.insert(*sign);
        }
    }
    let mut witnesses: BTreeMap<i8, Witness> = BTreeMap::new();
    for sign in &signs {
        let mut path: Witness = Vec::new();
        let mut state: State = (readout.to_string(), *sign);
        while let Some(Some((prev_node, prev_sign, edge_sign, paper))) =
            parent.get(&state).cloned()
        {
            path.push((state.0.clone(), edge_sign, paper));
            state = (prev_node, prev_sign);
        }
        path.reverse();
        witnesses.insert(*sign, path);
    }
    (signs, witnesses)
}

/// A rung-2 prediction.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Prediction {
    /// "up" / "down" / "ambiguous" / "no path"
    pub prediction: String,
    /// Reachable signs, sorted.
    pub signs: Vec<i8>,
    /// One shortest witness path per sign.
    pub witnesses: BTreeMap<i8, Witness>,
}

/// Rung 2: set `node` to `direction` (+1 up, −1 down), predict
/// `readout` within `max_hops`.
pub fn rung2_predict(
    adj: &Adj,
    node: &str,
    direction: i8,
    readout: &str,
    max_hops: usize,
) -> Prediction {
    let (signs, witnesses) = reachable_signs(adj, node, direction, readout, max_hops);
    let prediction = if signs.is_empty() {
        "no path"
    } else if signs == HashSet::from([1]) {
        "up"
    } else if signs == HashSet::from([-1]) {
        "down"
    } else {
        "ambiguous"
    }
    .to_string();
    let mut sorted: Vec<i8> = signs.into_iter().collect();
    sorted.sort_unstable();
    Prediction { prediction, signs: sorted, witnesses }
}

/// A rung-3 counterfactual result.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Counterfactual {
    pub before: Prediction,
    pub after: Prediction,
    pub removed_edge: (String, String),
    /// "path vanishes" / "prediction flips" / "ambiguity resolves" /
    /// "ambiguity appears" / "unchanged"
    pub verdict: String,
}

/// Rung 3: the rung-2 prediction with edge `remove` = (from, to)
/// deleted from an in-memory copy of the graph.
pub fn rung3_counterfactual(
    adj: &Adj,
    node: &str,
    direction: i8,
    readout: &str,
    remove: (&str, &str),
    max_hops: usize,
) -> Counterfactual {
    let before = rung2_predict(adj, node, direction, readout, max_hops);
    let mut pruned: Adj = HashMap::with_capacity(adj.len());
    for (src, outs) in adj {
        let kept: Vec<(String, i8, String)> = outs
            .iter()
            .filter(|(t, _, _)| (src.as_str(), t.as_str()) != remove)
            .cloned()
            .collect();
        pruned.insert(src.clone(), kept);
    }
    let after = rung2_predict(&pruned, node, direction, readout, max_hops);
    let (b, a) = (before.prediction.as_str(), after.prediction.as_str());
    let verdict = if b != "no path" && a == "no path" {
        "path vanishes"
    } else if (b == "up" && a == "down") || (b == "down" && a == "up") {
        "prediction flips"
    } else if b == "ambiguous" && (a == "up" || a == "down") {
        "ambiguity resolves"
    } else if (b == "up" || b == "down") && a == "ambiguous" {
        "ambiguity appears"
    } else {
        "unchanged"
    }
    .to_string();
    Counterfactual {
        before,
        after,
        removed_edge: (remove.0.to_string(), remove.1.to_string()),
        verdict,
    }
}

/// A witness as a readable chain of genes: start -> ... -> readout.
pub fn format_witness(start: &str, witness: &Witness) -> String {
    let mut genes = vec![start.to_string()];
    genes.extend(witness.iter().map(|(g, _, _)| g.clone()));
    genes.join(" -> ")
}
