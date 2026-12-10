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
//! The same BFS also answers the inverse problem (`preimage`):
//! walk the reversed graph out of a readout and every gene reached
//! is a gene that can influence the readout, with the net sign of
//! its shortest routes. The `influence` command reports that set.
//!
//! On the wording of results, see the one shared line in
//! `crate::DISCLAIMER`. A +1 means "the graph says this readout
//! goes up", nothing about a patient.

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
    Ok(graph_from_file(&EdgeFile::load(path)?))
}

/// Build the signed adjacency from an already-loaded edge file
/// (so a caller that also needs the file's counts loads it once).
pub fn graph_from_file(file: &EdgeFile) -> Adj {
    let mut adj: Adj = HashMap::new();
    for e in &file.edges {
        let sign: i8 = if e.sign == "ACTIVATES" { 1 } else { -1 };
        adj.entry(e.source.clone())
            .or_default()
            .push((e.target.clone(), sign, e.paper.clone()));
    }
    adj
}

/// One shortest witness path for a sign: (gene, edge sign, paper) per
/// hop, starting with the first hop's target gene.
pub type Witness = Vec<(String, i8, String)>;

/// One BFS state: a gene plus the accumulated sign product of the
/// path that reached it.
type State = (String, i8);

/// parent[state] = (node one step closer to the origin, that node's
/// sign, the edge sign of the step, its paper); the origin's parent
/// is None.
type ParentMap = HashMap<State, Option<(String, i8, i8, String)>>;

/// The shared traversal: breadth-first over (node, sign) states out
/// of `origin` (starting sign `direction`), following `adj`, up to
/// `max_hops`. A state is new only the first time that node is
/// reached with that sign, so the search stays small even on a
/// 70k-edge graph and every parent chain is a shortest path for its
/// sign. Mirrors ladder.py's _reachable_signs step for step,
/// including queue order, so witnesses match. `reachable_signs`
/// runs it forward from a perturbed gene; `preimage` runs it on the
/// reversed graph out of a readout.
fn sign_bfs(adj: &Adj, origin: &str, direction: i8, max_hops: usize) -> ParentMap {
    let mut parent: ParentMap = HashMap::new();
    let start_state: State = (origin.to_string(), direction);
    parent.insert(start_state.clone(), None);
    let mut seen: HashSet<State> = HashSet::new();
    seen.insert(start_state.clone());
    let mut frontier: VecDeque<(String, i8, usize)> = VecDeque::new();
    frontier.push_back((origin.to_string(), direction, 0));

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
    parent
}

/// All signs by which `start` (set to `direction`) can reach
/// `readout` within max_hops, with one shortest witness path per sign.
fn reachable_signs(
    adj: &Adj,
    start: &str,
    direction: i8,
    readout: &str,
    max_hops: usize,
) -> (HashSet<i8>, BTreeMap<i8, Witness>) {
    let parent = sign_bfs(adj, start, direction, max_hops);

    let mut signs: HashSet<i8> = HashSet::new();
    for (node, sign) in parent.keys() {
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

/// The graph with every edge flipped. Edge signs are unchanged:
/// A -+-> B traversed backward is still a + step, because the net
/// sign of a path is the product of its edge signs in either
/// direction of travel.
pub fn reverse_adj(adj: &Adj) -> Adj {
    let mut radj: Adj = HashMap::new();
    for (src, outs) in adj {
        for (target, sign, paper) in outs {
            radj.entry(target.clone())
                .or_default()
                .push((src.clone(), *sign, paper.clone()));
        }
    }
    radj
}

/// One gene in a readout's pre-image.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Influence {
    pub gene: String,
    /// Net signs of the gene's paths to the readout, sorted:
    /// [1] activates only, [-1] inhibits only, [-1, 1] both.
    pub signs: Vec<i8>,
    /// Shortest distance in hops, over all signs.
    pub distance: usize,
    /// One shortest witness path per sign, in `Witness` form:
    /// format with `format_witness(gene, w)` to print the chain
    /// gene -> ... -> readout.
    pub witnesses: BTreeMap<i8, Witness>,
}

impl Influence {
    /// "activates only" / "inhibits only" / "both signs (ambiguous)".
    pub fn sign_class(&self) -> &'static str {
        match self.signs.as_slice() {
            [1] => "activates only",
            [-1] => "inhibits only",
            _ => "both signs (ambiguous)",
        }
    }
}

/// The pre-image of one readout: every gene that can reach it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Preimage {
    pub readout: String,
    /// Influences by gene symbol; the readout itself is excluded.
    pub genes: BTreeMap<String, Influence>,
}

/// Keep only the edges whose source AND target both pass `keep`
/// (the tissue filter: a route counts only when every gene on it
/// is expressed in the tissue). Sources left with no edges are
/// dropped.
pub fn filter_genes(adj: &Adj, keep: &dyn Fn(&str) -> bool) -> Adj {
    let mut out: Adj = HashMap::new();
    for (source, edges) in adj {
        if !keep(source) {
            continue;
        }
        let kept: Vec<(String, i8, String)> = edges
            .iter()
            .filter(|(target, _, _)| keep(target))
            .cloned()
            .collect();
        if !kept.is_empty() {
            out.insert(source.clone(), kept);
        }
    }
    out
}

/// The inverse problem: every gene that can reach `readout` along
/// signed edges within `max_hops`, the net sign(s) of its routes,
/// its shortest distance, and one shortest witness per sign.
///
/// Computed by running the ladder's (node, sign) BFS (`sign_bfs`)
/// on the reversed graph out of the readout with starting sign +1:
/// the accumulated sign at a gene is then the product of the edge
/// signs along the forward path from that gene to the readout, and
/// first-visit-per-state keeps each witness shortest for its sign,
/// exactly as in the forward direction.
pub fn preimage(adj: &Adj, readout: &str, max_hops: usize) -> Preimage {
    let radj = reverse_adj(adj);
    let parent = sign_bfs(&radj, readout, 1, max_hops);

    let mut signs_by_gene: BTreeMap<String, Vec<i8>> = BTreeMap::new();
    for (node, sign) in parent.keys() {
        if node != readout {
            signs_by_gene.entry(node.clone()).or_default().push(*sign);
        }
    }

    let mut genes: BTreeMap<String, Influence> = BTreeMap::new();
    for (gene, mut signs) in signs_by_gene {
        signs.sort_unstable();
        signs.dedup();
        let mut witnesses: BTreeMap<i8, Witness> = BTreeMap::new();
        for &sign in &signs {
            // Follow parents from (gene, sign) toward the readout.
            // Each step names the next gene on the forward path, so
            // the chain is already in forward order, gene first.
            let mut witness: Witness = Vec::new();
            let mut state: State = (gene.clone(), sign);
            while let Some(Some((next_node, next_sign, edge_sign, paper))) =
                parent.get(&state).cloned()
            {
                witness.push((next_node.clone(), edge_sign, paper));
                state = (next_node, next_sign);
            }
            witnesses.insert(sign, witness);
        }
        let distance = witnesses
            .values()
            .map(|w| w.len())
            .min()
            .expect("a reached gene has a witness");
        genes.insert(
            gene.clone(),
            Influence { gene, signs, distance, witnesses },
        );
    }
    Preimage { readout: readout.to_string(), genes }
}
