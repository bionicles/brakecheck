//! Qualitative sign propagation and edge-deletion sensitivity analysis
//! (inspired by Pearl's intervention and counterfactual rungs) over the
//! signed gene network loaded directly from Relate (or from an edge file
//! for standalone tests).
//!
//! - **Sign propagation (`rung2_predict`)** — perturb a node up (`+1`)
//!   or down (`-1`) and multiply edge signs along all simple signed paths
//!   to the readout within `max_hops`. If all paths agree, that is the
//!   prediction; if paths disagree, the answer is `ambiguous`.
//! - **Edge-deletion sensitivity (`rung3_counterfactual`)** — re-run
//!   sign propagation with one edge virtually removed to test whether the
//!   prediction depends on a single link or is carried by backup routes.
//! - **Inverse pre-image (`preimage`)** — walk the reversed graph out of
//!   a readout to find every gene that can reach it along simple signed
//!   paths, deterministically ordered across runs, recording shortest
//!   witnesses per sign and the hop margin to the nearest opposing route.

use std::collections::{BTreeMap, HashMap, HashSet, VecDeque};
use std::path::Path;

use relate::Connection;
use serde::{Deserialize, Serialize};

use crate::omnipath::EdgeFile;
use crate::store::{rows_as_maps, value_as_int, value_as_str};
use crate::Result;

/// Default maximum path length in hops.
pub const MAX_HOPS: usize = 6;

/// Signed adjacency: `gene -> [(target, +1/-1, paper)]`.
pub type Adj = HashMap<String, Vec<(String, i8, String)>>;

/// Edge curation weight map: `(source, target, sign) -> independent OmniPath source count`.
pub type EdgeWeights = HashMap<(String, String, i8), usize>;

/// Build the signed adjacency from the filed edge file.
pub fn load_graph(path: &Path) -> Result<Adj> {
    Ok(graph_from_file(&EdgeFile::load(path)?))
}

/// Build the signed adjacency from an already-loaded edge file.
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

/// Build curation weights `(source, target, sign) -> source_count` from an `EdgeFile`.
pub fn weights_from_file(file: &EdgeFile) -> EdgeWeights {
    let mut w = HashMap::with_capacity(file.edges.len());
    for e in &file.edges {
        let sign: i8 = if e.sign == "ACTIVATES" { 1 } else { -1 };
        w.insert(
            (e.source.clone(), e.target.clone(), sign),
            e.sources.len().max(1),
        );
    }
    w
}

/// Load the signed gene network AND per-edge independent source counts
/// directly from the Relate store via one ordered Cypher query.
///
/// Edges per node are ordered deterministically by `(target, sign, paper)`
/// so traversals and witnesses are 100% reproducible across processes.
pub fn load_graph_from_store(conn: &mut Connection) -> Result<(Adj, EdgeWeights)> {
    let res = conn.query(
        "MATCH (a:Gene)-[r:ACTIVATES|INHIBITS]->(b:Gene) \
         RETURN a.symbol AS src, type(r) AS sign, b.symbol AS dst, \
                r.paper AS paper, r.source_count AS sc \
         ORDER BY src, dst, sign",
    )?;
    let mut adj: Adj = HashMap::new();
    let mut weights: EdgeWeights = HashMap::new();
    for row in rows_as_maps(&res) {
        let Some(src) = row.get("src").and_then(value_as_str) else {
            continue;
        };
        let Some(dst) = row.get("dst").and_then(value_as_str) else {
            continue;
        };
        let Some(sign_str) = row.get("sign").and_then(value_as_str) else {
            continue;
        };
        let sign: i8 = if sign_str == "ACTIVATES" { 1 } else { -1 };
        let paper = row
            .get("paper")
            .and_then(value_as_str)
            .unwrap_or("")
            .to_string();
        let sc = row
            .get("sc")
            .and_then(value_as_int)
            .map(|n| n.max(1) as usize)
            .unwrap_or(1);
        adj.entry(src.to_string())
            .or_default()
            .push((dst.to_string(), sign, paper));
        weights.insert((src.to_string(), dst.to_string(), sign), sc);
    }
    Ok((adj, weights))
}

/// One shortest witness path for a sign: `(gene, edge sign, paper)` per
/// hop, starting with the first hop's target gene.
pub type Witness = Vec<(String, i8, String)>;

/// One BFS state: a gene plus the accumulated sign product of the
/// path that reached it.
type State = (String, i8);

/// `parent[state] = (node one step closer to the origin, that node's
/// sign, the edge sign of the step, its paper)`; the origin's parent
/// is `None`.
type ParentMap = HashMap<State, Option<(String, i8, i8, String)>>;

/// True if `candidate` already appears on the ancestor chain ending at
/// `state`, guaranteeing every discovered witness is a simple path
/// (no repeated vertices like `TBK1 -> RIPK1 -> TBK1`).
fn on_ancestor_chain(parent: &ParentMap, start: &State, candidate: &str) -> bool {
    if start.0 == candidate {
        return true;
    }
    let mut cur = start;
    while let Some(Some((prev_node, prev_sign, _, _))) = parent.get(cur) {
        if prev_node == candidate {
            return true;
        }
        cur = match parent.get_key_value(&(prev_node.clone(), *prev_sign)) {
            Some((k, _)) => k,
            None => break,
        };
    }
    false
}

/// Deterministic simple-path breadth-first search over `(node, sign)`
/// states out of `origin` (starting sign `direction`), up to `max_hops`,
/// optionally skipping a single directed edge `skip_edge` without cloning
/// the graph.
fn sign_bfs(
    adj: &Adj,
    origin: &str,
    direction: i8,
    max_hops: usize,
    skip_edge: Option<(&str, &str)>,
) -> ParentMap {
    let mut parent: ParentMap = HashMap::new();
    let start_state: State = (origin.to_string(), direction);
    parent.insert(start_state.clone(), None);
    let mut seen: HashSet<State> = HashSet::new();
    seen.insert(start_state);
    let mut frontier: VecDeque<(String, i8, usize)> = VecDeque::new();
    frontier.push_back((origin.to_string(), direction, 0));

    while let Some((node, sign, hops)) = frontier.pop_front() {
        if hops >= max_hops {
            continue;
        }
        if let Some(outs) = adj.get(&node) {
            let cur_state = (node.clone(), sign);
            for (target, edge_sign, paper) in outs {
                if let Some((skip_from, skip_to)) = skip_edge {
                    if node == skip_from && target == skip_to {
                        continue;
                    }
                }
                let new_sign = sign * edge_sign;
                let state: State = (target.clone(), new_sign);
                if seen.contains(&state) {
                    continue;
                }
                // Enforce simple paths (no vertex revisited along the witness).
                if on_ancestor_chain(&parent, &cur_state, target) {
                    continue;
                }
                seen.insert(state.clone());
                parent.insert(state, Some((node.clone(), sign, *edge_sign, paper.clone())));
                frontier.push_back((target.clone(), new_sign, hops + 1));
            }
        }
    }
    parent
}

/// All signs by which `start` (set to `direction`) can reach
/// `readout` within `max_hops` along simple paths, with one shortest
/// witness path per sign.
fn reachable_signs(
    adj: &Adj,
    start: &str,
    direction: i8,
    readout: &str,
    max_hops: usize,
    skip_edge: Option<(&str, &str)>,
) -> (HashSet<i8>, BTreeMap<i8, Witness>) {
    let parent = sign_bfs(adj, start, direction, max_hops, skip_edge);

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
        while let Some(Some((prev_node, prev_sign, edge_sign, paper))) = parent.get(&state).cloned()
        {
            path.push((state.0.clone(), edge_sign, paper));
            state = (prev_node, prev_sign);
        }
        path.reverse();
        witnesses.insert(*sign, path);
    }
    (signs, witnesses)
}

/// A sign-propagation prediction.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Prediction {
    /// "up" / "down" / "ambiguous" / "no path"
    pub prediction: String,
    /// Reachable signs, sorted.
    pub signs: Vec<i8>,
    /// One shortest simple-path witness per sign.
    pub witnesses: BTreeMap<i8, Witness>,
}

fn predict_inner(
    adj: &Adj,
    node: &str,
    direction: i8,
    readout: &str,
    max_hops: usize,
    skip_edge: Option<(&str, &str)>,
) -> Prediction {
    let (signs, witnesses) = reachable_signs(adj, node, direction, readout, max_hops, skip_edge);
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
    Prediction {
        prediction,
        signs: sorted,
        witnesses,
    }
}

/// Perturb `node` to `direction` (`+1` up, `-1` down) and predict
/// `readout` within `max_hops` by qualitative sign propagation.
pub fn rung2_predict(
    adj: &Adj,
    node: &str,
    direction: i8,
    readout: &str,
    max_hops: usize,
) -> Prediction {
    predict_inner(adj, node, direction, readout, max_hops, None)
}

/// An edge-deletion sensitivity result.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Counterfactual {
    pub before: Prediction,
    pub after: Prediction,
    pub removed_edge: (String, String),
    /// "path vanishes" / "prediction flips" / "ambiguity resolves" /
    /// "ambiguity appears" / "unchanged"
    pub verdict: String,
}

/// Re-run sign propagation with edge `remove` = `(from, to)`
/// virtually deleted during traversal (never mutates `adj` or the store).
pub fn rung3_counterfactual(
    adj: &Adj,
    node: &str,
    direction: i8,
    readout: &str,
    remove: (&str, &str),
    max_hops: usize,
) -> Counterfactual {
    let before = predict_inner(adj, node, direction, readout, max_hops, None);
    let after = predict_inner(adj, node, direction, readout, max_hops, Some(remove));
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

/// A witness as a readable chain of genes: `start -> ... -> readout`.
pub fn format_witness(start: &str, witness: &Witness) -> String {
    let mut genes = vec![start.to_string()];
    genes.extend(witness.iter().map(|(g, _, _)| g.clone()));
    genes.join(" -> ")
}

/// A witness formatted with per-hop edge signs: `->` for ACTIVATES (+1)
/// and `-|` for INHIBITS (-1), e.g. `IL4R -> IRS1 -| PTPN1 -| STAT6`.
pub fn format_signed_witness(start: &str, witness: &Witness) -> String {
    let mut out = start.to_string();
    for (gene, sign, _) in witness {
        let arrow = if *sign < 0 { "-|" } else { "->" };
        out.push_str(&format!(" {arrow} {gene}"));
    }
    out
}

/// Minimum independent OmniPath source count along a witness path
/// (weakest-link curation strength). Returns `1` if `weights` is empty
/// or the witness is empty (direct 0-hop).
pub fn witness_min_sources(start: &str, witness: &Witness, weights: &EdgeWeights) -> usize {
    if witness.is_empty() || weights.is_empty() {
        return 1;
    }
    let mut from = start;
    let mut min_sc = usize::MAX;
    for (to, sign, _) in witness {
        let sc = weights
            .get(&(from.to_string(), to.clone(), *sign))
            .copied()
            .unwrap_or(1);
        if sc < min_sc {
            min_sc = sc;
        }
        from = to.as_str();
    }
    if min_sc == usize::MAX {
        1
    } else {
        min_sc
    }
}

/// The graph with every edge flipped, sorted deterministically by
/// `(source, sign, paper)` so BFS tie-breaking and witness paths are
/// 100% reproducible across processes.
pub fn reverse_adj(adj: &Adj) -> Adj {
    let mut radj: Adj = HashMap::new();
    for (src, outs) in adj {
        for (target, sign, paper) in outs {
            radj.entry(target.clone())
                .or_default()
                .push((src.clone(), *sign, paper.clone()));
        }
    }
    for edges in radj.values_mut() {
        edges.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)).then(a.2.cmp(&b.2)));
    }
    radj
}

/// One gene in a readout's pre-image.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Influence {
    pub gene: String,
    /// Net signs of the gene's paths to the readout, sorted:
    /// `[1]` activates only, `[-1]` inhibits only, `[-1, 1]` both.
    pub signs: Vec<i8>,
    /// Shortest distance in hops, over all signs.
    pub distance: usize,
    /// One shortest simple-path witness per sign, in `Witness` form:
    /// format with `format_witness(gene, w)` to print `gene -> ... -> readout`.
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

    /// Shortest-horizon summary: `(dominant_sign, shortest_dist, opposing_dist)`.
    /// Returns `None` if both `+1` and `-1` tie at the exact same shortest distance.
    pub fn dominant_sign(&self) -> Option<(i8, usize, Option<usize>)> {
        let d_pos = self.witnesses.get(&1).map(Vec::len);
        let d_neg = self.witnesses.get(&-1).map(Vec::len);
        match (d_pos, d_neg) {
            (Some(p), None) => Some((1, p, None)),
            (None, Some(n)) => Some((-1, n, None)),
            (Some(p), Some(n)) if p < n => Some((1, p, Some(n))),
            (Some(p), Some(n)) if n < p => Some((-1, n, Some(p))),
            _ => None, // tied at same shortest distance
        }
    }
}

/// The pre-image of one readout: every gene that can reach it.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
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
/// simple signed edges within `max_hops`, the net sign(s) of its routes,
/// its shortest distance, and one deterministic shortest simple-path
/// witness per sign.
pub fn preimage(adj: &Adj, readout: &str, max_hops: usize) -> Preimage {
    let radj = reverse_adj(adj);
    let parent = sign_bfs(&radj, readout, 1, max_hops, None);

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
            Influence {
                gene,
                signs,
                distance,
                witnesses,
            },
        );
    }
    Preimage {
        readout: readout.to_string(),
        genes,
    }
}
