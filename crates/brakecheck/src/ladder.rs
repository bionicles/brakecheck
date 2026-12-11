//! Qualitative sign propagation, edge-deletion sensitivity, and exact
//! bounded simple-path inverse pre-image over the signed gene network
//! loaded directly from Relate (or from an edge file for standalone tests).
//!
//! Algorithm guarantee:
//! Both forward [`rung2_predict`] and inverse [`preimage`] use the same
//! canonicalized exact shortest-simple-path solver:
//! 1. Reverse walk BFS from the readout computes the exact minimum walk
//!    distance `walk_dist[(node, sign)]` (an admissible lower bound on any
//!    simple path of that sign).
//! 2. If the reconstructed shortest walk for `(node, sign)` has no repeated
//!    vertices, it is provably a shortest simple path.
//! 3. Only when the shortest walk repeats a vertex does the solver run
//!    exact iterative-deepening DFS (IDDFS) pruned by `walk_dist`, finding
//!    the exact minimum-length simple path (or proving none exists within
//!    `max_hops`).
//!
//! Consequently, forward and inverse searches always agree on reachable
//! signs and shortest distances, regardless of input edge ordering.

use std::collections::{BTreeMap, HashMap, HashSet, VecDeque};
use std::path::Path;

use relate::Connection;
use serde::{Deserialize, Serialize};

use crate::manifest::sha256_hex;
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

/// Canonical SHA-256 fingerprint of the actual analyzed signed graph
/// (sorted by `(source, target, sign, paper)`), independent of working
/// directory, HashMap iteration order, or external file paths.
pub fn fingerprint_graph(adj: &Adj) -> String {
    let mut edges: Vec<(&str, &str, i8, &str)> = Vec::new();
    for (src, outs) in adj {
        for (dst, sign, paper) in outs {
            edges.push((src.as_str(), dst.as_str(), *sign, paper.as_str()));
        }
    }
    edges.sort_unstable();
    let mut buf = Vec::with_capacity(edges.len() * 32);
    for (src, dst, sign, paper) in edges {
        buf.extend_from_slice(src.as_bytes());
        buf.push(b'\t');
        buf.extend_from_slice(if sign < 0 { b"-" } else { b"+" });
        buf.push(b'\t');
        buf.extend_from_slice(dst.as_bytes());
        buf.push(b'\t');
        buf.extend_from_slice(paper.as_bytes());
        buf.push(b'\n');
    }
    sha256_hex(&buf)
}

/// Load the signed gene network AND per-edge independent source counts
/// directly from the Relate store via one ordered Cypher query.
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

// ---------------------------------------------------------------------
// Compact canonical graph & exact bounded shortest simple-path solver
// ---------------------------------------------------------------------

#[derive(Clone)]
struct CompactEdge {
    to: usize,
    sign: i8,
    paper: String,
}

struct CompactGraph {
    names: Vec<String>,
    id_of: HashMap<String, usize>,
    fwd: Vec<Vec<CompactEdge>>,
    rev: Vec<Vec<CompactEdge>>,
}

impl CompactGraph {
    fn from_adj(adj: &Adj) -> Self {
        let mut name_set: HashSet<&str> = HashSet::new();
        for (src, outs) in adj {
            name_set.insert(src.as_str());
            for (dst, _, _) in outs {
                name_set.insert(dst.as_str());
            }
        }
        let mut names: Vec<String> = name_set.into_iter().map(str::to_string).collect();
        names.sort_unstable();
        let id_of: HashMap<String, usize> = names
            .iter()
            .enumerate()
            .map(|(i, s)| (s.clone(), i))
            .collect();
        let n = names.len();
        let mut fwd: Vec<Vec<CompactEdge>> = vec![Vec::new(); n];
        let mut rev: Vec<Vec<CompactEdge>> = vec![Vec::new(); n];

        for (src, outs) in adj {
            let u = id_of[src];
            for (dst, sign, paper) in outs {
                let v = id_of[dst];
                fwd[u].push(CompactEdge {
                    to: v,
                    sign: *sign,
                    paper: paper.clone(),
                });
                rev[v].push(CompactEdge {
                    to: u,
                    sign: *sign,
                    paper: paper.clone(),
                });
            }
        }
        // Sort canonically so traversal is 100% invariant to input edge order.
        for edges in &mut fwd {
            edges.sort_by(|a, b| {
                a.to.cmp(&b.to)
                    .then(a.sign.cmp(&b.sign))
                    .then(a.paper.cmp(&b.paper))
            });
        }
        for edges in &mut rev {
            edges.sort_by(|a, b| {
                a.to.cmp(&b.to)
                    .then(a.sign.cmp(&b.sign))
                    .then(a.paper.cmp(&b.paper))
            });
        }
        CompactGraph {
            names,
            id_of,
            fwd,
            rev,
        }
    }
}

#[inline]
fn sign_idx(sign: i8) -> usize {
    if sign > 0 {
        1
    } else {
        0
    }
}

/// Step in the reverse-walk parent table: moving forward from `u` takes edge
/// `u -> next_node` with `edge_sign` and `paper`, landing in `next_sign_idx`.
#[derive(Clone)]
struct WalkParent {
    next_node: usize,
    next_sign_idx: usize,
    edge_sign: i8,
    paper: String,
}

struct ReverseWalkBounds {
    /// `walk_dist[u * 2 + sign_idx(s)]` = minimum walk length from `u` to
    /// `readout` with net path sign `s` (not passing through `readout` early),
    /// or `u8::MAX` if `> max_hops`.
    dist: Vec<u8>,
    parent: Vec<Option<WalkParent>>,
}

/// Reverse walk BFS out of `readout_id` up to `max_hops`.
/// Computes an exact admissible lower bound on simple-path length to `readout_id`
/// for every `(node, sign)` pair, plus a shortest walk parent pointer.
fn reverse_walk_bfs(
    g: &CompactGraph,
    readout_id: usize,
    max_hops: usize,
    skip_edge: Option<(usize, usize)>,
) -> ReverseWalkBounds {
    let n_states = g.names.len() * 2;
    let mut dist = vec![u8::MAX; n_states];
    let mut parent: Vec<Option<WalkParent>> = vec![None; n_states];
    let mut queue: VecDeque<(usize, usize, u8)> = VecDeque::new();

    let start_sidx = sign_idx(1);
    dist[readout_id * 2 + start_sidx] = 0;
    queue.push_back((readout_id, start_sidx, 0));

    while let Some((cur, cur_sidx, d)) = queue.pop_front() {
        if (d as usize) >= max_hops || d == u8::MAX - 1 {
            continue;
        }
        // Simple paths ending at `readout_id` never visit `readout_id` earlier,
        // so do not expand further backward through `readout_id` once d > 0.
        if cur == readout_id && d > 0 {
            continue;
        }
        let cur_sign: i8 = if cur_sidx == 1 { 1 } else { -1 };
        for edge in &g.rev[cur] {
            let prev = edge.to;
            // Forward edge is `prev -> cur`.
            if let Some((sf, st)) = skip_edge {
                if prev == sf && cur == st {
                    continue;
                }
            }
            let new_sign = cur_sign * edge.sign;
            let new_sidx = sign_idx(new_sign);
            let slot = prev * 2 + new_sidx;
            if dist[slot] != u8::MAX {
                continue;
            }
            let nd = d + 1;
            dist[slot] = nd;
            parent[slot] = Some(WalkParent {
                next_node: cur,
                next_sign_idx: cur_sidx,
                edge_sign: edge.sign,
                paper: edge.paper.clone(),
            });
            queue.push_back((prev, new_sidx, nd));
        }
    }

    ReverseWalkBounds { dist, parent }
}

/// Attempt to reconstruct the shortest walk from `(start_id, target_sign)`
/// to `readout_id`. Returns `Some(witness)` iff that walk is already a simple
/// path (no repeated vertices), in which case it is provably a shortest simple
/// path.
fn try_reconstruct_simple_walk(
    g: &CompactGraph,
    bounds: &ReverseWalkBounds,
    start_id: usize,
    readout_id: usize,
    target_sign: i8,
) -> Option<Witness> {
    let mut visited_small: Vec<usize> = Vec::with_capacity(8);
    visited_small.push(start_id);
    let mut witness: Witness = Vec::new();

    let mut cur = start_id;
    let mut sidx = sign_idx(target_sign);
    while let Some(step) = &bounds.parent[cur * 2 + sidx] {
        if visited_small.contains(&step.next_node) {
            return None;
        }
        visited_small.push(step.next_node);
        witness.push((
            g.names[step.next_node].clone(),
            step.edge_sign,
            step.paper.clone(),
        ));
        cur = step.next_node;
        sidx = step.next_sign_idx;
        if cur == readout_id && sidx == sign_idx(1) {
            break;
        }
    }
    if cur == readout_id {
        Some(witness)
    } else {
        None
    }
}

/// Depth-limited exact simple-path DFS pruned by the admissible reverse-walk
/// lower bound `bounds.dist`.
#[allow(clippy::too_many_arguments)]
fn iddfs_simple_path(
    g: &CompactGraph,
    u: usize,
    cur_sign: i8,
    target_sign: i8,
    readout_id: usize,
    rem: usize,
    bounds: &ReverseWalkBounds,
    skip_edge: Option<(usize, usize)>,
    on_path: &mut [bool],
    stack: &mut Vec<(usize, i8, usize)>,
) -> bool {
    if rem == 0 {
        return u == readout_id && cur_sign == target_sign;
    }
    let need = target_sign * cur_sign;
    if (bounds.dist[u * 2 + sign_idx(need)] as usize) > rem {
        return false;
    }
    if rem == 1 {
        for (ei, edge) in g.fwd[u].iter().enumerate() {
            if edge.to != readout_id {
                continue;
            }
            if let Some((sf, st)) = skip_edge {
                if u == sf && edge.to == st {
                    continue;
                }
            }
            if cur_sign * edge.sign == target_sign {
                stack.push((edge.to, edge.sign, ei));
                return true;
            }
        }
        return false;
    }

    let next_rem = rem - 1;
    for (ei, edge) in g.fwd[u].iter().enumerate() {
        let v = edge.to;
        if v == readout_id || on_path[v] {
            continue;
        }
        if let Some((sf, st)) = skip_edge {
            if u == sf && v == st {
                continue;
            }
        }
        let next_sign = cur_sign * edge.sign;
        let next_need = target_sign * next_sign;
        if (bounds.dist[v * 2 + sign_idx(next_need)] as usize) > next_rem {
            continue;
        }
        on_path[v] = true;
        stack.push((v, edge.sign, ei));
        let hit = iddfs_simple_path(
            g,
            v,
            next_sign,
            target_sign,
            readout_id,
            next_rem,
            bounds,
            skip_edge,
            on_path,
            stack,
        );
        on_path[v] = false;
        if hit {
            return true;
        }
        stack.pop();
    }
    false
}

/// Find an exact shortest simple path from `start_id` to `readout_id` with net
/// path sign `target_sign` within `max_hops`, or `None` if no simple path exists.
#[allow(clippy::too_many_arguments)]
fn exact_shortest_simple_path(
    g: &CompactGraph,
    bounds: &ReverseWalkBounds,
    start_id: usize,
    readout_id: usize,
    target_sign: i8,
    max_hops: usize,
    skip_edge: Option<(usize, usize)>,
    on_path: &mut [bool],
) -> Option<Witness> {
    let lb = bounds.dist[start_id * 2 + sign_idx(target_sign)];
    if lb == u8::MAX || (lb as usize) > max_hops {
        return None;
    }
    // Fast path (~99%+ of pairs): shortest walk is already simple -> provably optimal!
    if let Some(simple_walk) =
        try_reconstruct_simple_walk(g, bounds, start_id, readout_id, target_sign)
    {
        return Some(simple_walk);
    }
    // Exact fallback: iterative deepening DFS from `lb..=max_hops` with admissible pruning.
    let mut stack: Vec<(usize, i8, usize)> = Vec::with_capacity(max_hops);
    on_path[start_id] = true;
    let mut found: Option<Witness> = None;
    for limit in (lb as usize)..=max_hops {
        stack.clear();
        if iddfs_simple_path(
            g,
            start_id,
            1,
            target_sign,
            readout_id,
            limit,
            bounds,
            skip_edge,
            on_path,
            &mut stack,
        ) {
            let mut witness: Witness = Vec::with_capacity(stack.len());
            let mut prev = start_id;
            for &(v, sign, ei) in &stack {
                let paper = g.fwd[prev][ei].paper.clone();
                witness.push((g.names[v].clone(), sign, paper));
                prev = v;
            }
            found = Some(witness);
            break;
        }
    }
    on_path[start_id] = false;
    found
}

/// All signs by which `start` (set to `direction`) can reach
/// `readout` within `max_hops` along exact shortest simple paths.
fn reachable_signs(
    adj: &Adj,
    start: &str,
    direction: i8,
    readout: &str,
    max_hops: usize,
    skip_edge: Option<(&str, &str)>,
) -> (HashSet<i8>, BTreeMap<i8, Witness>) {
    if start == readout {
        let mut signs = HashSet::new();
        signs.insert(direction);
        let mut witnesses = BTreeMap::new();
        witnesses.insert(direction, Vec::new());
        return (signs, witnesses);
    }

    let g = CompactGraph::from_adj(adj);
    let (Some(&start_id), Some(&readout_id)) = (g.id_of.get(start), g.id_of.get(readout)) else {
        return (HashSet::new(), BTreeMap::new());
    };
    let skip_ids = skip_edge.and_then(|(sf, st)| Some((*g.id_of.get(sf)?, *g.id_of.get(st)?)));
    let bounds = reverse_walk_bfs(&g, readout_id, max_hops, skip_ids);
    let mut on_path = vec![false; g.names.len()];

    let mut signs: HashSet<i8> = HashSet::new();
    let mut witnesses: BTreeMap<i8, Witness> = BTreeMap::new();
    for path_sign in [-1i8, 1i8] {
        if let Some(w) = exact_shortest_simple_path(
            &g,
            &bounds,
            start_id,
            readout_id,
            path_sign,
            max_hops,
            skip_ids,
            &mut on_path,
        ) {
            let net = direction * path_sign;
            signs.insert(net);
            witnesses.insert(net, w);
        }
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
/// `readout` within `max_hops` by exact bounded simple-path sign propagation.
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
    /// Whether at least one directed signed edge `removed_edge.0 -> removed_edge.1`
    /// actually existed in the analyzed network.
    pub edge_existed: bool,
    /// "path vanishes" / "prediction flips" / "ambiguity resolves" /
    /// "ambiguity appears" / "unchanged" / "edge_not_found"
    pub verdict: String,
}

/// Re-run sign propagation with edge `remove` = `(from, to)`
/// virtually deleted during traversal (never mutates `adj` or the store).
/// If no directed edge `from -> to` exists in `adj`, reports
/// `verdict = "edge_not_found"` and `edge_existed = false` rather than
/// falsely claiming `"unchanged"` with a backup route.
pub fn rung3_counterfactual(
    adj: &Adj,
    node: &str,
    direction: i8,
    readout: &str,
    remove: (&str, &str),
    max_hops: usize,
) -> Counterfactual {
    let before = predict_inner(adj, node, direction, readout, max_hops, None);
    let edge_existed = adj
        .get(remove.0)
        .is_some_and(|outs| outs.iter().any(|(d, _, _)| d == remove.1));
    if !edge_existed {
        return Counterfactual {
            after: before.clone(),
            before,
            removed_edge: (remove.0.to_string(), remove.1.to_string()),
            edge_existed: false,
            verdict: "edge_not_found".to_string(),
        };
    }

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
        edge_existed: true,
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
/// `(source, sign, paper)`.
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
    /// Net signs of the gene's simple paths to the readout, sorted:
    /// `[1]` activates only, `[-1]` inhibits only, `[-1, 1]` both.
    pub signs: Vec<i8>,
    /// Exact shortest simple-path distance in hops, over all signs.
    pub distance: usize,
    /// One exact shortest simple-path witness per sign, in `Witness` form:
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
/// exact shortest simple signed paths within `max_hops`, the net
/// sign(s) of its routes, its exact shortest distance, and one
/// deterministic shortest simple-path witness per sign.
pub fn preimage(adj: &Adj, readout: &str, max_hops: usize) -> Preimage {
    let g = CompactGraph::from_adj(adj);
    let Some(&readout_id) = g.id_of.get(readout) else {
        return Preimage {
            readout: readout.to_string(),
            genes: BTreeMap::new(),
        };
    };

    let bounds = reverse_walk_bfs(&g, readout_id, max_hops, None);
    let mut on_path = vec![false; g.names.len()];
    let mut genes: BTreeMap<String, Influence> = BTreeMap::new();

    for u in 0..g.names.len() {
        if u == readout_id {
            continue;
        }
        let d_neg = bounds.dist[u * 2];
        let d_pos = bounds.dist[u * 2 + 1];
        if (d_neg == u8::MAX || (d_neg as usize) > max_hops)
            && (d_pos == u8::MAX || (d_pos as usize) > max_hops)
        {
            continue;
        }
        let mut signs: Vec<i8> = Vec::new();
        let mut witnesses: BTreeMap<i8, Witness> = BTreeMap::new();
        for path_sign in [-1i8, 1i8] {
            if let Some(w) = exact_shortest_simple_path(
                &g,
                &bounds,
                u,
                readout_id,
                path_sign,
                max_hops,
                None,
                &mut on_path,
            ) {
                signs.push(path_sign);
                witnesses.insert(path_sign, w);
            }
        }
        if signs.is_empty() {
            continue;
        }
        let distance = witnesses
            .values()
            .map(Vec::len)
            .min()
            .expect("a reached gene has a witness");
        let name = g.names[u].clone();
        genes.insert(
            name.clone(),
            Influence {
                gene: name,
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
