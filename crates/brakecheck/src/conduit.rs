//! Find a shortest simple route via a required intermediate gene.
//! The two legs must share only the conduit.
use crate::ladder::Adj;
use std::cmp::Reverse;
use std::collections::{BinaryHeap, HashMap, VecDeque};

fn shortest<'a>(
    adj: &'a Adj,
    starts: &[&'a str],
    end: &str,
    excluded: &[&str],
) -> Option<Vec<&'a str>> {
    let mut queue = VecDeque::new();
    let mut prev = HashMap::new();
    for &s in starts {
        if !excluded.contains(&s) {
            queue.push_back(s);
            prev.insert(s, None);
        }
    }
    while let Some(node) = queue.pop_front() {
        if node == end {
            let mut path = vec![node];
            let mut cursor = node;
            while let Some(parent) = prev[cursor] {
                path.push(parent);
                cursor = parent;
            }
            path.reverse();
            return Some(path);
        }
        for (next, _, _) in adj.get(node).into_iter().flatten() {
            let next = next.as_str();
            if !excluded.contains(&next) && !prev.contains_key(next) {
                prev.insert(next, Some(node));
                queue.push_back(next);
            }
        }
    }
    None
}

/// A repeated vertex must be absent from at least one leg of any valid
/// solution. Branch on which leg, exploring the lowest combined distance
/// first. This distance is a lower bound for every descendant. Never report
/// absence if the work budget runs out on a highly connected graph.
pub(crate) fn via<'a>(
    adj: &'a Adj,
    targets: &'a [String],
    via: &'a str,
    end: &'a str,
) -> crate::Result<Option<Vec<String>>> {
    let starts: Vec<_> = targets.iter().map(String::as_str).collect();
    let mut queue = BinaryHeap::new();
    let enqueue = |queue: &mut BinaryHeap<_>, left: Vec<&'a str>, right: Vec<&'a str>| {
        if let Some(a) = shortest(adj, &starts, via, &left) {
            if let Some(b) = shortest(adj, &[via], end, &right) {
                queue.push(Reverse((a.len() + b.len(), a, b, left, right)));
            }
        }
    };
    enqueue(&mut queue, vec![end], vec![]);
    let mut splits = 0;
    while let Some(Reverse((_, a, b, mut left, mut right))) = queue.pop() {
        let Some(&shared) = a.iter().find(|v| b[1..].contains(v)) else {
            return Ok(Some(
                a.into_iter()
                    .chain(b.into_iter().skip(1))
                    .map(str::to_owned)
                    .collect(),
            ));
        };
        if splits == 64 {
            return Err("conduit search limit reached; verdict undetermined".into());
        }
        splits += 1;
        left.push(shared);
        enqueue(&mut queue, left.clone(), right.clone());
        left.pop();
        right.push(shared);
        enqueue(&mut queue, left, right);
    }
    Ok(None)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn compare_all_four_gene_graphs_with_simple_routes() {
        let nodes = ["S", "X", "A", "T"];
        let edges: Vec<_> = nodes
            .iter()
            .flat_map(|&a| nodes.iter().filter(move |&&b| a != b).map(move |&b| (a, b)))
            .collect();
        let possible = [
            vec!["S", "X", "T"],
            vec!["S", "X", "A", "T"],
            vec!["S", "A", "X", "T"],
        ];
        for mask in 0..(1 << edges.len()) {
            let mut adj = Adj::new();
            for (index, &(a, b)) in edges.iter().enumerate() {
                if mask & (1 << index) != 0 {
                    adj.entry(a.to_owned())
                        .or_default()
                        .push((b.to_owned(), 1, String::new()));
                }
            }
            let valid: Vec<_> = possible
                .iter()
                .filter(|p| {
                    p.windows(2).all(|pair| {
                        adj.get(pair[0])
                            .is_some_and(|es| es.iter().any(|e| e.0 == pair[1]))
                    })
                })
                .collect();
            let actual = via(&adj, &["S".to_string()], "X", "T").unwrap();
            assert_eq!(
                actual.as_ref().map(Vec::len),
                valid.first().map(|p| p.len()),
                "mask {mask}"
            );
            if let Some(witness) = actual {
                assert!(valid.iter().any(|p| **p == witness));
            }
        }
    }
}
