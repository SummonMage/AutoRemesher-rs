// Rust adaptation of Eigen's Amd.h ordering algorithm.
//
// Copyright (C) 2010 Gael Guennebaud <gael.guennebaud@inria.fr>
//
// This Source Code Form is subject to the terms of the Mozilla
// Public License v. 2.0. If a copy of the MPL was not distributed
// with this file, You can obtain one at http://mozilla.org/MPL/2.0/.

/*
NOTE: this routine has been adapted from the CSparse library:

Copyright (c) 2006, Timothy A. Davis.
http://www.suitesparse.com

The author of CSparse, Timothy A. Davis., has executed a license with Google LLC
to permit distribution of this code and derivative works as part of Eigen under
the Mozilla Public License v. 2.0, as stated at the top of this file.
*/

//! Rust port of Eigen/src/OrderingMethods/Amd.h. Each quotient-graph list
//! owns its storage, replacing Eigen's packed workspace and garbage collection.

use std::mem;

const NONE: usize = usize::MAX;

/// Elimination order for a symmetric pattern with sorted, unique off-diagonal
/// entries in both triangles. Every diagonal is implicitly present.
pub(super) fn amd(columns: &[Vec<usize>]) -> Vec<usize> {
    let n = columns.len();
    let dense = n
        .saturating_sub(2)
        .min(16.max((10.0 * (n as f64).sqrt()) as usize));
    // An active node's list consists of elen[i] elements followed by nodes.
    // An element's list consists solely of nodes. nv counts original nodes.
    let mut adj = columns.to_vec();
    let mut elen = vec![0; n];
    let mut nv = vec![1; n + 1];
    let mut degree = vec![0; n];
    let mut parent = vec![NONE; n + 1];
    let mut head = vec![NONE; n + 1];
    let mut next = vec![NONE; n + 1];
    let mut last = vec![NONE; n];
    let mut hash_head = vec![NONE; n];
    let mut in_lk = vec![false; n];
    let mut w = vec![1usize; n];
    let mut mark = 2usize;
    let mut max_degree = 0;
    let mut min_degree = 0;
    let mut eliminated = 0;

    for i in 0..n {
        // The diagonal affects initial degrees but is always pruned from Lk.
        let d = columns[i].len() + 1;
        degree[i] = d;
        if d == 1 {
            eliminated += 1;
            w[i] = 0;
        } else if d > dense {
            eliminated += 1;
            nv[i] = 0;
            parent[i] = n; // dense nodes belong to the artificial final root
            nv[n] += 1;
        } else {
            if head[d] != NONE {
                last[head[d]] = i;
            }
            next[i] = head[d];
            head[d] = i;
        }
    }

    while eliminated < n {
        while head[min_degree] == NONE {
            min_degree += 1;
        }
        let k = head[min_degree];
        head[min_degree] = next[k];
        if next[k] != NONE {
            last[next[k]] = NONE;
        }
        eliminated += nv[k];

        // Construct Lk in encounter order: adjacent elements, then direct
        // neighbors. Unlink each newly encountered node from its degree list.
        let pivot = mem::take(&mut adj[k]);
        let mut lk = Vec::with_capacity(min_degree);
        let mut dk = 0;
        in_lk[k] = true;
        for &e in pivot[..elen[k]].iter().chain([&k]) {
            let nodes = if e == k {
                &pivot[elen[k]..]
            } else {
                parent[e] = k;
                w[e] = 0;
                &adj[e][..]
            };
            for &i in nodes {
                if nv[i] == 0 || in_lk[i] {
                    continue;
                }
                dk += nv[i];
                in_lk[i] = true;
                lk.push(i);
                if next[i] != NONE {
                    last[next[i]] = last[i];
                }
                if last[i] != NONE {
                    next[last[i]] = next[i];
                } else {
                    head[degree[i]] = next[i];
                }
            }
            if e != k {
                adj[e] = Vec::new();
            }
        }

        // Scan 1: w[e] - mark is the size of Le \ Lk. Zero denotes death.
        // Leave room for a degree and up to n supernode comparisons below.
        if mark > usize::MAX - 2 * n {
            for value in &mut w {
                *value = (*value).min(1);
            }
            mark = 2;
        }
        for &i in &lk {
            for &e in &adj[i][..elen[i]] {
                if w[e] != 0 {
                    if w[e] < mark {
                        w[e] = mark + degree[e];
                    }
                    w[e] -= nv[i];
                }
            }
        }

        // Scan 2: prune absorbed elements and edges internal to Lk.
        for &i in &lk {
            let list = &mut adj[i];
            let mut d = 0;
            let mut hash = 0;
            let mut kept = 0;
            for p in 0..elen[i] {
                let e = list[p];
                if w[e] == 0 {
                    continue;
                }
                let external = w[e] - mark;
                if external > 0 {
                    d += external;
                    list[kept] = e;
                    kept += 1;
                    hash += e;
                } else {
                    parent[e] = k;
                    w[e] = 0;
                }
            }
            let first_node = kept;
            for p in elen[i]..list.len() {
                let j = list[p];
                if nv[j] > 0 && !in_lk[j] {
                    d += nv[j];
                    list[kept] = j;
                    kept += 1;
                    hash += j;
                }
            }
            if d == 0 {
                // No outside neighbors: eliminate i with the pivot.
                parent[i] = k;
                dk -= nv[i];
                nv[k] += nv[i];
                eliminated += nv[i];
                nv[i] = 0;
                list.clear();
            } else {
                degree[i] = degree[i].min(d);
                elen[i] = first_node + 1;
                // Eigen moves each partition's first entry to its end.
                // A stable insert would change later tie breaks.
                list.truncate(kept);
                list.push(k);
                list.swap(kept, first_node);
                list.swap(first_node, 0);
                hash %= n;
                next[i] = hash_head[hash];
                hash_head[hash] = i;
                last[i] = hash;
            }
        }
        degree[k] = dk;
        max_degree = max_degree.max(dk);
        mark += max_degree;

        // Merge indistinguishable nodes, preserving hash-chain order.
        for &node in &lk {
            if nv[node] == 0 {
                continue;
            }
            let mut i = mem::replace(&mut hash_head[last[node]], NONE);
            while i != NONE && next[i] != NONE {
                for &entry in &adj[i][1..] {
                    w[entry] = mark;
                }
                let mut prev = i;
                let mut j = next[i];
                while j != NONE {
                    if adj[j].len() == adj[i].len()
                        && elen[j] == elen[i]
                        && adj[j][1..].iter().all(|&entry| w[entry] == mark)
                    {
                        parent[j] = i;
                        nv[i] += nv[j];
                        nv[j] = 0;
                        adj[j] = Vec::new();
                        next[prev] = next[j];
                    } else {
                        prev = j;
                    }
                    j = next[j];
                }
                i = next[i];
                mark += 1;
            }
        }

        // Restore surviving nodes to the fronts of their degree lists.
        lk.retain(|&i| {
            if nv[i] == 0 {
                return false;
            }
            in_lk[i] = false;
            let d = (degree[i] + dk).min(n - eliminated) - nv[i];
            if head[d] != NONE {
                last[head[d]] = i;
            }
            next[i] = head[d];
            last[i] = NONE;
            head[d] = i;
            min_degree = min_degree.min(d);
            degree[i] = d;
            true
        });
        if lk.is_empty() {
            w[k] = 0;
        } else {
            adj[k] = lk;
        }
    }

    // Assembly forest: elements precede absorbed nodes among siblings.
    head.fill(NONE);
    for element in [false, true] {
        for j in (0..n).rev() {
            let p = parent[j];
            if (nv[j] > 0) == element && p != NONE {
                next[j] = head[p];
                head[p] = j;
            }
        }
    }
    let mut order = Vec::with_capacity(n);
    let mut stack = Vec::new();
    for (root, &p) in parent.iter().enumerate() {
        if p != NONE {
            continue;
        }
        stack.push(root);
        while let Some(&j) = stack.last() {
            let child = head[j];
            if child == NONE {
                stack.pop();
                if j != n {
                    order.push(j);
                }
            } else {
                head[j] = next[child];
                stack.push(child);
            }
        }
    }
    order
}

#[test]
fn grid_ties_match_eigen_amd_postorder() {
    let mut columns = vec![Vec::new(); 16];
    for i in 0..16 {
        for j in i + 1..16 {
            if j == i + 4 || (j == i + 1 && j % 4 != 0) {
                columns[i].push(j);
                columns[j].push(i);
            }
        }
    }
    assert_eq!(
        amd(&columns),
        [3, 2, 0, 12, 8, 4, 5, 9, 15, 14, 11, 1, 6, 7, 13, 10]
    );
}
