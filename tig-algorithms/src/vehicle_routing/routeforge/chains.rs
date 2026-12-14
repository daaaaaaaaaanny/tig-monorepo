// Copyright 2026 Daniil Demin. Sparse ejection graph for feasible masters.
// An arc x -> y inserts x into the route vacated by y. Price includes the
// deletion of y. Sums are exact for paths that visit each route once.
use super::super::problem::Problem;
use super::{Line, LocalSearch, Price};
use rand::{rngs::SmallRng, seq::SliceRandom};
use tig_challenges::vehicle_routing::Solution;

#[derive(Clone, Copy, Default)]
#[repr(align(32))]
struct Arc {
    to: usize,
    gap: usize,
    delta: i32,
}
#[derive(Clone, Copy, Default)]
struct Move {
    first: usize,
    a: Arc,
    b: Arc,
    exit: Arc,
    delta: i32,
}
fn bid(p: &Problem, x: usize, l: &Line, saving: i32, y: usize) -> Option<Arc> {
    if l.load + p.nd(x).demand > p.max_capacity {
        return None;
    }
    let (dc, gap) = l.insert(
        p,
        x,
        Price {
            cap: 0,
            tw: 10000,
            max: p.max_capacity,
        },
        3200,
    );
    if gap == 0 {
        None
    } else {
        Some(Arc {
            to: y,
            gap,
            delta: dc as i32 - saving,
        })
    }
}
impl LocalSearch<'_> {
    pub fn chains(&self, s: &mut Solution, rng: &mut SmallRng) -> i32 {
        let p = self.data.as_ref();
        let n = p.nb_nodes;
        let m = s.routes.len();
        let mut slots = Vec::with_capacity(n + m);
        slots.resize_with(n + m, Line::default);
        let mut owner = vec![0; n + m];
        let mut del = vec![0; n + m];
        let mut pos = vec![0; n];
        for (r, ids) in s.routes.iter().enumerate() {
            slots[n + r].ids.clone_from(ids);
            slots[n + r].rebuild(p);
            owner[n + r] = r;
            let cost = slots[n + r].dist;
            for i in 1..ids.len() - 1 {
                let y = ids[i];
                owner[y] = r;
                pos[y] = i;
                let line = &mut slots[y];
                line.ids.extend_from_slice(&ids[..i]);
                line.ids.extend_from_slice(&ids[i + 1..]);
                line.rebuild(p);
                del[y] = cost - line.dist;
            }
        }
        let mut graph = vec![Vec::<Arc>::new(); n];
        let mut exits = vec![Vec::<Arc>::new(); n];
        let mut seen = vec![0; m];
        for x in 1..n {
            seen[owner[x]] = x;
            for link in self.near.incoming[x].iter().take(24) {
                let r = owner[link.id as usize];
                if seen[r] == x {
                    continue;
                }
                seen[r] = x;
                if let Some(t) = bid(p, x, &slots[n + r], 0, n + r) {
                    exits[x].push(t)
                }
                let ids = &s.routes[r];
                for &y in &ids[1..ids.len() - 1] {
                    if let Some(t) = bid(p, x, &slots[y], del[y], y) {
                        if t.delta - del[x] <= 100 {
                            graph[x].push(t)
                        }
                    }
                }
            }
            graph[x].sort_unstable_by_key(|t| t.delta);
            graph[x].truncate(12);
            exits[x].sort_unstable_by_key(|t| t.delta);
            exits[x].truncate(3);
        }
        let mut used = vec![false; m];
        let mut order: Vec<_> = (1..n).collect();
        order.shuffle(rng);
        let mut gain = 0;
        for x in order {
            let origin = owner[x];
            if used[origin] {
                continue;
            }
            let mut best = Move::default();
            let mut close = |a: Arc, b: Arc, z: usize, delta: i32| {
                // A cycle returns to the first deletion. A path leaves
                // the first route shorter and ends in a spare gap.
                let mut ending = Arc {
                    delta: best.delta - delta,
                    ..Arc::default()
                };
                if let Some(end) = bid(p, z, &slots[x], del[x], x) {
                    if end.delta < ending.delta {
                        ending = end
                    }
                }
                for t in &exits[z] {
                    let d = owner[t.to];
                    if d == origin || d == owner[a.to] || d == owner[z] || used[d] {
                        continue;
                    }
                    if t.delta - del[x] < ending.delta {
                        ending = Arc {
                            delta: t.delta - del[x],
                            ..*t
                        };
                    }
                    break;
                }
                if ending.gap != 0 {
                    best = Move {
                        first: x,
                        a,
                        b,
                        exit: ending,
                        delta: delta + ending.delta,
                    };
                }
            };
            for &a in &graph[x] {
                if used[owner[a.to]] {
                    continue;
                }
                close(a, Arc::default(), a.to, a.delta);
                for &b in &graph[a.to] {
                    if used[owner[b.to]] || owner[b.to] == origin {
                        continue;
                    }
                    close(a, b, b.to, a.delta + b.delta);
                }
            }
            if best.delta < 0 {
                gain -= best.delta;
                let mut item = best.first;
                if best.exit.to != x {
                    used[origin] = true;
                    s.routes[origin].remove(pos[x]);
                }
                for arc in [best.a, best.b, best.exit] {
                    if arc.gap == 0 {
                        continue;
                    }
                    let r = owner[arc.to];
                    debug_assert!(!used[r]);
                    used[r] = true;
                    s.routes[r].clone_from(&slots[arc.to].ids);
                    s.routes[r].insert(arc.gap, item);
                    item = arc.to;
                }
            }
        }
        s.routes.retain(|v| v.len() > 2);
        gain
    }
}
