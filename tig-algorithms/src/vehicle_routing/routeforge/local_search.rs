// Copyright 2026 Daniil Demin. See README.md for method credits.
// Directed cuts work both on physical clients and on compressed chains.
use super::{near::Near, params::Params, problem::Problem, sequence::Sequence};
use rand::{rngs::SmallRng, seq::SliceRandom};
use std::sync::Arc;

#[derive(Clone, Copy, Default)]
struct Cut {
    a: usize,
    b: usize,
    edge: i32,
    depart: i32,
    latest: i32,
    early_warp: i32,
    late_warp: i32,
    load: i32,
}
#[derive(Clone, Copy, Default)]
struct Block {
    time: Sequence,
    // End of the block to first surviving customer.
    bridge: i32,
    // Change in distance and time warp upon removal, before penalties.
    gain: i32,
    warp: i32,
}
#[derive(Default)]
struct Line {
    ids: Vec<usize>,
    cuts: Vec<Cut>, // index i means immediately before ids[i], 1..=len-1
    load: i32,
    warp: i32,
    dist: i32,
}
impl Line {
    fn rebuild(&mut self, p: &Problem) {
        let n = self.ids.len();
        self.cuts.resize(n, Cut::default());
        let (mut t, mut w, mut load, mut dist) = (0, 0, 0, 0);
        for i in 1..n {
            let (a, b) = (self.ids[i - 1], self.ids[i]);
            let edge = p.dm(a, b);
            self.cuts[i] = Cut {
                a,
                b,
                edge,
                depart: t,
                early_warp: w,
                load,
                ..Cut::default()
            };
            let nd = p.nd(b);
            let arrival = t + edge;
            w += (arrival - nd.end_tw).max(0);
            t = arrival.clamp(nd.start_tw, nd.end_tw) + nd.service_time;
            load += nd.demand;
            dist += edge;
        }
        self.load = load;
        self.warp = w;
        self.dist = dist;
        let mut latest = p.nd(0).end_tw;
        w = 0;
        for c in self.cuts[1..].iter_mut().rev() {
            c.latest = latest;
            c.late_warp = w;
            let nd = p.nd(c.a);
            let bound = latest - c.edge - nd.service_time;
            w += (nd.start_tw - bound).max(0);
            latest = bound.clamp(nd.start_tw, nd.end_tw);
        }
    }
    #[inline(always)]
    fn insert(&self, p: &Problem, x: usize, price: Price, mut limit: i64) -> (i64, usize) {
        let node = p.nd(x);
        let left = p.distance_column(x);
        let right = p.distance_row(x);
        let mut gap = 0;
        for (idx, c) in self.cuts[1..].iter().enumerate() {
            let da = left[c.a];
            let db = right[c.b];
            let dc = da + db - c.edge;
            if dc as i64 >= limit {
                continue;
            }
            let arr = c.depart + da;
            let tw = c.early_warp
                + c.late_warp
                + (arr - node.end_tw)
                    .max(0)
                    .max(arr.max(node.start_tw) + node.service_time + db - c.latest);
            let z = dc as i64 + price.tw * tw as i64;
            if z < limit {
                gap = idx + 1;
                limit = z
            }
        }
        (limit, gap)
    }
}
#[derive(Default)]
struct Route {
    line: Line,
    blocks: Vec<[Block; 3]>,
    penalty: i64,
    hash: u64,
    stamp: u32,
}
#[derive(Clone, Copy, Default)]
struct Price {
    cap: i64,
    tw: i64,
    max: i32,
}
impl Price {
    #[inline(always)]
    fn load(self, q: i32) -> i64 {
        self.cap * (q - self.max).max(0) as i64
    }
    #[inline(always)]
    fn shift(self, a: i32, b: i32, x: i32) -> i64 {
        self.cap * (((a - x - self.max).max(0) + (b + x - self.max).max(0)) as i64)
    }
}
#[derive(Clone, Copy, Default, Debug)]
enum Edit {
    #[default]
    None,
    Cross(usize, usize),
    Tail,
    Star(usize, usize),
    Slide(usize, usize),
    Flip(usize),
    Switch(usize),
}
#[derive(Clone, Copy)]
struct Best {
    bound: i64,
    op: Edit,
    r: usize,
    i: usize,
    s: usize,
    j: usize,
}
impl Best {
    #[inline(always)]
    fn take(&mut self, z: i64, op: Edit, r: usize, i: usize, s: usize, j: usize) {
        if z < self.bound {
            *self = Self {
                bound: z,
                op,
                r,
                i,
                s,
                j,
            }
        }
    }
}
// Concatenate a prefix, a forward block and a suffix. Late arrival at
// the middle block reduces the remaining late arrival by the same amount.
#[inline(always)]
fn time(a: &Cut, b: &Block, c: &Cut, d: i32, e: i32) -> i32 {
    let t = a.depart + d;
    a.early_warp
        + c.late_warp
        + b.time.tw
        + (t - b.time.tau_plus)
            .max(0)
            .max(b.time.earliest_end.max(t + b.time.duration_net) + e - c.latest)
}
#[inline(always)]
fn tail_time(a: &Cut, b: &Cut, d: i32) -> i32 {
    a.early_warp + b.late_warp + (a.depart + d - b.latest).max(0)
}

// Test the moves that create v -> u. The cross difference at the two
// front cuts is shared by the tail swap and all nonempty exchanges.
#[inline(always)]
fn directed<const TRIPLE: bool>(
    p: &Problem,
    pr: Price,
    routes: &[Route],
    r: usize,
    i: usize,
    s: usize,
    j: usize,
    vu: i32,
    best: &mut Best,
) {
    let a = &routes[r];
    let b = &routes[s];
    let x = &a.line.cuts[i];
    let y = &b.line.cuts[j];
    let lhs = &a.blocks[i];
    let credit = a.penalty + b.penalty;
    let front = vu - x.edge - y.edge;
    let late = (y.depart + vu - lhs[0].time.tau_plus).max(0);
    let fixed = front as i64 + pr.tw * (late + y.early_warp + x.early_warp) as i64 - credit;
    // Each chain can remove at most one additional edge per side.
    // Internal distances cancel, including for compressed chains.
    let rhs = &b.blocks[j];
    let max1 = lhs[0]
        .bridge
        .max(lhs[1].bridge)
        .max(if TRIPLE { lhs[2].bridge } else { 0 });
    let max2 = rhs[0]
        .bridge
        .max(rhs[1].bridge)
        .max(if TRIPLE { rhs[2].bridge } else { 0 });
    if fixed >= best.bound + (max1 + max2) as i64 {
        return;
    }
    let py = p.dm(x.a, y.b);
    let head = (front + py) as i64 - credit;
    if head < best.bound && (x.a != 0 || y.a != 0) {
        let z = head
            + pr.shift(
                a.line.load,
                b.line.load,
                (a.line.load - x.load) - (b.line.load - y.load),
            );
        if z < best.bound {
            let tw = tail_time(x, y, py) + tail_time(y, x, vu);
            best.take(z + pr.tw * tw as i64, Edit::Tail, r, i, s, j);
        }
    }
    macro_rules! size {
        ($k:expr) => {{
            let k = $k;
            let left = &lhs[k - 1];
            let end = left.time.last_node as usize;
            let after = &a.line.cuts[i + k];
            let load = left.time.load;
            let base = (vu - y.edge - left.gain + left.time.distance) as i64 - credit;
            if base < best.bound {
                let d = p.dm(end, y.b);
                let z = base + d as i64 + pr.shift(a.line.load, b.line.load, load);
                if z < best.bound {
                    best.take(
                        z + pr.tw * (left.warp + time(y, left, y, vu, d)) as i64,
                        Edit::Cross(k, 0),
                        r,
                        i,
                        s,
                        j,
                    );
                }
            }
            if y.b != 0 && head - ((left.bridge + max2) as i64) < best.bound {
                let row = p.distance_row(end);
                for l in 1..=k {
                    if j + l >= b.line.cuts.len() {
                        break;
                    }
                    let right = &rhs[l - 1];
                    let back = &b.line.cuts[j + l];
                    let c = row[back.b];
                    let d = p.dm(right.time.last_node as usize, after.b);
                    let delta = head + (c + d - left.bridge - right.bridge) as i64;
                    if delta >= best.bound {
                        continue;
                    }
                    let z = delta + pr.shift(a.line.load, b.line.load, load - right.time.load);
                    if z < best.bound {
                        let tw = time(y, left, back, vu, c) + time(x, right, after, py, d);
                        best.take(z + pr.tw * tw as i64, Edit::Cross(k, l), r, i, s, j);
                    }
                }
            }
        }};
    }
    size!(1);
    if i + 2 < a.line.cuts.len() {
        size!(2);
    }
    if TRIPLE && i + 3 < a.line.cuts.len() {
        size!(3);
    }
}

#[derive(Default)]
struct Hole {
    stamp: u32,
    line: Line,
}
#[derive(Clone, Copy, Default)]
struct Cheap {
    stamp: u32,
    client: u16,
    price: i32,
}
#[derive(Default)]
struct Stars {
    holes: Vec<Hole>,
    mins: Vec<Cheap>,
    mask: usize,
}
impl Stars {
    // Inserting in a surviving gap costs at least the minimum over the
    // original gaps. Also allow the new bridge created by deletion.
    #[inline]
    fn min_add(&mut self, p: &Problem, x: usize, b: &Route, j: usize) -> i32 {
        let key = (x.wrapping_mul(277) ^ b.stamp as usize) & self.mask;
        let e = &mut self.mins[key];
        let l = &b.line;
        if e.stamp != b.stamp || e.client as usize != x {
            let from = p.distance_column(x);
            let to = p.distance_row(x);
            let mut low = i32::MAX;
            if p.distance_matrix_transposed.is_empty() {
                let mut d = from[0];
                for c in &l.cuts[1..] {
                    let e = from[c.b];
                    low = low.min(d + e - c.edge);
                    d = e;
                }
            } else {
                for c in &l.cuts[1..] {
                    low = low.min(from[c.a] + to[c.b] - c.edge);
                }
            }
            *e = Cheap {
                stamp: b.stamp,
                client: x as u16,
                price: low,
            };
        }
        let (u, v) = (l.ids[j - 1], l.ids[j + 1]);
        e.price.min(p.dm(u, x) + p.dm(x, v) - p.dm(u, v))
    }
    fn price(
        &mut self,
        p: &Problem,
        pr: Price,
        x: usize,
        b: &Route,
        j: usize,
        limit: i64,
    ) -> (i64, usize) {
        let hole = &mut self.holes[b.line.ids[j]];
        if hole.stamp != b.stamp {
            hole.stamp = b.stamp;
            hole.line.ids.clear();
            hole.line.ids.extend_from_slice(&b.line.ids[..j]);
            hole.line.ids.extend_from_slice(&b.line.ids[j + 1..]);
            hole.line.rebuild(p);
        }
        hole.line.insert(p, x, pr, limit)
    }
    #[inline]
    fn scan(
        &mut self,
        p: &Problem,
        pr: Price,
        routes: &[Route],
        r: usize,
        i: usize,
        s: usize,
        j: usize,
        best: &mut Best,
    ) {
        let a = &routes[r];
        let b = &routes[s];
        let x = a.line.ids[i];
        let y = b.line.ids[j];
        let z = pr.shift(a.line.load, b.line.load, p.nd(x).demand - p.nd(y).demand)
            - (a.blocks[i][0].gain + b.blocks[j][0].gain) as i64
            - a.penalty
            - b.penalty;
        // Rounding a Euclidean edge can improve it by at most one.
        // For a compressed chain, its service duration includes
        // internal travel, waiting and at least ten per client.
        let slack = if p.distance_matrix_transposed.is_empty() {
            1
        } else {
            p.nd(y).service_time - 9
        };
        let other = if p.distance_matrix_transposed.is_empty() {
            1
        } else {
            p.nd(x).service_time - 9
        };
        if z - (slack + other) as i64 >= best.bound {
            return;
        }
        let c = self.min_add(p, x, b, j) as i64;
        if z + c - slack as i64 >= best.bound {
            return;
        }
        let d = self.min_add(p, y, a, i) as i64;
        if z + c + d >= best.bound {
            return;
        }
        let (add1, jx) = self.price(p, pr, x, b, j, best.bound - z - d);
        if jx == 0 {
            return;
        }
        let (add2, iy) = self.price(p, pr, y, a, i, best.bound - z - add1);
        if iy != 0 {
            best.take(z + add1 + add2, Edit::Star(iy, jx), r, i, s, j)
        }
    }
}

// Intra-route edits reuse the unchanged prefix and suffix. Replay just
// the reordered interval, and only after a distance lower bound passes.
#[inline(always)]
fn intratime(p: &Problem, line: &Line, lo: usize, hi: usize, at: impl Fn(usize) -> usize) -> i32 {
    let a = &line.cuts[lo];
    let b = &line.cuts[hi];
    let mut last = a.a;
    let mut t = a.depart;
    let mut w = a.early_warp + b.late_warp;
    for k in lo..hi {
        let v = at(k);
        let n = p.nd(v);
        t += p.dm(last, v);
        w += (t - n.end_tw).max(0);
        t = t.clamp(n.start_tw, n.end_tw) + n.service_time;
        last = v;
    }
    w + (t + p.dm(last, b.b) - b.latest).max(0)
}
fn intra(p: &Problem, pr: Price, a: &Route, r: usize, i: usize, best: &mut Best) {
    let line = &a.line;
    let ids = &line.ids;
    let n = ids.len();
    let u = ids[i];
    let paid = pr.tw * line.warp as i64;
    let row = p.distance_row(u);
    let to = p.distance_column(u);
    let x = &line.cuts[i];
    let y = &line.cuts[i + 1];
    for k in 1..=2 {
        if i + k >= n {
            break;
        }
        let seg = &a.blocks[i][k - 1];
        let out = if k == 1 {
            row
        } else {
            p.distance_row(ids[i + 1])
        };
        for j in 1..n {
            if (i..=i + k).contains(&j) {
                continue;
            }
            let c = &line.cuts[j];
            let dc = (to[c.a] + out[c.b] - c.edge - seg.gain + seg.time.distance) as i64 - paid;
            if dc >= best.bound {
                continue;
            }
            let w = if j < i {
                intratime(p, line, j, i + k, |h| {
                    if h < j + k {
                        ids[i + (h - j)]
                    } else {
                        ids[h - k]
                    }
                })
            } else {
                intratime(p, line, i, j, |h| {
                    if h < j - k {
                        ids[h + k]
                    } else {
                        ids[i + h - (j - k)]
                    }
                })
            };
            best.take(dc + w as i64 * pr.tw, Edit::Slide(k, j), r, i, r, j);
        }
    }
    let mut reversed = 0;
    for j in i + 1..n - 1 {
        let c = &line.cuts[j];
        let e = &line.cuts[j + 1];
        if j > i + 1 {
            let dc = (p.dm(x.a, c.b) + p.dm(c.b, y.b) + to[c.a] + row[e.b]
                - x.edge
                - y.edge
                - c.edge
                - e.edge) as i64
                - paid;
            if dc < best.bound {
                let w = intratime(p, line, i, j + 1, |h| {
                    if h == i {
                        c.b
                    } else if h == j {
                        u
                    } else {
                        ids[h]
                    }
                });
                best.take(dc + w as i64 * pr.tw, Edit::Switch(j), r, i, r, j);
            }
        }
        if !p.distance_matrix_transposed.is_empty() {
            reversed += p.dm(c.b, c.a) - c.edge;
        }
        if j > i + 2 {
            let dc = (p.dm(x.a, c.b) + row[e.b] - x.edge - e.edge + reversed) as i64 - paid;
            if dc < best.bound {
                let w = intratime(p, line, i, j + 1, |h| ids[i + j - h]);
                best.take(dc + w as i64 * pr.tw, Edit::Flip(j), r, i, r, j);
            }
        }
    }
}

// For small districts, a bit in row r marks a route s worth scanning
// on the first visit. Subsequent visits use modification timestamps.
// The direct-mapped table remembers pairs seen at a previous local
// optimum. Hash equality is a search heuristic, never a validity test.
#[derive(Clone, Copy, Default)]
struct Memo {
    key: u64,
    cap: u16,
    tw: u16,
}
pub struct LocalSearch<'a> {
    data: Arc<Problem<'a>>,
    pub near: Near,
    pr: Price,
    routes: Vec<Route>,
    owner: Vec<usize>,
    pos: Vec<usize>,
    changed: Vec<u32>,
    tested: Vec<u32>,
    order: Vec<usize>,
    dirty: Vec<u64>,
    memo: Vec<Memo>,
    stars: Stars,
    epoch: u32,
    start: u32,
    empty: Vec<usize>,
    limit: i64,
    triples: bool,
}
impl<'a> LocalSearch<'a> {
    pub fn new(data: Arc<Problem<'a>>, params: Params) -> Self {
        let n = data.nb_nodes;
        let m = data.nb_vehicles;
        let near = Near::new(&data, params);
        let cache = (n * 16).next_power_of_two();
        let mut stars = Stars::default();
        stars.holes.resize_with(n, Hole::default);
        stars.mins.resize(cache, Cheap::default());
        stars.mask = cache - 1;
        LocalSearch {
            data,
            near,
            pr: Price::default(),
            routes: (0..m).map(|_| Route::default()).collect(),
            owner: vec![0; n],
            pos: vec![0; n],
            changed: vec![0; m],
            tested: vec![0; n],
            order: (1..n).collect(),
            dirty: vec![!0; m],
            memo: vec![Memo::default(); if m <= 64 { 8192 } else { 0 }],
            stars,
            epoch: 1,
            start: 1,
            empty: Vec::with_capacity(m),
            limit: 0,
            triples: false,
        }
    }
    fn price(&mut self, params: Params, factor: usize) {
        self.pr = Price {
            cap: (params.penalty_capa * factor).min(10000) as i64,
            tw: (params.penalty_tw * factor).min(10000) as i64,
            max: self.data.max_capacity,
        };
        self.limit = params.max_credit_deterioration as i64;
        self.triples = params.allow_swap3;
    }
    fn update(&mut self, r: usize) {
        let p = &self.data;
        let a = &mut self.routes[r];
        let line = &mut a.line;
        line.rebuild(p);
        a.stamp = self.epoch;
        self.changed[r] = self.epoch;
        a.penalty = self.pr.load(line.load) + self.pr.tw * line.warp as i64;
        let m = line.ids.len();
        if m == 2 {
            if !self.empty.contains(&r) {
                self.empty.push(r)
            }
        } else if let Some(idx) = self.empty.iter().position(|&v| v == r) {
            self.empty.swap_remove(idx);
        }
        a.blocks.resize(m, [Block::default(); 3]);
        a.blocks[m - 1] = [Block::default(); 3];
        let mut key = 0x243f6a8885a308d3u64;
        for i in 1..m - 1 {
            let u = line.ids[i];
            self.owner[u] = r;
            self.pos[u] = i;
            key = (key ^ u as u64).wrapping_mul(0x9e3779b185ebca87);
            let x = &line.cuts[i];
            let mut seq = Sequence::singleton(p, u);
            let size = if self.triples { 3 } else { 2 };
            let b = &mut a.blocks[i];
            for k in 1..=size {
                if i + k >= m {
                    b[k - 1] = Block::default();
                    continue;
                }
                let y = &line.cuts[i + k];
                if k > 1 {
                    seq = Sequence::join2_with_travel(
                        &seq,
                        &Sequence::singleton(p, y.a),
                        line.cuts[i + k - 1].edge,
                    );
                }
                let bypass = p.dm(x.a, y.b);
                b[k - 1] = Block {
                    time: seq,
                    bridge: y.edge,
                    gain: x.edge + seq.distance + y.edge - bypass,
                    warp: tail_time(x, y, bypass),
                };
            }
        }
        a.hash = key ^ (key >> 32);
    }
    fn pairs(&mut self, record: bool) {
        if self.memo.is_empty() {
            return;
        }
        for (r, a) in self.routes.iter().enumerate() {
            if a.penalty != 0 || a.line.ids.len() == 2 {
                continue;
            }
            for (s, b) in self.routes[..=r].iter().enumerate() {
                if b.penalty != 0 || b.line.ids.len() == 2 {
                    continue;
                }
                let key = a.hash.min(b.hash).rotate_left(23) ^ a.hash.max(b.hash);
                let slot = &mut self.memo[key as usize & 8191];
                if record {
                    *slot = Memo {
                        key,
                        cap: self.pr.cap as u16,
                        tw: self.pr.tw as u16,
                    };
                } else if key == slot.key
                    && self.pr.cap >= slot.cap as i64
                    && self.pr.tw >= slot.tw as i64
                {
                    self.dirty[r] &= !(1 << s);
                    self.dirty[s] &= !(1 << r);
                }
            }
        }
    }
    pub fn run_from_routes(
        &mut self,
        routes: &[Vec<usize>],
        inherited: &[bool],
        hp: Params,
        rng: &mut SmallRng,
    ) -> Vec<Vec<usize>> {
        self.price(hp, 1);
        let m = self.routes.len();
        self.empty.clear();
        self.dirty.fill(!0);
        self.tested.fill(0);
        for r in 0..m {
            let ids = &mut self.routes[r].line.ids;
            ids.clear();
            if r < routes.len() {
                ids.extend_from_slice(&routes[r]);
                if r + 1 == m && routes.len() > m {
                    ids.pop();
                    for extra in &routes[m..] {
                        ids.extend_from_slice(&extra[1..extra.len() - 1]);
                    }
                    ids.push(0);
                }
            } else {
                ids.extend_from_slice(&[0, 0])
            }
            self.epoch += 1;
            self.update(r);
            if inherited.get(r) == Some(&true) && self.routes[r].penalty == 0 {
                self.changed[r] = 0
            }
        }
        self.start = self.epoch;
        self.pairs(false);
        self.search(rng);
        self.export()
    }
    pub fn continue_repair(
        &mut self,
        rng: &mut SmallRng,
        hp: Params,
        factor: usize,
    ) -> Vec<Vec<usize>> {
        self.price(hp, factor);
        self.tested.fill(self.epoch);
        for (r, a) in self.routes.iter_mut().enumerate() {
            if a.penalty != 0 {
                self.epoch += 1;
                self.changed[r] = self.epoch;
                a.penalty = self.pr.load(a.line.load) + self.pr.tw * a.line.warp as i64;
            }
        }
        self.search(rng);
        self.export()
    }
    fn export(&self) -> Vec<Vec<usize>> {
        self.routes
            .iter()
            .filter(|r| r.line.ids.len() > 2)
            .map(|r| r.line.ids.clone())
            .collect()
    }
    pub fn evaluated_metrics(&self) -> (i32, i32, i32) {
        self.routes.iter().fold((0, 0, 0), |(d, w, q), a| {
            (
                d + a.line.dist,
                w + a.line.warp,
                q + (a.line.load - self.pr.max).max(0),
            )
        })
    }
    fn apply(&mut self, mv: Best) {
        let Best { op, r, i, s, j, .. } = mv;
        let cost = |a: &Route| a.line.dist as i64 + a.penalty;
        let before = cost(&self.routes[r]) + if r == s { 0 } else { cost(&self.routes[s]) };
        if r == s {
            let v = &mut self.routes[r].line.ids;
            match op {
                Edit::Slide(k, d) => {
                    if d < i {
                        v[d..i + k].rotate_right(k)
                    } else {
                        v[i..d].rotate_left(k)
                    }
                }
                Edit::Switch(d) => v.swap(i, d),
                Edit::Flip(d) => v[i..=d].reverse(),
                _ => unreachable!(),
            }
        } else {
            let (lo, hi) = self.routes.split_at_mut(r.max(s));
            let (a, b) = (&mut lo[r.min(s)].line.ids, &mut hi[0].line.ids);
            let (a, b) = if r < s { (a, b) } else { (b, a) };
            match op {
                Edit::Cross(k, l) => {
                    let mut temp = [0; 3];
                    temp[..k].copy_from_slice(&a[i..i + k]);
                    a.splice(i..i + k, b[j..j + l].iter().copied());
                    b.splice(j..j + l, temp[..k].iter().copied());
                }
                Edit::Tail => {
                    let mut tail = a.split_off(i);
                    a.extend_from_slice(&b[j..]);
                    b.truncate(j);
                    b.append(&mut tail);
                }
                Edit::Star(iy, jx) => {
                    let x = a.remove(i);
                    let y = b.remove(j);
                    a.insert(iy, y);
                    b.insert(jx, x);
                }
                _ => unreachable!(),
            }
            self.epoch += 1;
            self.update(s);
        }
        self.epoch += 1;
        self.update(r);
        debug_assert_eq!(
            cost(&self.routes[r]) + if r == s { 0 } else { cost(&self.routes[s]) } - before,
            mv.bound,
            "{op:?} {r} {i} {s} {j}"
        );
    }
    fn search(&mut self, rng: &mut SmallRng) {
        self.order.shuffle(rng);
        if self.triples {
            self.descend::<true>()
        } else {
            self.descend::<false>()
        }
        self.pairs(true);
    }
    fn descend<const TRIPLE: bool>(&mut self) {
        let mut credit = 0;
        let mut pass = 0;
        loop {
            pass += 1;
            if pass == 2 {
                credit = -1
            }
            let old = self.epoch;
            for idx in 0..self.order.len() {
                let u = self.order[idx];
                loop {
                    let last = self.tested[u];
                    if last == self.epoch && pass != 2 {
                        break;
                    }
                    self.tested[u] = self.epoch;
                    let (r, i) = (self.owner[u], self.pos[u]);
                    let pr = self.pr;
                    let p = self.data.as_ref();
                    let mut best = Best {
                        op: Edit::None,
                        bound: credit + 1,
                        r,
                        i,
                        s: r,
                        j: i,
                    };
                    let mod_r = self.changed[r];
                    let dirty = self.dirty[r];
                    let fresh = mod_r > last;
                    macro_rules! skip {
                        ($s:expr) => {{
                            let s = $s;
                            let mod_s = self.changed[s];
                            r == s
                                || (!fresh && mod_s <= last)
                                || (last == 0
                                    && mod_r <= self.start
                                    && mod_s <= self.start
                                    && dirty.rotate_right(s as u32) & 1 == 0)
                        }};
                    }
                    for link in &self.near.incoming[u] {
                        let v = link.id as usize;
                        let s = self.owner[v];
                        if skip!(s) {
                            continue;
                        }
                        let j = self.pos[v];
                        directed::<TRIPLE>(
                            p,
                            pr,
                            &self.routes,
                            r,
                            i,
                            s,
                            j + 1,
                            link.distance as i32,
                            &mut best,
                        );
                        if i == 1 {
                            directed::<TRIPLE>(
                                p,
                                pr,
                                &self.routes,
                                s,
                                j,
                                r,
                                1,
                                p.dm(0, v),
                                &mut best,
                            );
                        }
                    }
                    if best.bound > -8 {
                        for &v in &self.near.stars[u] {
                            let v = v as usize;
                            let s = self.owner[v];
                            if skip!(s) {
                                continue;
                            }
                            self.stars
                                .scan(p, pr, &self.routes, r, i, s, self.pos[v], &mut best);
                        }
                    }
                    if pass >= 2 && (pass == 2 || fresh) {
                        if let Some(&s) = self.empty.first() {
                            directed::<TRIPLE>(
                                p,
                                pr,
                                &self.routes,
                                r,
                                i,
                                s,
                                1,
                                p.dm(0, u),
                                &mut best,
                            );
                        }
                    }
                    if fresh
                        && (last != 0
                            || mod_r > self.start
                            || dirty.rotate_right(r as u32) & 1 != 0)
                    {
                        intra(p, pr, &self.routes[r], r, i, &mut best);
                    }
                    if matches!(best.op, Edit::None) {
                        break;
                    }
                    self.apply(best);
                    if credit >= 0 {
                        credit = (credit - best.bound).min(self.limit);
                    }
                    if best.bound >= 0 {
                        break;
                    }
                }
            }
            if pass >= 2 && self.epoch == old {
                break;
            }
        }
    }
}

#[path = "chains.rs"]
mod chains;
