// Copyright 2026 Daniil Demin. See README.md for method credits and licenses.
use anyhow::Result;
use serde_json::{Map, Value};
use tig_challenges::vehicle_routing::{Challenge, Solution};

mod compression;
mod constructive;
mod genetic;
mod individual;
mod loader_tig;
mod local_search;
mod master;
mod near;
mod params;

mod population;
mod pred_queue;
mod problem;
mod sequence;

// All five tracks have capacity 200. Exact ceiling on the challenge's
// demand range (and up to any total below 2^32 - 200).
fn fleet_lower_bound(demand: i64) -> usize {
    (((demand as u64 + 199) * 1_374_389_535) >> 38) as usize
}

// Maintain a bounded max heap in the prefix. Only accepted keys sift.
fn smallest(v: &mut [u64], k: usize) {
    if k == 0 || k >= v.len() {
        return;
    }
    let (head, tail) = v.split_at_mut(k);
    for i in 1..k {
        let mut h = i;
        while h != 0 {
            let parent = (h - 1) >> 1;
            if head[parent] >= head[h] {
                break;
            }
            head.swap(h, parent);
            h = parent;
        }
    }
    for &x in tail.iter() {
        if x >= head[0] {
            continue;
        }
        let mut i = 0;
        while i * 2 + 1 < k {
            let mut child = i * 2 + 1;
            if child + 1 < k && head[child + 1] > head[child] {
                child += 1;
            }
            if head[child] <= x {
                break;
            }
            head[i] = head[child];
            i = child;
        }
        head[i] = x;
    }
}
// Solomon I1 in the order used by c002. The candidate score is the
// depot distance minus the extra travel. Ties go to smaller id, then
// earlier gap. The backward latest-start pass replaces suffix replay.
fn initial(c: &Challenge) -> Solution {
    let n = c.num_nodes;
    let d = &c.distance_matrix;
    let mut seeds: Vec<_> = (1..n).collect();
    seeds.sort_unstable_by_key(|&i| (d[0][i], i));
    let mut remaining: Vec<_> = (1..n).collect();
    let mut loc: Vec<_> = (0..n).map(|i| i.wrapping_sub(1)).collect();
    let mut depart = vec![0; n + 2];
    let mut late = vec![0; n + 2];
    let mut routes = Vec::with_capacity(c.fleet_size);
    while let Some(seed) = seeds.pop() {
        if loc[seed] == usize::MAX {
            continue;
        }
        let mut r = vec![0, 0];
        let mut spare = c.max_capacity;
        let (mut v, mut at) = (seed, 1);
        while v != 0 {
            spare -= c.demands[v];
            let ix = loc[v];
            remaining.swap_remove(ix);
            if ix < remaining.len() {
                loc[remaining[ix]] = ix;
            }
            loc[v] = usize::MAX;
            r.insert(at, v);
            let last = r.len() - 1;
            for i in 1..last {
                depart[i] =
                    (depart[i - 1] + d[r[i - 1]][r[i]]).max(c.ready_times[r[i]]) + c.service_time;
            }
            late[last] = c.due_times[0];
            for i in (1..last).rev() {
                late[i] = c.due_times[r[i]].min(late[i + 1] - d[r[i]][r[i + 1]] - c.service_time);
            }
            v = 0;
            let mut best = i32::MIN;
            for &x in &remaining {
                if c.demands[x] > spare {
                    continue;
                }
                let row = &d[x];
                if row[0] + 1 < best {
                    continue;
                }
                for i in 1..=last {
                    let (a, b) = (r[i - 1], r[i]);
                    let arrival = depart[i - 1] + row[a];
                    if arrival > c.due_times[x] {
                        break;
                    }
                    let score = row[0] + d[a][b] - row[a] - row[b];
                    if (score > best || (score == best && x < v))
                        && arrival.max(c.ready_times[x]) + c.service_time + row[b] <= late[i]
                    {
                        best = score;
                        v = x;
                        at = i;
                    }
                }
            }
        }
        routes.push(r);
    }
    Solution { routes }
}

struct Archive<'a> {
    c: &'a Challenge,
    callback: &'a dyn Fn(&Solution) -> Result<()>,
    base: i32,
    best: i32,
    goal: Option<i32>,
}
impl Archive<'_> {
    fn quality(&self) -> i32 {
        (((self.base - self.best) as f64 / self.base as f64) * 1e6).round() as i32
    }
    fn publish(&mut self, s: &Solution) -> Result<bool> {
        let cost = self.c.evaluate_total_distance(s)?;
        if cost < self.best {
            (self.callback)(s)?;
            self.best = cost;
        }
        Ok(self.goal.is_some_and(|q| self.quality() >= q))
    }
}

#[derive(Clone, Copy)]
struct Plan {
    phases: usize,
    size: usize,
    width: usize,
    budget: usize,
    boost: usize,
    chains: usize,
    star: usize,
    warm: usize,
    polar: usize,
    shake: usize,
}
impl Plan {
    fn new(n: usize, hp: &Option<Map<String, Value>>) -> Self {
        let int = |key: &str, d: usize, max: usize| {
            hp.as_ref()
                .and_then(|v| v.get(key))
                .and_then(Value::as_u64)
                .map_or(d, |x| (x as usize).min(max))
        };
        // More, shorter sector passes on the largest tracks. On smaller
        // instances, spend the extra passes on late population restarts.
        let (phases, size, budget, width, star) = match n {
            600 => (54, 175, 225, 11, 13),
            800 => (80, 188, 254, 11, 13),
            1000 => (21, 188, 162, 11, 13),
            2000 => (9, 189, 132, 10, 12),
            _ => (10, 189, 132, 10, 12),
        };
        Self {
            phases: int("phases", phases, 128),
            size: int("size", size, 350).max(60),
            width: int("width", width, 44).max(4),
            budget: int("budget", budget, 900).max(8),
            boost: int("boost", 1, 4),
            chains: int("chains", 1, 4),
            star: int("star", star, 60),
            warm: int("warm", 2, 2),
            polar: int("polar", 3, 3),
            shake: int("shake", if n <= 800 { 12 } else { 5 }, 100),
        }
    }
}
pub fn solve_challenge(
    challenge: &Challenge,
    save_solution: &dyn Fn(&Solution) -> Result<()>,
    hyperparameters: &Option<Map<String, Value>>,
) -> Result<()> {
    let c = challenge;
    let mut s = initial(c);
    let base = c.evaluate_total_distance(&s)?;
    let number = |k: &str| {
        hyperparameters
            .as_ref()
            .and_then(|m| m.get(k))
            .and_then(Value::as_f64)
    };
    let goal = if number("early_stop") == Some(0.) {
        None
    } else {
        number("target_quality").map(|v| {
            if v > 1.0 {
                v.round() as i32
            } else {
                (v * 1e6).round() as i32
            }
        })
    };
    let mut a = Archive {
        c,
        callback: save_solution,
        base,
        best: i32::MAX,
        goal,
    };
    let plan = Plan::new(c.num_nodes, hyperparameters);
    if a.publish(&s)?
        || plan.phases == 0
        || c.num_nodes < 5
        || c.max_capacity != 200
        || c.num_nodes > 65535
    {
        return Ok(());
    }
    master::optimize(&mut a, &mut s, plan)
}
pub fn help() {
    println!("Routeforge: null for distance optimization, target_quality as a fraction for stopping, early_stop 0 disables stopping.");
}
