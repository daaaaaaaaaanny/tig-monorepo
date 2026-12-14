// Derived from murelan, copyright 2026 tilk, and hgs_epure, FP Labs.
// Modifications copyright 2026 Daniil Demin. See README.md.
use super::genetic::{Genetic, REPAIR_FACTORS};
use super::individual::Individual;
use super::local_search::LocalSearch;
use super::params::Params;
use super::problem::Problem;
use super::{loader_tig::TigLoader, Archive, Plan};
use anyhow::Result;
use rand::rngs::SmallRng;
use rand::seq::SliceRandom;
use rand::{Rng, SeedableRng};

use std::sync::Arc;
use tig_challenges::vehicle_routing::*;

/// A route is `[depot, clients..., depot]`, so the client count is `len - 2`.
#[inline]
fn nb_clients_in_route(route: &[usize]) -> usize {
    route.len().saturating_sub(2)
}

fn route_barycenter(data: &Problem, route: &[usize]) -> (f64, f64) {
    let mut sx = 0.0;
    let mut sy = 0.0;
    let mut cnt = 0usize;
    for &id in route.iter().skip(1).take(nb_clients_in_route(route)) {
        sx += data.node_positions[id].0 as f64;
        sy += data.node_positions[id].1 as f64;
        cnt += 1;
    }
    (sx / cnt as f64, sy / cnt as f64)
}

// A moving radial partition keeps outbound and return legs together.
// The origin wanders away from the depot on later passes, so boundary
// routes meet different neighbors even after the incumbent stabilizes.
fn sectors(
    data: &Problem,
    routes: &[Vec<usize>],
    k: usize,
    phase: usize,
    rng: &mut SmallRng,
) -> Vec<Vec<usize>> {
    let radius = match phase & 3 {
        0 => 0,
        1 => 45,
        2 => 100,
        _ => 200,
    };
    let ox = 500. + rng.gen_range(-radius..=radius) as f64;
    let oy = 500. + rng.gen_range(-radius..=radius) as f64;
    let mut angles: Vec<_> = routes
        .iter()
        .enumerate()
        .map(|(i, r)| {
            let (x, y) = route_barycenter(data, r);
            ((y - oy).atan2(x - ox), i)
        })
        .collect();
    angles.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
    let shift = rng.gen_range(0..angles.len());
    angles.rotate_left(shift);
    let mut groups = vec![Vec::new(); k.min(angles.len())];
    let mut size = 0;
    let mut idx = 0;
    for (_, id) in angles {
        let count = nb_clients_in_route(&routes[id]);
        if !groups[idx].is_empty()
            && idx + 1 < groups.len()
            && (size + (count >> 1)) * groups.len() >= (data.nb_nodes - 1) * (idx + 1)
        {
            idx += 1
        }
        groups[idx].push(id);
        size += count;
    }
    groups.retain(|g| !g.is_empty());
    groups.shuffle(rng);
    groups
}

fn cluster_route_indices(
    data: &Problem,
    routes: &[Vec<usize>],
    k: usize,
    rng: &mut SmallRng,
) -> Vec<Vec<usize>> {
    let m = routes.len();
    if m == 0 {
        return Vec::new();
    }
    debug_assert!(
        routes.iter().all(|r| r.len() > 2),
        "Reverse-mode decomposition should not receive empty routes"
    );
    let kk = k.max(1).min(m);

    let barycenters: Vec<(f64, f64)> = routes.iter().map(|r| route_barycenter(data, r)).collect();
    let route_clients: Vec<usize> = routes.iter().map(|r| nb_clients_in_route(r)).collect();

    let mut route_indices: Vec<usize> = (0..m).collect();
    route_indices.shuffle(rng);
    let center_routes: Vec<usize> = route_indices[..kk].to_vec();

    let mut assigned = vec![false; m];
    let mut clusters: Vec<Vec<usize>> = vec![Vec::new(); kk];
    let mut cluster_clients: Vec<usize> = vec![0; kk];

    for c in 0..kk {
        let rid = center_routes[c];
        assigned[rid] = true;
        clusters[c].push(rid);
        cluster_clients[c] += route_clients[rid];
    }

    let ordered_candidates: Vec<Vec<usize>> = center_routes
        .iter()
        .map(|&center_rid| {
            let (cx, cy) = barycenters[center_rid];
            let mut cand: Vec<(f64, usize)> = (0..m)
                .filter(|&rid| rid != center_rid)
                .map(|rid| {
                    let (x, y) = barycenters[rid];
                    let dx = x - cx;
                    let dy = y - cy;
                    (dx * dx + dy * dy, rid)
                })
                .collect();
            cand.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
            cand.into_iter().map(|(_, rid)| rid).collect()
        })
        .collect();

    let mut candidate_pos = vec![0usize; kk];
    let mut remaining = m - kk;
    while remaining > 0 {
        let mut best_cluster: Option<usize> = None;

        for c in 0..kk {
            while candidate_pos[c] < ordered_candidates[c].len()
                && assigned[ordered_candidates[c][candidate_pos[c]]]
            {
                candidate_pos[c] += 1;
            }
            if candidate_pos[c] == ordered_candidates[c].len() {
                continue;
            }
            if best_cluster.is_none() || cluster_clients[c] < cluster_clients[best_cluster.unwrap()]
            {
                best_cluster = Some(c);
            }
        }

        let c = best_cluster.expect("At least one cluster should still have assignable routes");
        let rid = ordered_candidates[c][candidate_pos[c]];
        candidate_pos[c] += 1;
        assigned[rid] = true;
        clusters[c].push(rid);
        cluster_clients[c] += route_clients[rid];
        remaining -= 1;
    }

    clusters
}

/// Builds a standalone `Problem` over `clients`, plus the local-to-global node index map.
/// Local index 0 is always the depot, so `local_to_global[0] == 0`.
fn build_subproblem(
    data: &Problem,
    clients: &[usize],
    vehicles_hint: usize,
) -> (Problem<'static>, Vec<usize>) {
    let mut local_to_global = Vec::with_capacity(clients.len() + 1);
    local_to_global.push(0);
    local_to_global.extend_from_slice(clients);

    let nb_nodes = local_to_global.len();
    let mut node_positions = Vec::with_capacity(nb_nodes);
    let mut node_data = Vec::with_capacity(nb_nodes);
    for &gid in &local_to_global {
        node_positions.push(data.node_positions[gid]);
        node_data.push(data.node_data[gid]);
    }

    let mut distance_matrix = vec![0i32; nb_nodes * nb_nodes];
    for i in 0..nb_nodes {
        let gi = local_to_global[i];
        for j in 0..nb_nodes {
            let gj = local_to_global[j];
            distance_matrix[i * nb_nodes + j] = data.dm(gi, gj);
        }
    }

    let total_demand: i64 = clients.iter().map(|&id| data.nd(id).demand as i64).sum();
    let lb_vehicles = super::fleet_lower_bound(total_demand);
    let nb_vehicles = vehicles_hint
        .max(lb_vehicles)
        .max(1)
        .min(clients.len().max(1));
    // Root and induced Euclidean matrices are symmetric.
    let distance_matrix_transposed = Vec::new();

    (
        Problem {
            borrowed: None,
            seed: data.seed,
            nb_nodes,
            nb_vehicles,
            lb_vehicles,
            fixed_distance_offset: 0,
            max_capacity: data.max_capacity,
            distance_matrix,
            distance_matrix_transposed,
            node_positions,
            node_data,
        },
        local_to_global,
    )
}

fn map_sub_routes_to_global(
    sub_routes: &[Vec<usize>],
    local_to_global: &[usize],
) -> Vec<Vec<usize>> {
    sub_routes
        .iter()
        .map(|r| r.iter().map(|&lid| local_to_global[lid]).collect())
        .collect()
}

fn settle(ls: &mut LocalSearch, hp: Params, s: &Solution, rng: &mut SmallRng) -> Option<Solution> {
    let mut routes = ls.run_from_routes(&s.routes, &[], hp, rng);
    for f in REPAIR_FACTORS {
        let (_, t, l) = ls.evaluated_metrics();
        if t == 0 && l == 0 {
            break;
        }
        routes = ls.continue_repair(rng, hp, f);
    }
    let (_, t, l) = ls.evaluated_metrics();
    (t == 0 && l == 0).then_some(Solution { routes })
}
fn hopeless(a: &Archive, phase: usize) -> bool {
    let Some(q) = a.goal else { return false };
    let small = a.c.num_nodes <= 1000;
    let potential = match phase {
        0 => {
            if small {
                86500
            } else {
                67500
            }
        }
        1 => {
            if small {
                55000
            } else {
                42500
            }
        }
        2 => {
            if small {
                38000
            } else {
                30000
            }
        }
        3 => {
            if small {
                28500
            } else {
                22500
            }
        }
        4..=5 => {
            if small {
                22500
            } else {
                17000
            }
        }
        6..=9 => 14000,
        10..=16 => 9500,
        _ => 6250,
    };
    a.quality().saturating_add(potential) < q
}

pub(super) fn optimize(a: &mut Archive, state: &mut Solution, plan: Plan) -> Result<()> {
    let c = a.c;
    let n = c.num_nodes;
    let p = Arc::new(TigLoader::load(c));
    let mut rng = SmallRng::from_seed(p.seed);
    let mut root = Params::preset(3, &p);
    root.granularity = 38;
    root.granularity2 = 54;
    root.allow_swap3 = true;
    let mut ls = LocalSearch::new(Arc::clone(&p), root);
    let mut map = vec![0; n];
    // Guaranteed feasible descent before trying any penalized detours.
    root.penalty_tw = 10000;
    root.penalty_capa = 10000;
    root.max_credit_deterioration = 0;
    if let Some(x) = settle(&mut ls, root, state, &mut rng) {
        if c.evaluate_total_distance(&x)? < a.best {
            *state = x;
            if a.publish(state)? {
                return Ok(());
            }
        }
    }
    for phase in 0..=plan.phases {
        // Warm master polish, also allowing a penalized detour and a repair.
        root.penalty_tw = if phase & 1 == 0 { 8 } else { 3 };
        root.penalty_capa = if phase & 1 == 0 { 32 } else { 16 };
        root.max_credit_deterioration = if phase == 0 { 16 } else { 26 };
        if let Some(result) = settle(&mut ls, root, state, &mut rng) {
            if c.evaluate_total_distance(&result)? <= a.best {
                *state = result;
                if a.publish(state)? {
                    return Ok(());
                }
            }
        }
        for _ in 0..plan.chains {
            let gain = ls.chains(state, &mut rng);
            if gain == 0 {
                break;
            }
            debug_assert_eq!(c.evaluate_total_distance(state)?, a.best - gain);
            if a.publish(state)? {
                return Ok(());
            }
        }
        if phase == 0 {
            // Use spare early work to explore softer objectives from the
            // best valid master. Never keep a failed repair.
            for (tw, cap) in [(3, 14), (2, 8), (4, 18)] {
                root.penalty_tw = tw;
                root.penalty_capa = cap;
                root.max_credit_deterioration = 35;
                if let Some(y) = settle(&mut ls, root, state, &mut rng) {
                    if c.evaluate_total_distance(&y)? < a.best {
                        *state = y;
                        if a.publish(state)? {
                            return Ok(());
                        }
                    }
                }
            }
        }
        if phase == plan.phases || hopeless(a, phase) {
            break;
        }
        let target = match phase & 3 {
            1 => plan.size + 32,
            2 => plan.size - 28,
            _ => plan.size,
        };
        let k = ((n as f64 / target as f64).round() as usize).max(1);
        let groups = if (phase & 1 == 0 && plan.polar == 1)
            || plan.polar == 2
            || (plan.polar == 3 && phase & 3 != 2)
        {
            sectors(&p, &state.routes, k, phase, &mut rng)
        } else {
            cluster_route_indices(&p, &state.routes, k, &mut rng)
        };
        let mut merged = Vec::with_capacity(c.fleet_size);
        let mut spare = c.fleet_size - state.routes.len();
        for (idx, group) in groups.iter().enumerate() {
            let mut clients = Vec::with_capacity(target + 30);
            let mut seed = Vec::with_capacity(group.len());
            for &r in group {
                let ids = &state.routes[r];
                for &v in &ids[1..ids.len() - 1] {
                    clients.push(v);
                    map[v] = clients.len();
                }
                seed.push(ids.iter().map(|&v| map[v]).collect::<Vec<_>>());
            }
            if clients.len() >= 5 {
                let (sub, ids) = build_subproblem(&p, &clients, group.len() + spare.min(2));
                let level = if phase < 3 || (n >= 2000 && phase == 3) {
                    2
                } else if phase < 8 {
                    3
                } else if n <= 800 && phase >= 18 && phase & 3 == 2 {
                    5
                } else {
                    4
                };
                let mut hp = Params::preset(level, &sub);
                hp.allow_swap3 = plan.boost >= 2 || (plan.boost == 1 && phase & 3 == 3);
                hp.granularity = plan.width;
                hp.granularity2 = plan.star;
                hp.max_it_noimprov = match level {
                    2 => plan.budget * 3 >> 2,
                    3 => plan.budget,
                    5 => plan.budget * 3,
                    _ => plan.budget + 60,
                };
                if level == 5 {
                    hp.mu_start = 32;
                    hp.lambda = 12;
                }
                if level == 4 && n >= 1000 {
                    hp.mu = 11;
                    hp.mu_start = 14;
                }
                hp.max_it_total = hp.max_it_noimprov * 5;
                hp.max_credit_deterioration = 18;
                hp.shake = plan.shake;
                if level >= 3 && phase & 1 == 0 && n <= 1000 {
                    hp.granularity += 3;
                    hp.granularity2 += 5;
                }
                let prev = Individual::new_from_routes(&sub, &hp, seed.clone());
                let mut ga = Genetic::new(sub, hp);
                if plan.warm == 1 || (plan.warm == 2 && phase >= 6 && phase & 1 != 0) {
                    ga.inherited.push(seed.clone());
                }
                if let Some(result) = ga.run(&mut rng, None, Some(&seed)) {
                    if result.cost < prev.cost && result.routes.len() <= spare + group.len() {
                        spare = spare + group.len() - result.routes.len();
                        merged.append(&mut map_sub_routes_to_global(&result.routes, &ids));
                        let mut snapshot = merged.clone();
                        for g in &groups[idx + 1..] {
                            snapshot.extend(g.iter().map(|&r| state.routes[r].clone()));
                        }
                        if a.publish(&Solution { routes: snapshot })? {
                            return Ok(());
                        }
                        continue;
                    }
                }
            }
            merged.extend(group.iter().map(|&r| state.routes[r].clone()));
        }
        state.routes = merged;
    }
    Ok(())
}
