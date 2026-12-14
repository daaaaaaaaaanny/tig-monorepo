// Copyright 2026 Daniil Demin. Directed granular neighborhoods for c002.
use super::{params::Params, problem::Problem, smallest};

#[derive(Clone, Copy)]
pub struct Link {
    pub id: u16,
    pub distance: i16,
}
pub struct Near {
    pub incoming: Vec<Vec<Link>>,
    pub stars: Vec<Vec<u16>>,
}

// On the master, restrict both lists to expanding 64-unit grid rings.
// Keep the TIG distance table borrowed. Compressed districts are small
// and have directed arcs between chain endpoints, so consider all IDs.
fn pool(grid: &[Vec<usize>], x: i32, y: i32, out: &mut Vec<usize>) {
    let (x, y) = (x >> 6, y >> 6);
    out.clear();
    for h in 0i32..16 {
        for r in (y - h).max(0)..=(y + h).min(15) {
            for c in (x - h).max(0)..=(x + h).min(15) {
                if (r - y).abs().max((c - x).abs()) == h {
                    out.extend_from_slice(&grid[(r * 16 + c) as usize]);
                }
            }
        }
        if out.len() >= 170 {
            break;
        }
    }
}
impl Near {
    pub fn new(p: &Problem, hp: Params) -> Self {
        let n = p.nb_nodes;
        let mut grid = vec![Vec::new(); if p.borrowed.is_some() { 256 } else { 0 }];
        let mut ids: Vec<_> = (1..n).collect();
        if !grid.is_empty() {
            for (i, &(x, y)) in p.node_positions.iter().enumerate().skip(1) {
                grid[((y >> 6) * 16 + (x >> 6)) as usize].push(i);
            }
        }
        let mut incoming = Vec::with_capacity(n);
        let mut stars = Vec::with_capacity(n);
        incoming.push(Vec::new());
        stars.push(Vec::new());
        let mut rank = Vec::with_capacity(n);
        let mut cap = Vec::with_capacity(n);
        for i in 1..n {
            if !grid.is_empty() {
                let (x, y) = p.node_positions[i];
                pool(&grid, x, y, &mut ids);
            }
            rank.clear();
            cap.clear();
            let a = p.nd(i);
            let row = p.distance_column(i);
            for &j in &ids {
                if j == i {
                    continue;
                }
                let b = p.nd(j);
                let d = row[j];
                let wait = (a.start_tw - d - b.end_tw - b.service_time).max(0);
                let late = (b.start_tw + b.service_time + d - a.end_tw).max(0);
                let k = 10 * d + 2 * wait + 14 * late;
                rank.push(((k as u64) << 16) | j as u64);
                let diff = (a.demand - b.demand).abs();
                let s = d + diff * 6 + (diff - 10).max(0) * 10;
                cap.push(((s as u64) << 16) | j as u64);
            }
            let kw = rank.len().min(hp.granularity);
            smallest(&mut rank, kw);
            rank[..kw].sort_unstable();
            incoming.push(
                rank[..kw]
                    .iter()
                    .map(|&k| {
                        let id = k as u16;
                        Link {
                            id,
                            distance: row[id as usize] as i16,
                        }
                    })
                    .collect(),
            );
            let sw = cap.len().min(hp.granularity2);
            smallest(&mut cap, sw);
            cap[..sw].sort_unstable();
            stars.push(
                cap[..sw]
                    .iter()
                    .map(|&k| k as u16)
                    .filter(|&v| (v as usize) < i)
                    .collect(),
            );
        }
        Self { incoming, stars }
    }
}
