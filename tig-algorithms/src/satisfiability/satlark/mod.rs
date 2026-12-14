// Copyright 2026 Daniil Demin. See README.md for method credits and licenses.
use anyhow::Result;
use serde_json::{Map, Value};
use tig_challenges::satisfiability::{Challenge, Solution};

mod survey;
mod walk;

type Row = [u32; 3];

// Sign is the low bit. All nonzero literals in a row have distinct
// variables. start[l]..start[l + 1] indexes exactly the rows containing l.
struct Formula {
    n: usize,
    rows: Vec<Row>,
    start: Vec<u32>,
    refs: Vec<u32>,
    max_degree: usize,
}

impl Formula {
    // Literal zero is a permanent false, real variables are numbered from 1.
    fn new(ch: &Challenge) -> Self {
        let n = ch.num_variables;
        let mut rows = Vec::with_capacity(ch.clauses.len());
        let mut start = vec![0u32; 2 * n + 3];
        for c in &ch.clauses {
            let (a, b, d) = (c[0], c[1], c[2]);
            if a == -b || a == -d || b == -d {
                continue;
            }
            let code = |l: i32| (l.unsigned_abs() << 1) + (l > 0) as u32;
            let row = [
                code(a),
                if b != a { code(b) } else { 0 },
                if d != a && d != b { code(d) } else { 0 },
            ];
            for l in row {
                start[l as usize] += 1;
            }
            rows.push(row);
        }
        start[0] = 0;
        let mut total = 0;
        let mut max_degree = 0;
        for d in &mut start {
            max_degree = max_degree.max(*d as usize);
            total += *d;
            *d = total;
        }
        let mut refs = vec![0; total as usize];
        for i in (0..rows.len()).rev() {
            let row = &rows[i];
            for &l in row {
                if l != 0 {
                    start[l as usize] -= 1;
                    refs[start[l as usize] as usize] = i as u32;
                }
            }
        }
        Self {
            n,
            rows,
            start,
            refs,
            max_degree,
        }
    }

    fn majority(&self, rng: &mut Stream) -> Vec<u8> {
        let mut x = vec![1; self.n + 1];
        for v in 1..=self.n {
            let [a, b, c] = [self.start[2 * v], self.start[2 * v + 1], self.start[2 * v + 2]];
            x[v] = if c - b == b - a {
                (rng.draw() >> 63) as u8
            } else {
                (c - b > b - a) as u8
            };
        }
        x
    }
    fn defects(&self, x: &[u8]) -> usize {
        self.rows
            .iter()
            .map(|r| {
                let test = |l: u32| x[(l >> 1) as usize] ^ (l as u8 & 1);
                (test(r[0]) & test(r[1]) & test(r[2])) as usize
            })
            .sum()
    }
}

struct Stream(u64);
impl Stream {
    #[inline(always)]
    fn draw(&mut self) -> u64 {
        // Xorshift64* (Marsaglia, Vigna).
        let mut x = self.0;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.0 = x;
        x.wrapping_mul(2685821657736338717)
    }
}

pub fn help() {
    println!("satlark uses fixed settings. Pass null for every track.");
}

pub fn solve_challenge(
    challenge: &Challenge,
    save_solution: &dyn Fn(&Solution) -> Result<()>,
    _hyperparameters: &Option<Map<String, Value>>,
) -> Result<()> {
    // The challenge always generates exactly three literals in 1..=n.
    // Check the boundary before entering unchecked hot paths.
    let n = challenge.num_variables;
    anyhow::ensure!(
        n < 1 << 28
            && challenge.clauses.len() < 1 << 28
            && challenge.clauses.iter().all(
                |c| c.len() == 3 && c.iter().all(|&l| l != 0 && l.unsigned_abs() as usize <= n)
            ),
        "expected 3-SAT"
    );
    let f = Formula::new(challenge);
    let mut rng = Stream(u64::from_le_bytes(challenge.seed[8..16].try_into().unwrap()).max(1));
    let save = |x: &[u8]| {
        save_solution(&Solution {
            variables: x[1..].iter().map(|&v| v != 0).collect(),
        })
    };
    // Give the runtime a complete fallback before any lengthy search.
    if n >= 1000 {
        let fallback = f.majority(&mut Stream(rng.0));
        save(&fallback)?;
        if f.defects(&fallback) == 0 {
            return Ok(());
        }
    }
    let dense = f.rows.len() * 40 > f.n * 167;
    let x = search(&f, dense, &mut rng);
    save(&x)
}

fn search(f: &Formula, dense: bool, rng: &mut Stream) -> Vec<u8> {
    if f.n >= 50000 {
        return survey::large(f, dense, rng);
    }
    if f.n == 0 {
        return vec![1];
    }
    if f.n < 1000 {
        let mut x = f.majority(rng);
        walk::polish(f, &mut x, rng, &walk::WALK, &[(250_000, 0)]);
        return x;
    }
    survey::critical(f, rng)
}
