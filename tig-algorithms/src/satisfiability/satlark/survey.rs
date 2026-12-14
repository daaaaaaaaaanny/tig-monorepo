use super::{walk, Formula, Stream};

type Tile = [[u32; 4]; 3];
type Messages = [[f32; 4]; 3];

#[inline(always)]
fn floor(x: f32, a: f32) -> f32 {
    if x > a {
        x
    } else {
        a
    }
}

// A lane stores one clause. Each cavity excludes the edge about to change.
// Scatter the new product directly instead of multiplying in a ratio.
#[inline(never)]
fn sweep<const DAMP: bool>(lit: &[Tile], msg: &mut [Messages], products: &mut [f32], damp: f32) {
    let ptr = products.as_mut_ptr();
    for (tile, factors) in lit.iter().zip(msg) {
        let mut cavities = [[0.; 4]; 3];
        let mut ix = [[ptr; 4]; 3];
        let mut warn = [[0.; 4]; 3];
        // SAFETY: Survey::new allocates both polarities of every literal
        // in the tiles, including all private constant pairs.
        unsafe {
            for j in 0..3 {
                for i in 0..4 {
                    let l = tile[j][i] as usize;
                    ix[j][i] = ptr.add(l);
                    let rest = *ptr.add(l) / factors[j][i];
                    let opp = *ptr.add(l ^ 1);
                    let force = (1. - opp) * rest;
                    cavities[j][i] = rest;
                    warn[j][i] = force / floor(force + opp, 1e-30);
                }
            }
            for j in 0..3 {
                let b = warn[[1, 2, 0][j]];
                let c = warn[[2, 0, 1][j]];
                for i in 0..4 {
                    let keep = floor(1. - b[i] * c[i], 0.000001);
                    let keep = if DAMP {
                        keep + (factors[j][i] - keep) * damp
                    } else {
                        keep
                    };
                    factors[j][i] = keep;
                    *ix[j][i] = keep * cavities[j][i];
                }
            }
        }
    }
}

fn reset(lit: &[Tile], msg: &[Messages], p: &mut [f32], h: &[[f32; 2]]) {
    for (pair, last) in p.chunks_exact_mut(2).zip(h) {
        pair[0] = 1. - last[0];
        pair[1] = 1. - last[1];
    }
    for (tile, ms) in lit.iter().zip(msg) {
        for j in 0..3 {
            for i in 0..4 {
                // SAFETY: same tile and product layout as in sweep.
                unsafe {
                    *p.get_unchecked_mut(tile[j][i] as usize) *= ms[j][i];
                }
            }
        }
    }
}

fn reinforce<const SCALE_FIRST: bool>(p: &mut [f32], h: &mut [[f32; 2]], lg: f32, fade: f32) {
    for (pair, last) in p.chunks_exact_mut(2).zip(h).skip(1) {
        let a = pair[0];
        let b = pair[1];
        let common = a * b;
        let norm = floor(a + b - common, 1e-30);
        // Keep one rounding convention per trajectory. Factoring out
        // the inverse on restarts gives different f32 initializations.
        let k = if SCALE_FIRST {
            lg / norm
        } else {
            lg * (1. / norm)
        };
        let left = last[0] * fade + k * (b - common);
        let right = last[1] * fade + k * (a - common);
        pair[0] = a * ((1. - left) / (1. - last[0]));
        pair[1] = b * ((1. - right) / (1. - last[1]));
        *last = [left, right];
    }
}

struct Survey {
    lit: Vec<Tile>,
    msg: Vec<Messages>,
    h: Vec<[f32; 2]>,
    p: Vec<f32>,
}
impl Survey {
    fn new(f: &Formula) -> Self {
        // Zero has its own permanent opposite field. Pad a collision with
        // constants so no two real occurrences in a tile update the same word.
        let mut lit = Vec::with_capacity((f.rows.len() >> 2) + 32);
        let mut tile = [[1u32; 4]; 3];
        let mut used = 0;
        let mut extra = 2 * f.n + 2;
        let mut seen = vec![usize::MAX; f.n * 2 + 2];
        for &row in &f.rows {
            if used == 4 || row.iter().any(|&l| l != 0 && seen[l as usize] == lit.len()) {
                lit.push(tile);
                tile = [[1; 4]; 3];
                used = 0;
            }
            for j in 0..3 {
                tile[j][used] = if row[j] == 0 {
                    extra += 2;
                    (extra - 2) as u32
                } else {
                    row[j]
                };
                seen[row[j] as usize] = lit.len();
            }
            used += 1;
        }
        if used != 0 {
            lit.push(tile);
        }
        let msg = vec![[[0.75; 4]; 3]; lit.len()];
        let mut h = vec![[0., 0.]; extra >> 1];
        for pair in &mut h[f.n + 1..] {
            *pair = [0., 1.];
        }
        h[0] = [0., 1.];
        let mut p = vec![1.; extra];
        reset(&lit, &msg, &mut p, &h);
        Self { lit, msg, h, p }
    }

    fn decode(&self, x: &mut [u8]) {
        for (out, pair) in x[1..].iter_mut().zip(self.p[2..].chunks_exact(2)) {
            *out = (pair[0] > pair[1]) as u8;
        }
    }
}

pub(super) fn large(f: &Formula, dense: bool, rng: &mut Stream) -> Vec<u8> {
    let mut best = vec![1; f.n + 1];
    let mut x = best.clone();
    for round in 0..2 {
        let (base, slope, mix, check, stop, cap) = if round == 1 {
            (0.066, 0.00075, 0.10, 72, 230, 224)
        } else if dense {
            (0.086, 0.00082, 0.10, 56, 280, 128)
        } else {
            (0.195, 0.002, 0.14, 32, 260, 80)
        };
        // Restart with gentler reinforcement only after the first round fails.
        let mut sp = Survey::new(f);
        let mut low = usize::MAX;
        let mut last = 0;
        for it in 1..=cap {
            sweep::<false>(&sp.lit, &mut sp.msg, &mut sp.p, 0.);
            let amount = (base + slope * it as f32).min(0.5);
            reinforce::<true>(&mut sp.p, &mut sp.h[..=f.n], mix * amount, 1. - mix);
            if it & 15 == 0 {
                reset(&sp.lit, &sp.msg, &mut sp.p, &sp.h);
            }
            if it >= check && it & 7 == 0 {
                sp.decode(&mut x);
                let u = f.defects(&x);
                if u < low {
                    low = u;
                    last = it;
                    best.copy_from_slice(&x);
                    if u <= stop
                        && (u == 0 || walk::polish(f, &mut x, rng, &walk::CLEANUP, &[(180_000, 0)]))
                    {
                        return x;
                    }
                } else if it >= last + 16 {
                    break;
                }
            }
        }
        if walk::polish(
            f,
            &mut best,
            rng,
            &walk::CLEANUP,
            &[(2_000_000, 15), (12_000_000, 0)],
        ) {
            break;
        }
    }
    best
}

// Bethe complexity at a nearly stationary, unreinforced survey.
// This is a ranking signal. A low estimate is never an UNSAT proof.
impl Survey {
    fn complexity(&mut self) -> f64 {
        for i in 1..=48 {
            sweep::<true>(&self.lit, &mut self.msg, &mut self.p, 0.16);
            if i & 7 == 0 {
                reset(&self.lit, &self.msg, &mut self.p, &self.h);
            }
        }
        let mut sigma = 0.;
        for pair in self.p.chunks_exact(2) {
            let a = pair[0] as f64;
            let b = pair[1] as f64;
            sigma += (a + b - a * b).ln();
        }
        for (tile, msg) in self.lit.iter().zip(&self.msg) {
            for lane in 0..4 {
                let mut fail = 1.;
                for j in 0..3 {
                    let l = tile[j][lane] as usize;
                    let a = self.p[l] as f64 / msg[j][lane] as f64;
                    let b = self.p[l ^ 1] as f64;
                    let pressure = a * (1. - b);
                    fail *= pressure / (pressure + b);
                }
                sigma -= 2. * (1. - fail).ln();
            }
        }
        sigma
    }

    fn focus<const SCALE_FIRST: bool>(
        &mut self,
        f: &Formula,
        ramp: (f32, f32, f32, f32, usize),
    ) -> Vec<u8> {
        let (base, slope, damping, mix, cap) = ramp;
        let mut x = vec![1; f.n + 1];
        let mut best = x.clone();
        let mut low = usize::MAX;
        for i in 1..=cap {
            sweep::<true>(&self.lit, &mut self.msg, &mut self.p, damping);
            let g = base + slope * i as f32;
            reinforce::<SCALE_FIRST>(&mut self.p, &mut self.h[..=f.n], mix * g, 1. - mix);
            if i & 15 == 0 {
                reset(&self.lit, &self.msg, &mut self.p, &self.h);
            }
            if i & 7 == 0 && i >= 48 {
                self.decode(&mut x);
                let u = f.defects(&x);
                if u < low {
                    low = u;
                    best.copy_from_slice(&x);
                    if u <= 1 {
                        break;
                    }
                }
            }
        }
        best
    }
}

pub(super) fn critical(f: &Formula, rng: &mut Stream) -> Vec<u8> {
    let mut screen = Survey::new(f);
    let sigma = screen.complexity();
    let potential = if sigma.is_finite() {
        sigma * 1000. / f.n as f64
    } else {
        1.5
    };
    if potential < 1.10 {
        let mut x = vec![1; f.n + 1];
        screen.decode(&mut x);
        return x;
    }
    drop(screen);
    const BASE: (f32, f32, f32, f32, usize) = (0.055, 0.00016, 0.08, 0.10, 216);
    // Probe settings are separate from the main trajectory. Each restart
    // changes the field ramp and mix or the break law, keeping the base seed.
    // Each tuple is initial strength, growth per sweep, message damping,
    // reinforcement mixing and maximum sweeps.
    for ramp in [
        (0.0348, 0.000118, 0.16, 0.08, 336),
        (0.0544, 0.000174, 0.035, 0.12, 224),
        (0.0236, 0.000086, 0.16, 0.12, 400),
        (0.032, 0.00014, 0., 0.14, 328),
        (0.046, 0.00015, 0.16, 0.14, 272),
        (0.0208, 0.000078, 0.035, 0.08, 416),
        (0.024, 0.00012, 0.08, 0.08, 368),
    ] {
        let mut probe = Survey::new(f).focus::<false>(f, ramp);
        if walk::polish(
            f,
            &mut probe,
            &mut Stream(rng.0),
            &walk::PROBE,
            &[(1 << 18, 0)],
        ) {
            return probe;
        }
    }
    let mut probe = Survey::new(f).focus::<false>(f, BASE);
    // At 7,500 variables shift part of the intermediate budget from
    // extending a stalled 2.2 walk to the more selective 2.3 start.
    let middle = f.n > 6000 && f.n <= 8500;
    let pivot = if middle { 1.8 } else { 2.1 };
    let quick = if potential < 1.6 {
        4
    } else if f.n <= 6000 || potential < pivot {
        24
    } else {
        105
    };
    if walk::polish(
        f,
        &mut probe,
        &mut Stream(rng.0),
        &walk::PROBE,
        &[(quick << 20, 0)],
    ) {
        return probe;
    }
    let mut x = Survey::new(f).focus::<true>(f, BASE);
    // Stop at the first failed residual gate. Reserve the long tail for
    // larger estimates of cluster complexity and larger problem sizes.
    let (unit, gate) = if f.n <= 6000 {
        (1, 2)
    } else if f.n <= 8500 {
        (2, 3)
    } else {
        (4, 5)
    };
    let scale = if potential < 1.40 {
        6
    } else if potential < 1.65 {
        if middle {
            24
        } else {
            40
        }
    } else if potential < 2.2 {
        if middle {
            64
        } else {
            140
        }
    } else {
        360
    };
    let cap = (scale * unit) << 20;
    let steps = [
        (cap.min(12 << 20), gate + 4),
        (cap.min(40 << 20), gate + 1),
        (cap.min(100 << 20), gate),
        (cap.min(250 << 20), 2),
        (cap, 0),
    ];
    walk::polish(f, &mut x, rng, &walk::WALK, &steps);
    x
}
