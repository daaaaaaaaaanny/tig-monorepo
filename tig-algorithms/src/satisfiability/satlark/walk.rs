use super::{Formula, Stream};

// floor(2^24 / (break + 1)^exponent), clamped at break 31.
// Three weights fit in u32. Every actual variable has positive mass.
pub(super) const WALK: [u32; 32] = [
    16777216, 3651353, 1496418, 794672, 486391, 325677, 232008, 172950, 133470, 105857, 85833,
    70879, 59435, 50493, 43382, 37640, 32940, 29048, 25790, 23038, 20693, 18680, 16940, 15426,
    14101, 12935, 11904, 10989, 10172, 9441, 8784, 8191,
];
pub(super) const PROBE: [u32; 32] = [
    16777216, 3406833, 1340729, 691802, 414084, 272252, 190982, 140479, 107142, 84085, 67533,
    55284, 45988, 38781, 33091, 28526, 24813, 21756, 19212, 17074, 15262, 13713, 12380, 11226,
    10220, 9338, 8562, 7875, 7264, 6719, 6231, 5792,
];
pub(super) const CLEANUP: [u32; 32] = [
    16777216, 2097152, 621378, 262144, 134217, 77672, 48913, 32768, 23014, 16777, 12604, 9709,
    7636, 6114, 4971, 4096, 3414, 2876, 2446, 2097, 1811, 1575, 1378, 1213, 1073, 954, 852, 764,
    687, 621, 563, 512,
];
pub(super) fn polish(
    f: &Formula,
    x: &mut [u8],
    rng: &mut Stream,
    weights: &[u32; 32],
    steps: &[(u32, usize)],
) -> bool {
    // A break count is bounded by the degree of the true signed literal.
    // Reserve byte 255 for the padding literal. Larger inputs widen both arrays.
    if f.n < 32768 && f.max_degree < 255 {
        sweep::<u16, u8>(f, x, rng, weights, steps)
    } else {
        sweep::<u32, u32>(f, x, rng, weights, steps)
    }
}

trait Packed: Copy {
    const BYTE: bool;
    fn from(n: u32) -> Self;
    fn val(self) -> u32;
    fn inc(&mut self);
    fn dec(&mut self);
}
macro_rules! packed {
    ($t:ty) => {
        impl Packed for $t {
            const BYTE: bool = Self::BITS == 8;
            #[inline(always)]
            fn from(n: u32) -> Self {
                n as Self
            }
            #[inline(always)]
            fn val(self) -> u32 {
                self as u32
            }
            #[inline(always)]
            fn inc(&mut self) {
                *self = self.wrapping_add(1);
            }
            #[inline(always)]
            fn dec(&mut self) {
                *self = self.wrapping_sub(1);
            }
        }
    };
}
packed!(u8);
packed!(u16);
packed!(u32);

fn sweep<S: Packed, B: Packed>(
    f: &Formula,
    x: &mut [u8],
    rng: &mut Stream,
    weights: &[u32; 32],
    steps: &[(u32, usize)],
) -> bool {
    // Each true literal contributes flag | variable. Among the at most
    // two true peers before a gain or after a loss, an odd count always
    // means a singleton. Its code directly addresses the break counter.
    // Even counts touch scratch space below flag (wrapping is intentional).
    // Three true literals always keep flag set, so only a defect has code 0.
    let flag = (f.n + 1).next_power_of_two() as u32;
    let m = f.rows.len();
    let mut state = vec![S::from(0); m];
    let mut score = vec![B::from(0); 2 * flag as usize];
    let mut queue = vec![0u32; m + f.max_degree + 1];

    let mut size = 0usize;
    for (j, r) in f.rows.iter().enumerate() {
        let mut code = 0;
        let mut n = 0;
        for &l in r {
            let v = l >> 1;
            if x[v as usize] == (l & 1) as u8 {
                n += 1;
                code ^= flag | v;
            }
        }
        state[j] = S::from(code);
        if n == 1 {
            score[code as usize].inc();
        }
        if n == 0 {
            queue[size] = j as u32;
            size += 1;
        }
    }
    let mut active = size;
    let mut low = active;
    let mut moves = 0;
    // A pending clause can have stale tickets. The last ticket of a false
    // clause is removed only when that clause is about to be satisfied.
    // Discard stale tickets lazily and rebuild when the pool grows past m.
    // At most max_degree losses can arrive before we test that bound again.
    let mut table = [weights[31]; 256];
    table[255] = 0;
    table[..32].copy_from_slice(weights);
    score[flag as usize] = B::from(255);
    let st = state.as_mut_ptr();
    let br = score.as_mut_ptr();
    let q = queue.as_mut_ptr();
    let ids = f.refs.as_ptr();
    for &(limit, need) in steps {
        while moves < limit && active != 0 {
            if size > m {
                size = 0;
                for j in 0..m {
                    if unsafe { *st.add(j) }.val() == 0 {
                        unsafe { *q.add(size) = j as u32 };
                        size += 1;
                    }
                }
            }
            // SAFETY: all table indices come from normalized clauses, CSR or
            // the parity encoding. A sweep appends at most max_degree entries.
            unsafe {
                let r = rng.draw();
                let k = (((r as u32) as u64 * size as u64) >> 32) as usize;
                let cid = *q.add(k) as usize;
                size -= 1;
                *q.add(k) = *q.add(size);
                if (*st.add(cid)).val() != 0 {
                    continue;
                }
                let [a, b, c] = *f.rows.get_unchecked(cid);
                let weight = |l: u32| {
                    let z = (*br.add((flag | (l >> 1)) as usize)).val();
                    let index = if B::BYTE {
                        z
                    } else if l == 0 {
                        255
                    } else {
                        z.min(31)
                    };
                    *table.get_unchecked(index as usize)
                };
                let wa = weight(a);
                let wb = weight(b);
                let wc = weight(c);
                let coin = (((r >> 32) * (wa + wb + wc) as u64) >> 32) as u32;
                let t = if coin < wa {
                    a
                } else if coin < wa + wb {
                    b
                } else {
                    c
                };
                let v = t >> 1;
                *x.get_unchecked_mut(v as usize) = (t & 1) as u8;
                let key = flag | v;
                let lo = *f.start.get_unchecked(t as usize) as usize;
                let hi = *f.start.get_unchecked(t as usize + 1) as usize;
                let mut made = 0;
                let mut gain = |i: usize| {
                    let ptr = st.add(*ids.add(i) as usize);
                    let old = (*ptr).val();
                    *ptr = S::from(old ^ key);
                    let s = br.add(old as usize);
                    (*s).dec();
                    made += (old == 0) as u32;
                };
                let mut cur = lo;
                while cur + 4 <= hi {
                    for offset in 0..4 {
                        gain(cur + offset);
                    }
                    cur += 4;
                }
                for k in cur..hi {
                    gain(k);
                }
                let lo = *f.start.get_unchecked((t ^ 1) as usize) as usize;
                let hi = *f.start.get_unchecked((t ^ 1) as usize + 1) as usize;
                let before = size;
                let mut loss = |i: usize| {
                    let id = *ids.add(i);
                    let ptr = st.add(id as usize);
                    let now = (*ptr).val() ^ key;
                    *ptr = S::from(now);
                    let s = br.add(now as usize);
                    (*s).inc();
                    *q.add(size) = id;
                    size += (now == 0) as usize;
                };
                let mut cur = lo;
                while cur + 4 <= hi {
                    for offset in 0..4 {
                        loss(cur + offset);
                    }
                    cur += 4;
                }
                for k in cur..hi {
                    loss(k);
                }
                // The selected variable is now the unique owner of exactly
                // the formerly false clauses it made true.
                *br.add(key as usize) = B::from(made);
                active = active - made as usize + (size - before);
                low = low.min(active);
                moves += 1;
            }
        }
        if low > need || active == 0 {
            break;
        }
    }
    active == 0
}
