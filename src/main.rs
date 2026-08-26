use std::cmp::Reverse;

use gxhash::gxhash64;
use rand::Rng;
use xxhash_rust::xxh3::xxh3_64_with_seed;

fn main() {
    let n = 1 << 20;
    let mut keys = vec![0u64; n];
    rand::rng().fill(&mut keys[..]);
    // for now each key is its own hash
    keys.sort_unstable();
    keys.dedup();

    // keys per 512-eps bit cacheline
    let gamma = 290;
    // fraction of extra slots
    let alpha = 0.01;

    let num_lines = n / gamma;

    let mut keys_per_line = vec![];
    let mut start = 0;
    for l in 0..num_lines {
        let mut end = start;
        while end < n && line(keys[end], &num_lines) == l {
            end += 1;
        }
        keys_per_line.push((l, &keys[start..end]));
        start = end;
    }

    // sort lines by decreasing number of keys
    keys_per_line.sort_unstable_by_key(|(_, ks)| Reverse(ks.len()));

    let num_slots = (n as f32 * (1.0 + alpha)) as usize;
    // FIXME: Replace by another bitvec that can be viewed as slice and supports reading u64 values.
    let mut slots = bv::BitVec::<u64>::new_fill(false, num_slots as u64 + 256);

    // Fill lines from large to small
    let mut keys_set = 0;
    let mut keys_in_blocks = 0;
    let mut blocks = vec![];

    for (li, (_l, ks)) in keys_per_line.iter().enumerate() {
        assert_eq!(keys_set, keys_in_blocks);
        // assert_eq!(keys_set, count(&slots));
        keys_in_blocks += ks.len();
        // eprintln!("line {_l}, num keys {}", ks.len());

        // find an 8 bit seed that best spreads out keys.
        let mut best_block_seed = 0;
        let mut best_score = f64::MAX;
        {
            let mut poss = [0u8; 512];
            for block_seed in 0..=255u8 {
                poss.fill(0);
                for &k in *ks {
                    poss[pos(k, block_seed)] += 1;
                }
                let free_slots = num_slots - keys_set - ks.len() / 2;
                let p = free_slots as f64 / num_slots as f64;
                let score = score(&poss, p);
                if score < best_score {
                    best_score = score;
                    best_block_seed = block_seed;
                }
            }
        }

        let mut poss = vec![vec![]; 512];
        for &k in *ks {
            poss[pos(k, best_block_seed)].push(k);
        }
        for (i, ps) in poss.iter_mut().enumerate() {
            // eprintln!("  pos {}, num keys {}", i, ps.len());
        }
        let mut block = Block::new();
        block.set_fixed_seed(best_block_seed);

        let mut cur_slots = vec![vec![]; 512];

        let mut p = 32;
        let mut its = 0;
        while p < 512 {
            its += 1;
            if its % 1024 == 0 {}
            // assert_eq!(keys_set, slots.());
            if poss[p].is_empty() {
                p += 1;
                continue;
            }
            // Check if keys go to empty slots.
            let seed = block.seed(p);
            let ss = &mut cur_slots[p];
            assert!(ss.is_empty());
            let mut ok = true;
            for k in &poss[p] {
                let s = slot(*k, seed as u64, num_slots);
                if ss.contains(&s) {
                    ok = false;
                    break;
                }
                ss.push(s);
                // FIXME: Directly read a u32 and intersect with other masks to find the next free position.
                if slots.get(s as u64) {
                    ok = false;
                    break;
                }
            }
            // eprintln!(
            //     "{its:>5}/{best_score:>7.0} line {li}/{num_lines} [{} ks] slots free {}/{num_slots} pos {p:>3}: {} keys   seed: {:032b}   keys {:?} slots {new_slots:?} ok {ok}",
            //     ks.len(),
            //     num_slots - keys_set,
            //     poss[p].len(),
            //     seed,
            //     poss[p]
            // );
            if ok {
                // eprintln!(
                // "fix bit {p} to {} seed {seed:>016b}. slots: {new_slots:?}",
                // cl.get(p)
                // );
                for s in ss {
                    slots.set(*s as u64, true);
                    keys_set += 1;
                }
                p += 1;
                continue;
            } else {
                // FIXME: If the mask has a 0 bit and the previous pos is far enough away,
                // just increment the seed integer jump to the gap.
                ss.clear();
                // increment the integer representation ending in bit i.
                // eprintln!(
                // "conflict at pos {p} bit {} seed {seed:>016b}. slots: {new_slots:?}",
                // cl.get(p)
                // );

                let mut first = true;
                loop {
                    // Clear keys end in pos p
                    if !first {
                        if !poss[p].is_empty() {
                            // eprintln!("clear bit {p} currently {} seed {seed:>016b}", cl.get(p));
                            assert!(!cur_slots[p].is_empty());
                            for &s in &cur_slots[p] {
                                assert!(slots.get(s as u64));
                                slots.set(s as u64, false);
                                keys_set -= 1;
                            }
                            cur_slots[p].clear();
                        }
                    } else {
                        first = false;
                    }
                    // if found a 0 bit, increment it
                    if block.get(p) == 0 {
                        block.set(p, true);
                        break;
                    } else {
                        // else set current bit to 0 and move back
                        block.set(p, false);
                        if p == 8 {
                            panic!("Could not find a seed for line {} after {its} iterations and score {best_score}", li);
                        }
                        p -= 1;
                    }
                }
            }
        }
        if its > 1000000 {
            eprintln!(
                "line {li} / {num_lines} done, len {:>4} its {:>4}M/{:>4}M ({:5.2}x) total keys set {keys_set}",
                ks.len(),
                its / 1000000,
                best_score as usize / 1000000,
                its as f64 / best_score
            );
        } else {
            eprintln!(
                "line {li} / {num_lines} done, len {:>4} its {:>4}k/{:>4}k ({:5.2}x) total keys set {keys_set}",
                ks.len(),
                its / 1000,
                best_score as usize / 1000,
                its as f64 / best_score
            );
        }
        block.print();
        blocks.push(block);
    }

    eprintln!("done.");
    for cl in &blocks {
        cl.print();
    }
    // eprintln!("slots");
    // for x in slots.clone().into_boxed_slice() {
    //     eprint!("{:064b}\n", x);
    // }
    let set = slots
        .into_boxed_slice()
        .iter()
        .map(|x| x.count_ones())
        .sum::<u32>() as usize;
    assert_eq!(n, set);
}

struct Block {
    value: [u8; 64],
}

impl Block {
    fn new() -> Self {
        Self { value: [0u8; 64] }
    }
    /// get bit i
    fn get(&self, i: usize) -> u8 {
        (self.value[i / 8] & (1 << (i % 8)) != 0) as u8
    }
    /// set bit i
    fn set(&mut self, i: usize, v: bool) {
        if v {
            self.value[i / 8] |= 1 << (i % 8);
        } else {
            self.value[i / 8] &= !(1 << (i % 8));
        }
    }
    fn set_fixed_seed(&mut self, v: u8) {
        self.value[0] = v;
    }
    /// read a u32 ending in bit i.
    fn seed(&self, i: usize) -> u32 {
        if i < 32 {
            return 0;
        }
        // assert!(16 <= i && i < 512);
        let start = i - 31;
        let v = unsafe { (self.value.as_ptr().add(start / 8) as *const u64).read_unaligned() };
        (v >> (start % 8)) as u32
    }
    fn count(&self) -> usize {
        self.value
            .iter()
            .skip(1)
            .map(|&x| x.count_ones() as usize)
            .sum()
    }
    fn print(&self) {
        for i in 0..512 {
            print!("{}", self.get(i));
        }
        println!(" {}/504 = {:.2}", self.count(), self.count() as f64 / 504.0);
    }
}

/// Multiply x and y as fractions of 2^64.
fn mul_high(x: u64, y: u64) -> u64 {
    ((x as u128 * y as u128) >> 64) as u64
}

/// Reduce x to value in [0, m) using its high bits.
fn reduce(x: u64, m: usize) -> usize {
    mul_high(x, m as u64) as usize
}

fn bucket_fn(x: u64) -> u64 {
    // mul_high(mul_high(x, x), (x >> 1) | (1 << 63))
    // mul_high(mul_high(x, x), (x >> 1) | (1 << 63)) / 256 * 255 + x / 256
    opt_bucket_fn(x)
}
fn opt_bucket_fn(x: u64) -> u64 {
    let eps = 0.005;
    let p32 = (1u64 << 32) as f64;
    let p64 = p32 * p32;
    let p64inv = 1. / p64;
    let x = (x as f64) * p64inv;
    let y = x + (1. - eps) * (1. - x) * (1. - x).ln();

    (y * p64) as u64
}

fn line(key: u64, num_lines: &usize) -> usize {
    reduce(bucket_fn(key), *num_lines)
}

fn pos(key: u64, seed: u8) -> usize {
    let offset = 32;
    offset + xxh3_64_with_seed(&key.to_le_bytes(), seed as u64) as usize % (512 - offset)
}

fn slot(key: u64, seed: u64, num_slots: usize) -> usize {
    reduce(xxh3_64_with_seed(&key.to_le_bytes(), seed / 256), num_slots) + (seed as usize & 255)
    // reduce(
    //     xxh3_64_with_seed(&key.to_le_bytes(), seed / (1 << 16)) + (seed & ((1 << 16) - 1)),
    //     num_slots,
    // )
    // reduce(xxh3_64_with_seed(&key.to_le_bytes(), 0) + seed, num_slots)
}

fn count(slots: &bv::BitVec<u64>) -> usize {
    let mut count = 0;
    for i in 0..slots.len() {
        count += slots.get(i) as usize;
    }
    count
}

/// Given keys at positions `pos`, and success probability `p`, compute the total number of steps.
/// `pos` must be sorted and in 0..512
fn score(pos: &[u8; 512], p: f64) -> f64 {
    let pi = 1.0 / p;
    let mut x = 1.0;
    let mut score = 1.0;
    for i in (0..512).rev() {
        for _ in 0..pos[i] {
            x *= pi;
        }
        score += x;
        x /= 2.0;
        if x < 1.0 {
            x = 1.0;
        }
    }
    if x > 1.0 {
        score = f64::MAX;
    }
    return score;
}

#[test]
fn test_score() {
    let k = 50;
    let p = 0.05;
    let keys = (0..k).map(|_| rand::random::<u64>()).collect::<Vec<_>>();
    let mut poss = [0; 512];
    for &k in &keys {
        poss[pos(k, 0)] += 1;
    }
    eprintln!("positions: {:?}", poss);
    let s = score(&poss, p);
    eprintln!("score for {k} keys: {s}");
}
