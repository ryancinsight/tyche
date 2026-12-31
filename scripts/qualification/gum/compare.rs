//! Compare the published baseline and local candidate in one process.
//! Each timing reports old ns, new ns and per-pair old/new ratio as
//! median [Q1,Q3]. Alternate ordering and discard the first five pairs.
//! Allocation counters run separately in the release integration tests.
#![forbid(unsafe_code)]

use new::uncertainty::gum as b;
use old::uncertainty::gum as a;
use std::{hint::black_box as bb, mem::size_of, time::Instant};
fn check<const N: usize>() {
    let names: [String; N] = core::array::from_fn(|i| format!("sensor-{i}"));
    let s = names.each_ref().map(|id| a::Source {
        id,
        standard: 1f64,
        evaluation: a::Evaluation::TypeA,
        degrees: a::Degrees::Finite(31.),
    });
    let t = names.each_ref().map(|id| b::Source {
        id,
        standard: 1f64,
        evaluation: b::Evaluation::TypeA,
        degrees: b::Degrees::Finite(31.),
    });
    let c = core::array::from_fn(|i| core::array::from_fn(|k| if i == k { 1. } else { 0.25 }));
    let o = a::Prepared::new(
        &s,
        a::Dependence::JointSample {
            correlation: &c,
            observations: 32,
        },
    )
    .unwrap();
    let p = b::Prepared::new(
        &t,
        b::Dependence::JointSample {
            correlation: &c,
            observations: 32,
        },
    )
    .unwrap();
    let mut seed = 3456u64;
    let mut rnd = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((seed >> 12) as f64) * 2f64.powi(-51) - 1.
    };
    let rows: [[f64; N]; 32] = core::array::from_fn(|_| core::array::from_fn(|_| rnd()));
    let mut bank: [b::FactorCache; 2] = Default::default();
    for (x, y) in [
        (o, p),
        (
            a::Prepared::new(&s, a::Dependence::Independent).unwrap(),
            b::Prepared::new(&t, b::Dependence::Independent).unwrap(),
        ),
    ] {
        for n in 0..1024 {
            let g = core::array::from_fn(|i| if n % 3 == 0 && i % 3 != 0 { 0. } else { rnd() });
            let u = x.budget(&g).unwrap();
            let v = y.budget(&g).unwrap();
            assert_eq!(
                u.variance().total().to_bits(),
                v.variance().total().to_bits()
            );
            for (q, w) in u
                .variance()
                .terms()
                .iter()
                .flatten()
                .zip(v.variance().terms().iter().flatten())
            {
                assert_eq!(q.to_bits(), w.to_bits())
            }
            assert_eq!(
                u.variance().shares().map(f64::to_bits),
                v.variance().shares().map(f64::to_bits)
            );
            let f = x.propagate(&[g]).unwrap().outputs[0];
            let h = y.marginals(&[g]).next().unwrap().unwrap();
            assert_eq!(f.standard().to_bits(), h.standard().to_bits());
            let prob = [0.95, 0.99, 0.9][n % 3];
            let ca = f.coverage(prob).unwrap();
            let cb = h.coverage_cached_in(prob, &mut bank).unwrap();
            assert_eq!(cb, h.coverage(prob).unwrap());
            assert_eq!(ca.factor.to_bits(), cb.factor.to_bits());
            assert_eq!(ca.expanded.to_bits(), cb.expanded.to_bits());
        }
    }
    let joint = o.propagate(&rows).unwrap();
    for (v, w) in joint.outputs.iter().zip(p.marginals(&rows)) {
        assert_eq!(v.standard().to_bits(), w.unwrap().standard().to_bits());
    }
    println!(
        "N={N} 2048 comparisons matched. report={} covariance={} one_result={} iterator={} cache {} -> {} bytes",
        size_of::<b::Report<f64, 32>>(),
        size_of::<[[f64; 32]; 32]>(),
        size_of::<b::Combined<f64>>(),
        std::mem::size_of_val(&p.marginals(&rows)),
        size_of::<a::FactorCache>(),
        size_of::<b::FactorCache>()
    );
    let reps = match N {
        3 => 1400,
        8 => 420,
        _ => 120,
    };
    let g = rows[0];
    let sparse = core::array::from_fn(|i| if i % 4 == 0 { g[i] } else { 0. });
    for (label, grad) in [("budget", &g), ("sparse", &sparse)] {
        compare(
            label,
            reps,
            || bb(&o).budget(bb(grad)).unwrap(),
            || bb(&p).budget(bb(grad)).unwrap(),
        );
    }
    compare(
        "paired",
        reps * 2,
        || bb(&o).propagate(bb(&[g])).unwrap(),
        || bb(&p).propagate(bb(&[g])).unwrap(),
    );
    assert!(std::mem::size_of_val(&p.marginals(&rows)) < size_of::<b::Report<f64, 32>>());
    let stream = || {
        bb(&p)
            .marginals(bb(&rows))
            .map(|v| v.unwrap().standard())
            .sum::<f64>()
    };
    compare(
        "loop32_vs_stream",
        reps / 8,
        || {
            let model = bb(&o);
            bb(&rows)
                .iter()
                .map(|r| model.propagate(core::array::from_ref(r)).unwrap().outputs[0].standard())
                .sum::<f64>()
        },
        stream,
    );
    compare(
        "joint32_vs_stream",
        5,
        || {
            bb(&o)
                .propagate(bb(&rows))
                .unwrap()
                .outputs
                .iter()
                .map(|r| r.standard())
                .sum::<f64>()
        },
        stream,
    );
    if N == 3 {
        let old = joint.outputs[0];
        let new = p.propagate(&[g]).unwrap().outputs[0];
        let mut one = a::FactorCache::default();
        let mut single = b::FactorCache::default();
        compare(
            "single_hit",
            50000,
            || bb(&old).coverage_cached(bb(0.95), bb(&mut one)).unwrap(),
            || bb(&new).coverage_cached(bb(0.95), bb(&mut single)).unwrap(),
        );
        let mut second = a::FactorCache::default();
        // Diagnostic only. This includes explicit calls on the old side
        // and array::map on the new side. Retain it to explain the
        // difference from the matched comparisons below.
        compare(
            "mixed_explicit_vs_map",
            50000,
            || {
                [
                    bb(&old).coverage_cached(bb(0.95), bb(&mut one)).unwrap(),
                    bb(&old).coverage_cached(bb(0.99), bb(&mut second)).unwrap(),
                ]
            },
            || [0.95, 0.99].map(|q| bb(&new).coverage_cached_in(bb(q), bb(&mut bank)).unwrap()),
        );
        // Compare like-for-like array construction and indexed iteration too.
        compare(
            "two_explicit",
            50000,
            || {
                [
                    bb(&old).coverage_cached(bb(0.95), bb(&mut one)).unwrap(),
                    bb(&old).coverage_cached(bb(0.99), bb(&mut second)).unwrap(),
                ]
            },
            || {
                [
                    bb(&new)
                        .coverage_cached_in(bb(0.95), bb(&mut bank))
                        .unwrap(),
                    bb(&new)
                        .coverage_cached_in(bb(0.99), bb(&mut bank))
                        .unwrap(),
                ]
            },
        );
        let mut fixed: [a::FactorCache; 2] = Default::default();
        let mut compact: [b::FactorCache; 2] = Default::default();
        compare(
            "two_indexed_vs_bank",
            50000,
            || {
                [(0, 0.95), (1, 0.99)]
                    .map(|(i, q)| bb(&old).coverage_cached(bb(q), bb(&mut fixed[i])).unwrap())
            },
            || {
                [(0, 0.95), (1, 0.99)]
                    .map(|(_, q)| bb(&new).coverage_cached_in(bb(q), bb(&mut bank)).unwrap())
            },
        );
        let mut other_bank: [b::FactorCache; 2] = Default::default();
        // Isolate construction cost on the same version and cache.
        compare(
            "bank_map_vs_explicit",
            50000,
            || [0.95, 0.99].map(|q| bb(&new).coverage_cached_in(bb(q), bb(&mut bank)).unwrap()),
            || {
                [
                    bb(&new)
                        .coverage_cached_in(bb(0.95), bb(&mut other_bank))
                        .unwrap(),
                    bb(&new)
                        .coverage_cached_in(bb(0.99), bb(&mut other_bank))
                        .unwrap(),
                ]
            },
        );
        compare(
            "two_fixed_slots",
            50000,
            || {
                [
                    bb(&old).coverage_cached(bb(0.95), bb(&mut one)).unwrap(),
                    bb(&old).coverage_cached(bb(0.99), bb(&mut second)).unwrap(),
                ]
            },
            || {
                [
                    bb(&new)
                        .coverage_cached(bb(0.95), bb(&mut compact[0]))
                        .unwrap(),
                    bb(&new)
                        .coverage_cached(bb(0.99), bb(&mut compact[1]))
                        .unwrap(),
                ]
            },
        );
        compare(
            "two_alternating",
            60,
            || [0.95, 0.99].map(|q| bb(&old).coverage_cached(bb(q), bb(&mut one)).unwrap()),
            || [0.95, 0.99].map(|q| bb(&new).coverage_cached_in(bb(q), bb(&mut bank)).unwrap()),
        );
    }
}

fn uncached() {
    macro_rules! model {
        ($name:ident) => {{
            use $name::uncertainty::gum::*;
            let sources = [Source {
                id: "x",
                standard: 1f64,
                evaluation: Evaluation::TypeA,
                degrees: Degrees::Finite(31.),
            }];
            propagate(&sources, &[[1.]], Dependence::Independent)
                .unwrap()
                .outputs[0]
        }};
    }
    let x = model!(old);
    let y = model!(new);
    for p in [0.95f64, 0.99, 0.9] {
        assert_eq!(
            x.coverage(p).unwrap().expanded.to_bits(),
            y.coverage(p).unwrap().expanded.to_bits()
        );
        compare(
            &format!("uncached-{p}"),
            1200,
            || bb(&x).coverage(bb(p)).unwrap(),
            || bb(&y).coverage(bb(p)).unwrap(),
        );
    }
}

fn compare<X, Y>(label: &str, k: usize, mut old: impl FnMut() -> X, mut new: impl FnMut() -> Y) {
    let mut obs = vec![];
    for i in 0..56 {
        let mut times = [0.; 2];
        for t in 0..2 {
            let side = (i + t) % 2;
            let start = Instant::now();
            if side == 0 {
                for _ in 0..k {
                    bb(old());
                }
            } else {
                for _ in 0..k {
                    bb(new());
                }
            }
            times[side] = start.elapsed().as_secs_f64() * 1e9 / k as f64;
        }
        if i >= 5 {
            obs.push([times[0], times[1], times[0] / times[1]]);
        }
    }
    print!("{label}");
    for col in 0..3 {
        obs.sort_by(|a, b| a[col].total_cmp(&b[col]));
        print!(
            " {:.3} [{:.3},{:.3}]",
            obs[25][col], obs[12][col], obs[38][col]
        );
    }
    // 18th and 34th ordered ratios bound the median for 51 pairs.
    println!(" ratio_order_18_34=[{:.5},{:.5}]", obs[17][2], obs[33][2]);
}
fn main() {
    assert!(size_of::<b::FactorCache>() <= size_of::<a::FactorCache>());
    uncached();
    check::<3>();
    check::<8>();
    check::<16>();
}
