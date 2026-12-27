//! Digital-net, replay, `SciPy` and allocation regressions.

use core::num::NonZeroU32;
use mnemosyne::counting::{AllocationDelta, measure};
use tyche_core::{
    Design, DigitalShift, Owen, RuntimeSobol, Seed, Sobol, SobolDimensions, SobolRange,
    SobolScramble, SplitMix64, Unscrambled,
};

const WIDTH: usize = SobolDimensions::MAX;

fn range(start: u32, count: u32) -> SobolRange {
    SobolRange::new(start, NonZeroU32::new(count).expect("positive count")).expect("valid range")
}

fn runtime<S: SobolScramble>(span: SobolRange, policy: S) -> RuntimeSobol<S> {
    RuntimeSobol::new(SobolDimensions::new(WIDTH).expect("maximum"), span, policy)
}

fn digest(state: u64, x: f64) -> u64 {
    (state ^ x.to_bits()).wrapping_mul(0x0100_0000_01b3)
}

#[test]
fn scipy_unscrambled_binary64_vectors() {
    // SciPy 1.17, bits=32. An all-ones index isolates a single Gray bit.
    // This reaches even the final direction without iterating 2^32 points.
    let mut hash = 0xcbf2_9ce4_8422_2325;
    let mut point = [0.0; WIDTH];
    for shift in (0..32).rev() {
        runtime(range(u32::MAX >> shift, 1), Unscrambled)
            .sample_unit_slice_into(0, &mut point)
            .expect("single point");
        hash = point.iter().copied().fold(hash, digest);
    }
    assert_eq!(hash, 12_401_256_077_376_365_349);

    let design = Sobol::<21, _>::new(range(0, 16_384), Unscrambled).expect("21 axes");
    let mut hash = 0xcbf2_9ce4_8422_2325;
    let mut point = [0.0; 21];
    for i in 0..design.sample_count() {
        design.sample_unit_into(i, &mut point).expect("in range");
        hash = point.iter().copied().fold(hash, digest);
    }
    assert_eq!(hash, 17_191_342_545_765_606_181);
}

fn shifted_digest<const D: usize>() -> u64 {
    let shift = DigitalShift::<SplitMix64>::new(Seed::new(71));
    let design = Sobol::<D, _>::new(range(1, 64), shift).expect("geometry");
    let mut point = [0.0; D];
    let mut hash = 0xcbf2_9ce4_8422_2325;
    for i in 0..64 {
        design.sample_unit_into(i, &mut point).expect("shifted");
        hash = point.iter().copied().fold(hash, digest);
    }
    hash
}

#[test]
fn kwavers_start_one_shift_and_owen_replay() {
    assert_eq!(shifted_digest::<1>(), 3_836_762_991_848_392_741);
    assert_eq!(shifted_digest::<2>(), 16_369_699_130_236_005_669);
    assert_eq!(shifted_digest::<3>(), 12_608_496_968_474_415_653);

    let seed = Seed::new(71);
    let owen = Owen::<SplitMix64>::new(seed);
    let design = Sobol::<4, _>::new(range(0, 2), owen).expect("four axes");
    let mut rows = [[0.0; 4]; 2];
    for (i, point) in rows.iter_mut().enumerate() {
        design.sample_unit_into(i, point).expect("in range");
    }
    let expected = [
        [365_911_293_u32, 1_732_159_671, 1_498_973_343, 4_119_533_931],
        [2_433_120_929, 4_245_059_166, 2_668_970_102, 1_480_885_480],
    ];
    for (point, words) in rows.into_iter().zip(expected) {
        assert_eq!(
            point.map(f64::to_bits),
            words.map(|w| (f64::from(w) / 4_294_967_296.0).to_bits())
        );
    }
}

fn cell(x: f64, depth: usize) -> usize {
    // Exact extraction of the leading fractional digits on [0,1).
    let mut rest = x;
    let mut index = 0;
    for _ in 0..depth {
        rest *= 2.0;
        index = 2 * index + usize::from(rest >= 1.0);
        rest = rest.fract();
    }
    index
}

fn check_boxes(rows: &[f64], axes: &[(usize, usize)], occupancy: usize) {
    let depth: usize = axes.iter().map(|&(_, bits)| bits).sum();
    let mut counts = vec![0; 1 << depth];
    for row in rows.chunks_exact(WIDTH) {
        let mut index = 0;
        for &(axis, bits) in axes {
            index = (index << bits) | cell(row[axis - 1], bits);
        }
        counts[index] += 1;
    }
    assert!(counts.iter().all(|&n| n == occupancy), "{axes:?}");
}

fn check_net<S: SobolScramble>(policy: S) {
    let mut rows = vec![0.0; 1_024 * WIDTH];
    runtime(range(0, 1_024), policy)
        .sample_unit_rows_into(&mut rows)
        .expect("matrix");
    for axis in 1..=WIDTH {
        check_boxes(&rows, &[(axis, 10)], 1);
    }
    check_boxes(&rows, &[(1, 5), (2, 5)], 1);
    check_boxes(&rows, &[(1, 4), (2, 3), (3, 3)], 1);
    check_boxes(&rows, &[(1, 6), (1_024, 4)], 1);
    check_boxes(&rows, &[(1_023, 5), (1_024, 5)], 1);
    check_boxes(&rows, &[(22, 5), (1_024, 4)], 2);
    check_boxes(&rows, &[(100, 3), (512, 2), (1_024, 2)], 8);
}

#[test]
fn maximum_width_dyadic_permutations_and_elementary_intervals() {
    check_net(Unscrambled);
    check_net(DigitalShift::<SplitMix64>::new(Seed::new(71)));
    check_net(Owen::<SplitMix64>::new(Seed::new(71)));
}

#[test]
fn maximum_width_replay_is_allocation_free_through_final_index() {
    assert_eq!(size_of::<Owen<SplitMix64>>(), size_of::<Seed>());
    let mut rows = vec![0.0; 4 * WIDTH];
    let mut point = [0.0; WIDTH];
    let ((), delta) = measure(|| {
        let span = range(u32::MAX - 3, 4);
        let policy = Owen::<SplitMix64>::new(Seed::new(5));
        let fixed = Sobol::<WIDTH, _>::new(span, policy).expect("maximum");
        let design = runtime(span, policy);
        design.sample_unit_rows_into(&mut rows).expect("matrix");
        for (i, row) in rows.chunks_exact(WIDTH).enumerate().rev() {
            fixed.sample_unit_into(i, &mut point).expect("fixed");
            let matches =
                |a: &[f64], b: &[f64]| a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits());
            assert!(matches(row, &point));
            design.sample_unit_slice_into(i, &mut point).expect("slice");
            assert!(matches(row, &point));
        }
    });
    assert_eq!(delta, AllocationDelta::default());
    let design = runtime(range(0, 1), Unscrambled);
    let before = point.map(f64::to_bits);
    assert!(design.sample_unit_slice_into(0, &mut point[1..]).is_err());
    assert!(design.sample_unit_slice_into(1, &mut point).is_err());
    assert!(design.sample_unit_rows_into(&mut point[1..]).is_err());
    assert_eq!(point.map(f64::to_bits), before);
}

#[test]
fn randomized_integration_spread_covers_analytic_integrals() {
    let mut estimates = [[0.0; 2]; 16];
    for (seed, estimate) in estimates.iter_mut().enumerate() {
        let seed = Seed::new(u64::try_from(seed).expect("replicate"));
        let design =
            Sobol::<4, _>::new(range(0, 16_384), Owen::<SplitMix64>::new(seed)).expect("four axes");
        let mut point = [0.0; 4];
        for i in 0..design.sample_count() {
            design.sample_unit_into(i, &mut point).expect("in range");
            let sum = point.iter().sum::<f64>();
            estimate[0] += sum.exp() / 16_384.0;
            estimate[1] += (2.0 * sum).cos() / 16_384.0;
        }
    }
    let truth = [
        1.0_f64.exp_m1().powi(4),
        4.0_f64.cos() * 1.0_f64.sin().powi(4),
    ];
    for (j, exact) in truth.into_iter().enumerate() {
        let mean = estimates.iter().map(|z| z[j]).sum::<f64>() / 16.0;
        let ss = estimates.iter().map(|z| (z[j] - mean).powi(2)).sum::<f64>();
        let sd = (ss / 15.0).sqrt();
        let error = (mean - exact).abs();
        assert!(sd > 0.0 && sd < 5e-5);
        assert!(error <= 2.132 * sd / 4.0 && error < 1e-5);
        println!("integrand={j} error={error:e} replicate_sd={sd:e}");
    }
}

#[test]
fn geometry_lookup_matches_row_recurrence_across_word_boundaries() {
    let shift = DigitalShift::<SplitMix64>::new(Seed::new(71));
    for start in [0, 65_534, (1 << 31) - 2, u32::MAX - 65_535] {
        let span = range(start, 65_536);
        let fixed = Sobol::<3, _>::new(span, shift).expect("geometry");
        let width = SobolDimensions::new(3).expect("three axes");
        let design = RuntimeSobol::new(width, span, shift);
        let mut rows = vec![0.0; 3 * fixed.sample_count()];
        design.sample_unit_rows_into(&mut rows).expect("matrix");
        let mut point = [0.0; 3];
        for (i, row) in rows.chunks_exact(3).enumerate() {
            fixed.sample_unit_into(i, &mut point).expect("fixed");
            let expected = [row[0], row[1], row[2]].map(f64::to_bits);
            assert_eq!(point.map(f64::to_bits), expected);
            design.sample_unit_slice_into(i, &mut point).expect("slice");
            assert_eq!(point.map(f64::to_bits), expected);
        }
    }
}
