//! Independent exact-count and information regression cases.

use super::histogram::{BinGrid, ClampOutOfRange, DropOutOfRange};
use super::information::{InformationError, hard_entropy, hard_histogram, hard_pair_entropies};

#[test]
fn equal_width_edges_and_closed_maximum() {
    let grid = BinGrid::<DropOutOfRange>::uniform(0.0, 1.0, 4).expect("valid");
    let samples = [0.0, 0.24, 0.26, 0.49, 0.51, 0.74, 0.76, 1.0];
    assert_eq!(grid.count::<u64>(samples), [2, 2, 2, 2]);
    assert_eq!(grid.index(f64::from(0.25_f32.next_down())), Some(0));
    assert_eq!(grid.index(0.25), Some(1));
    let shifted = BinGrid::<DropOutOfRange>::uniform(-1.0, 1.0, 4).expect("valid");
    assert_eq!(shifted.index(-f64::EPSILON / 4.0), Some(1));
    assert_eq!(shifted.index(0.0), Some(2));
    assert_eq!(shifted.index(f64::from(-f32::from_bits(1))), Some(1));
    assert!(BinGrid::<DropOutOfRange>::uniform(1e16, 1e16 + 2.0, 4).is_err());
    assert_eq!(grid.index(1.0), Some(3));
    assert_eq!(grid.index(f64::NAN), None);
    assert_eq!(grid.index(-1.0), None);
    let clamp = BinGrid::<ClampOutOfRange>::uniform(0.0, 1.0, 4).expect("valid");
    assert_eq!(clamp.index(-1.0), Some(0));
    assert_eq!(clamp.index(2.0), Some(3));
    assert_eq!(clamp.index(f64::INFINITY), None);
}

#[test]
fn hard_entropy_uniform_constant_and_independent() {
    let x = [0.0_f32, 0.24, 0.26, 0.49, 0.51, 0.74, 0.76, 1.0];
    let constant = [3.0_f32; 8];
    let h = hard_entropy(&[&x], 4).expect("valid");
    assert!((h - core::f64::consts::LN_2 * 2.0).abs() < 1e-12);
    assert!(hard_entropy(&[&constant], 4).expect("valid").abs() < 1e-12);
    assert!((hard_entropy(&[&constant, &x], 4).expect("valid") - h).abs() < 1e-12);
    let a = [0.0_f64, 0.0, 1.0, 1.0];
    let b = [0.0_f64, 1.0, 0.0, 1.0];
    assert_eq!(hard_histogram(&[&a, &b], 2).expect("valid"), [0.25; 4]);
}

#[test]
fn invalid_shapes_and_samples_are_errors() {
    let bad = [0.0_f64, f64::NAN];
    let good = [0.0_f64, 1.0];
    assert_eq!(
        hard_histogram(&[&good, &bad], 2),
        Err(InformationError::NonFinite {
            channel: 1,
            index: 1
        })
    );
    assert_eq!(
        hard_histogram(&[&good, &good[..1]], 2),
        Err(InformationError::LengthMismatch)
    );
    assert_eq!(
        hard_histogram(&[&good, &good], usize::MAX),
        Err(InformationError::TooManyCells)
    );
    assert_eq!(
        hard_histogram(&[&good], 1),
        Err(InformationError::TooFewBins)
    );
    assert_eq!(hard_histogram::<f64>(&[], 2), Err(InformationError::Empty));
    let extremes = [-f32::MAX, f32::MAX];
    assert_eq!(
        hard_histogram(&[&extremes], 4).expect("binary64 range"),
        [0.5, 0.0, 0.0, 0.5]
    );
}

#[test]
fn probability_entropy_rejects_invalid_mass() {
    use super::information::entropy_from_probabilities;
    for invalid in [
        &[][..],
        &[f64::NAN][..],
        &[-0.5, 1.5][..],
        &[2.0][..],
        &[0.5][..],
    ] {
        assert_eq!(
            entropy_from_probabilities(invalid),
            Err(InformationError::InvalidProbabilities)
        );
    }
    assert!(
        (entropy_from_probabilities(&[0.25; 4]).expect("PMF") - core::f64::consts::LN_2 * 2.0)
            .abs()
            < 1e-12
    );
}

#[test]
fn pair_entropies_share_one_population() {
    let a = [0.0_f64, 0.0, 1.0, 1.0];
    let b = [0.0_f64, 1.0, 0.0, 1.0];
    let pair = hard_pair_entropies(&a, &b, 2).expect("independent");
    let ln2 = core::f64::consts::LN_2;
    assert!((pair.first - ln2).abs() < 1e-12);
    assert!((pair.second - ln2).abs() < 1e-12);
    assert!((pair.joint - 2.0 * ln2).abs() < 1e-12);
    let constant = hard_pair_entropies(&a, &[42.0; 4], 2).expect("constant");
    assert!(constant.second.abs() < 1e-12);
    assert!((constant.first - constant.joint).abs() < 1e-12);
}

#[test]
fn representable_edges_match_linear_scan_across_scales() {
    for (min, max, bins) in [
        (-1.0, 1.0, 257_u16),
        (-12.3, 42.7, 31),
        (1e16, 1e16 + 4096.0, 127),
        (-1e-300, 1e-300, 257),
        (0.0, f64::MIN_POSITIVE, 64),
    ] {
        let grid = BinGrid::<DropOutOfRange>::uniform(min, max, usize::from(bins)).expect("valid");
        let clamp =
            BinGrid::<ClampOutOfRange>::uniform(min, max, usize::from(bins)).expect("valid");
        let width = (max - min) / f64::from(bins);
        for k in 1..bins {
            let edge = min + width * f64::from(k);
            for value in [edge.next_down(), edge, edge.next_up()] {
                if value < min || value > max {
                    continue;
                }
                // Count all interior edges at or below the sample, rather
                // than estimating an index using the reciprocal.
                let expected = (1..bins)
                    .filter(|&j| value >= min + width * f64::from(j))
                    .count();
                assert_eq!(grid.index(value), Some(expected));
                assert_eq!(clamp.index(value), Some(expected));
                assert_eq!(clamp.count_index(value), Some(expected));
            }
        }
    }
}

#[test]
fn direct_count_entropy_matches_independent_skewed_pmf() {
    let samples = [0.0_f64, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 2.0];
    let expected = 0.75 * <f64 as eunomia::FloatElement>::ln(4.0 / 3.0)
        + 0.25 * <f64 as eunomia::FloatElement>::ln(8.0);
    assert!((hard_entropy(&[&samples], 1024).expect("valid") - expected).abs() < 1e-12);
}

#[test]
fn integer_count_index_preserves_policy_for_invalid_and_external_values() {
    let grid = BinGrid::<ClampOutOfRange>::uniform(-2.0, 2.0, 8).expect("valid");
    for (value, expected) in [
        (f64::NEG_INFINITY, None),
        (f64::INFINITY, None),
        (f64::NAN, None),
        (-f64::MAX, Some(0)),
        (-2.0, Some(0)),
        (2.0, Some(7)),
        (f64::MAX, Some(7)),
    ] {
        assert_eq!(grid.index(value), expected);
        assert_eq!(grid.count_index(value), expected);
    }
    let single = BinGrid::<ClampOutOfRange>::uniform(-2.0, 2.0, 1).expect("valid");
    assert_eq!(single.count_index(0.0), Some(0));
}

#[test]
fn fractional_counts_use_shared_mass_without_normalized_storage() {
    use super::information::shannon_entropy;
    let expected = 1.5 * core::f64::consts::LN_2;
    for unit in [0.125, 2.0, f64::from_bits(1), f64::MAX / 4.0] {
        let counts = [0.0, unit, unit * 2.0, 0.0, unit];
        assert!((shannon_entropy(&counts, unit * 4.0) - expected).abs() < 1e-12);
    }
    assert!(shannon_entropy(&[], 0.0).abs() < f64::EPSILON);
    assert!(shannon_entropy(&[0.0, 0.0], 0.0).abs() < f64::EPSILON);
    assert!(shannon_entropy(&[0.0, 7.5], 7.5).abs() < f64::EPSILON);
    assert!(shannon_entropy(&[1.0], 0.0).is_nan());
    for invalid in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, -1.0] {
        assert!(shannon_entropy(&[1.0, invalid], 1.0).is_nan());
        assert!(shannon_entropy(&[1.0], invalid).is_nan());
    }
}
