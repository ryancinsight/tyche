//! Unit fixtures for exact ranks, estimators and in-place selection.

#![expect(
    clippy::float_cmp,
    reason = "exactly representable rank and binary interpolation fixtures"
)]
use core::num::NonZeroU64;

use super::*;
fn ratio(n: u64, d: u64) -> EmpiricalProbability {
    EmpiricalProbability::new(n, NonZeroU64::new(d).expect("valid test input"))
        .expect("valid test input")
}
#[test]
fn binary_ranks_do_not_round_the_product() {
    // The exact binary representation of 0.1 is slightly above 1/10.
    assert_eq!(binary_upper_tail_index(0.1, 10), Ok(8));
    assert_eq!(ratio(1, 10).upper_tail_index(10), Some(9));
    assert_eq!(binary_upper_tail_index(0.1_f64.next_down(), 10), Ok(9));
    assert_eq!(binary_upper_tail_index(f64::from_bits(1), 10), Ok(9));
    assert_eq!(binary_upper_tail_index(1., usize::MAX), Ok(0));
    assert_eq!(binary_upper_tail_index(0., 1), Ok(0));
    assert_eq!(
        binary_upper_tail_index(f64::NAN, 10),
        Err(OrderError::InvalidProbability)
    );
}
#[test]
fn distinct_estimators_and_tail() {
    let s = SortedSample::new(&[1., 2., 3., 4.]).expect("valid test input");
    let q = ratio(1, 4);
    assert_eq!(s.empirical_quantile(q), 1.);
    assert_eq!(s.floor_rank_quantile(q), 2.);
    assert_eq!(s.linear_quantile(q), 1.75);
    assert_eq!(s.linear_fraction(0.25), Ok(1.75));
    assert_eq!(s.linear_fraction(1.0), Ok(4.0));
    assert!(s.linear_fraction(f64::NAN).is_err());
    assert_eq!(ratio(95, 100).upper_tail_index(20), Some(1));
    assert_eq!(ratio(98, 100).upper_tail_index(50), Some(1));
    assert_eq!(q.upper_tail_index(0), None);
    assert_eq!(
        SortedSample::new(&[-f64::MAX, f64::MAX])
            .expect("valid test input")
            .linear_quantile(ratio(1, 2)),
        0.
    );
}
#[test]
fn unsorted_repeated_requests_and_invalid_data() {
    let mut a = [4., 1., 3., 2.];
    assert_eq!(
        floor_quantiles_in_place(&mut a, [ratio(1, 1), ratio(0, 1), ratio(1, 4), ratio(1, 4)]),
        Ok([4., 1., 2., 2.])
    );
    let mut invalid = [3., 1., f64::NAN];
    assert_eq!(
        floor_quantiles_in_place(&mut invalid, [ratio(1, 2)]),
        Err(OrderError::NonFinite { index: 2 })
    );
    assert_eq!(invalid[0], 3.);
}

// Type-1 rank max(1, ceil(n p)) of a binary64 probability, exact from its
// bits: a fractional n p rounds up, an exact integer n p does not, p = 0
// selects the minimum, and a probability just above a rank boundary moves
// to the next observation where a rounded product would not.
#[test]
fn binary_type1_ranks_round_up_only_fractional_products() {
    use super::probability::binary_lower_rank_index;
    let values = [10., 20., 30., 40., 50., 60., 70., 80.];
    let s = SortedSample::new(&values).expect("valid test input");
    assert_eq!(binary_lower_rank_index(0.25, 8), 1);
    assert_eq!(s.empirical_quantile_binary(0.25), 20.);
    assert_eq!(s.empirical_quantile_binary(0.25_f64.next_up()), 30.);
    assert_eq!(s.empirical_quantile_binary(0.25_f64.next_down()), 20.);
    assert_eq!(s.empirical_quantile_binary(0.3), 30.);
    assert_eq!(s.empirical_quantile_binary(0.0), 10.);
    assert_eq!(s.empirical_quantile_binary(f64::from_bits(1)), 10.);
    assert_eq!(s.empirical_quantile_binary(1.0), 80.);
    assert_eq!(s.empirical_quantile_binary(1.0_f64.next_down()), 80.);
    // The binary value of 0.1 is just above 1/10: rank 2 of 10, where the
    // exact rational 1/10 gives rank 1.
    assert_eq!(binary_lower_rank_index(0.1, 10), 1);
    assert_eq!(ratio(1, 10).index(10), 0);
    assert_eq!(binary_lower_rank_index(0.5, usize::MAX), usize::MAX / 2);
    // Binary 0.7 and 0.999 are just below their decimals, so n p falls
    // just below an integer and still rounds up to it.
    for (p, n, index) in [
        (0.375, 8, 2),
        (0.7, 10, 6),
        (1e-300, 3, 0),
        (0.999, 1000, 998),
    ] {
        assert_eq!(binary_lower_rank_index(p, n), index, "p={p} n={n}");
    }
}
