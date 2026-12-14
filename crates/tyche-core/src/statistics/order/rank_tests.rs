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
