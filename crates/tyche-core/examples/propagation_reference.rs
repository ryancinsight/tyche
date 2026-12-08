//! Joint first-order covariance with a hand-derived dense reference.

use tyche_core::uncertainty::{FactorPropagationError, propagate_factor_covariance};

fn main() {
    let jacobian = [[1.0_f64, 2.0], [3.0, -1.0]];
    let factor = [
        [1.0, 1.0, 1.0, 1.0, 0.0, 0.0],
        [1.0, 0.0, 0.0, 0.0, 2.0, 2.0],
    ];
    let result = propagate_factor_covariance(&jacobian, &factor).expect("finite integer fixture");
    let expected = [[44.0_f64, -1.0], [-1.0, 39.0]];
    assert_eq!(
        result.map(|row| row.map(f64::to_bits)),
        expected.map(|row| row.map(f64::to_bits))
    );

    for (factor, expected) in [
        ([[2.0, 0.0], [2.0, 0.0]], 0.0_f64),
        ([[2.0, 0.0], [0.0, 2.0]], 8.0),
        ([[2.0, 0.0], [-2.0, 0.0]], 16.0),
    ] {
        let result = propagate_factor_covariance(&[[1.0_f64, -1.0]], &factor)
            .expect("finite shared-source fixture");
        assert_eq!(result[0][0].to_bits(), expected.to_bits());
    }
    // Exact variance is one, not zero; interim policy refuses absorption.
    assert_eq!(
        propagate_factor_covariance(
            &[[9_007_199_254_740_992.0_f64, 1.0, -9_007_199_254_740_992.0]],
            &[[1.0], [1.0], [1.0]],
        ),
        Err(FactorPropagationError::LostSummand)
    );
}
