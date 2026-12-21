//! First-order propagation of correlated inputs, checked against values
//! contracted by hand in integers.

use tyche_core::uncertainty::{
    PropagationError, propagate_covariance, propagate_factor_covariance, variance_budget,
};

fn main() -> Result<(), PropagationError> {
    // Inputs with variances 4 and 9 and covariance 1, through two outputs.
    let covariance = [[4.0_f64, 1.0], [1.0, 9.0]];
    let jacobian = [[1.0, 2.0], [3.0, -1.0]];
    let output = propagate_covariance(&jacobian, &covariance)?;
    assert_eq!(output, [[44.0, -1.0], [-1.0, 39.0]]);
    println!("J C Jᵀ = {output:?}");

    // The same covariance as six independent unit sources.
    let factor = [
        [1.0, 1.0, 1.0, 1.0, 0.0, 0.0],
        [1.0, 0.0, 0.0, 0.0, 2.0, 2.0],
    ];
    assert_eq!(propagate_factor_covariance(&jacobian, &factor)?, output);

    // Where y = x1 - 2 x2 gets its variance: two direct terms and a
    // negative cross term.
    let budget = variance_budget(&[1.0, -2.0], &covariance)?;
    assert_eq!(budget.terms(), &[[4.0, -2.0], [-2.0, 36.0]]);
    assert_eq!(budget.total().to_bits(), 36.0_f64.to_bits());
    println!(
        "budget terms = {:?}, total = {}",
        budget.terms(),
        budget.total()
    );

    // Cancellation: J = [2^53, 1, -2^53] with three fully correlated unit
    // inputs has variance exactly 1; sequential addition would give 0.
    let large = 9_007_199_254_740_992.0_f64;
    let variance = propagate_factor_covariance(&[[large, 1.0, -large]], &[[1.0], [1.0], [1.0]])?;
    assert_eq!(variance, [[1.0]]);
    println!("cancelling variance = {}", variance[0][0]);
    Ok(())
}
