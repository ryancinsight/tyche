//! Monte Carlo propagation of `y = x²` with `x ~ N(0, 1)`, checked against
//! its analytical mean 1 and variance 2 within a sampling bound declared
//! before the run, and against the first-order result, which gives 0 and 0.

use core::num::NonZeroU64;

use tyche_core::sampling::{Seed, SplitMix64};
use tyche_core::uncertainty::{
    CorrelatedGaussian, MonteCarloError, MonteCarloPolicy, propagate_factor_covariance,
    propagate_monte_carlo,
};

fn main() -> Result<(), MonteCarloError> {
    let input = CorrelatedGaussian::new([0.0_f64], [[1.0]])?;
    let batch = NonZeroU64::new(10_000).ok_or(MonteCarloError::InvalidPolicy)?;
    let policy = MonteCarloPolicy::<f64, SplitMix64>::fixed(Seed::new(2026), batch, 20)?;
    let report = propagate_monte_carlo(&input, &policy, |&[x]| [x * x])?;

    // Declared bound: four analytical standard errors, √(2/N) for the mean
    // and √(56/N)/(2√2) for the standard uncertainty (μ4 = 60, σ⁴ = 4).
    let n = 200_000.0_f64;
    let mean_bound = 4.0 * (2.0 / n).sqrt();
    let uncertainty_bound = 4.0 * (56.0 / n).sqrt() / (2.0 * 2.0_f64.sqrt());
    let [mean] = *report.mean();
    let [uncertainty] = report.standard_uncertainty();
    assert!((mean - 1.0).abs() <= mean_bound);
    assert!((uncertainty - 2.0_f64.sqrt()).abs() <= uncertainty_bound);
    println!(
        "sampled mean {mean:.4} ± {:.4}, standard uncertainty {uncertainty:.4} ± {:.4}",
        report.mean_standard_error()[0],
        report.uncertainty_standard_error()[0],
    );

    // The linearization at x = 0 has J = 0: it misses the curvature, and
    // the comparison says so in standard errors.
    let first_order = propagate_factor_covariance(&[[0.0]], input.factor())
        .map_err(|_| MonteCarloError::NonFinite)?;
    let [comparison] = report.compare_first_order(&first_order)?;
    assert!(comparison.mean_score() > 10.0 && comparison.uncertainty_score() > 10.0);
    println!(
        "first order: mean {} (score {:.0}), standard uncertainty {} (score {:.0})",
        comparison.first_order_mean(),
        comparison.mean_score(),
        comparison.first_order_uncertainty(),
        comparison.uncertainty_score(),
    );
    Ok(())
}
