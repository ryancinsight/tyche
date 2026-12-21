//! Monte Carlo propagation against analytical moments.
//!
//! Every tolerance is declared before the run from the distribution's
//! analytical moments: a sampled mean must lie within four standard errors
//! `√(σ²/N)` of the truth, a sampled covariance entry within four standard
//! errors `√((σ_ii σ_jj + σ_ij²)/N)` (Gaussian outputs), and a sampled
//! standard uncertainty within four of the run's own batch standard errors.
//! For a correct sampler an analytical four-standard-error check fails with
//! probability about `6 × 10^-5`, and one against the run's own 19-degree-of-
//! freedom batch standard error about `8 × 10^-4` (Student t); the seeds are
//! fixed, so the outcome is reproducible.

#![expect(
    clippy::float_cmp,
    reason = "replay and exact-zero checks compare bit-identical values"
)]

use core::num::NonZeroU64;

use mnemosyne::counting::{AllocationDelta, measure};
use tyche_core::sampling::{Seed, SplitMix64, StandardNormal};
use tyche_core::uncertainty::{
    CorrelatedGaussian, MIN_ADAPTIVE_BATCHES, MonteCarloError, MonteCarloPolicy, MonteCarloReport,
    MonteCarloStop, propagate_covariance, propagate_factor_covariance, propagate_monte_carlo,
};

type Policy = MonteCarloPolicy<f64, SplitMix64>;

fn batch(size: u64) -> NonZeroU64 {
    NonZeroU64::new(size).expect("batch size is positive")
}

fn fixed(seed: u64, size: u64, batches: u64) -> Policy {
    Policy::fixed(Seed::new(seed), batch(size), batches).expect("valid policy")
}

#[expect(clippy::cast_precision_loss, reason = "sample counts are below 2^53")]
fn count<const OUTPUTS: usize>(report: &MonteCarloReport<f64, OUTPUTS>) -> f64 {
    report.samples() as f64
}

fn within(value: f64, expected: f64, tolerance: f64) -> bool {
    (value - expected).abs() <= tolerance
}

/// `x ~ N(0, 1)`, `y = x²`: mean 1, variance 2, central fourth moment 60.
#[test]
fn nonlinear_normal_square_moments() {
    let input = CorrelatedGaussian::new([0.0_f64], [[1.0]]).expect("finite input");
    let report = propagate_monte_carlo(&input, &fixed(0x5eed, 5_000, 20), |&[x]| [x * x])
        .expect("finite model");
    assert_eq!(report.samples(), 100_000);
    assert_eq!(report.batches(), 20);
    assert_eq!(report.stop(), MonteCarloStop::BatchBudget);

    let n = count(&report);
    let mean_error = (2.0 / n).sqrt();
    // Var(s²) ≈ (μ4 − σ⁴)/N and, by the delta method, se(s) = se(s²)/(2σ).
    let uncertainty_error = (56.0 / n).sqrt() / (2.0 * 2.0_f64.sqrt());
    assert!(within(report.mean()[0], 1.0, 4.0 * mean_error));
    assert!(within(
        report.standard_uncertainty()[0],
        2.0_f64.sqrt(),
        4.0 * uncertainty_error
    ));
    // The batch standard errors estimate the analytical ones; with 19
    // degrees of freedom their ratio lies in [0.5, 1.6] but with
    // negligible probability.
    let ratio = report.mean_standard_error()[0] / mean_error;
    assert!((0.5..=1.6).contains(&ratio), "mean error ratio {ratio}");
    let ratio = report.uncertainty_standard_error()[0] / uncertainty_error;
    assert!(
        (0.5..=1.6).contains(&ratio),
        "uncertainty error ratio {ratio}"
    );

    // First order at x = 0: f(0) = 0 and J = 2x = 0, so mean 0 and variance
    // 0. The comparison flags both as far outside sampling noise.
    assert_eq!(report.at_mean(), &[0.0]);
    let first_order = propagate_factor_covariance(&[[0.0]], input.factor()).expect("finite");
    let [comparison] = report.compare_first_order(&first_order).expect("finite");
    assert_eq!(comparison.first_order_mean(), 0.0);
    assert_eq!(comparison.first_order_uncertainty(), 0.0);
    assert!(comparison.mean_score() > 50.0);
    assert!(comparison.uncertainty_score() > 50.0);
}

/// `y = A x + b` with correlated Gaussian `x` is Gaussian with mean
/// `A μ + b` and covariance `A C Aᵀ`; the first order is exact.
#[test]
fn affine_normal_exact_covariance() {
    let factor = [[2.0_f64, 0.0], [1.0, 3.0]];
    let covariance = [[4.0, 2.0], [2.0, 10.0]];
    let jacobian = [[1.0, 2.0], [3.0, -1.0]];
    let input = CorrelatedGaussian::new([1.0, -2.0], factor).expect("finite input");
    let report = propagate_monte_carlo(&input, &fixed(7, 4_000, 20), |&[a, b]| {
        [a + 2.0 * b + 5.0, 3.0 * a - b - 7.0]
    })
    .expect("finite model");
    let expected = propagate_covariance(&jacobian, &covariance).expect("valid covariance");
    assert_eq!(expected, [[52.0, 2.0], [2.0, 34.0]]);
    assert_eq!(report.at_mean(), &[2.0, -2.0]);

    let n = count(&report);
    for row in 0..2 {
        let error = (expected[row][row] / n).sqrt();
        assert!(within(
            report.mean()[row],
            report.at_mean()[row],
            4.0 * error
        ));
        for column in 0..2 {
            let error = ((expected[row][row] * expected[column][column]
                + expected[row][column] * expected[row][column])
                / n)
                .sqrt();
            assert!(within(
                report.covariance()[row][column],
                expected[row][column],
                4.0 * error
            ));
        }
    }
    assert_eq!(report.covariance()[0][1], report.covariance()[1][0]);
    for comparison in report.compare_first_order(&expected).expect("finite") {
        assert!(comparison.mean_score() < 5.0);
        assert!(comparison.uncertainty_score() < 5.0);
    }
}

/// `y = x₁ x₂` with zero means, `σ = (2, 3)` and correlation `ρ`: mean
/// `ρ σ₁ σ₂`, variance `σ₁² σ₂² (1 + ρ²)`. Flipping the sign of the
/// correlation must fail the fixture.
#[test]
fn correlated_product_moments_detect_a_correlation_mutation() {
    let run = |rho: f64| {
        let factor = [[2.0_f64, 0.0], [3.0 * rho, 3.0 * (1.0 - rho * rho).sqrt()]];
        let input = CorrelatedGaussian::new([0.0, 0.0], factor).expect("finite input");
        propagate_monte_carlo(&input, &fixed(11, 5_000, 20), |&[a, b]| [a * b])
            .expect("finite model")
    };
    let rho = 0.6;
    let mean = rho * 6.0;
    let variance = 36.0 * (1.0 + rho * rho);
    let report = run(rho);
    let tolerance = 4.0 * (variance / count(&report)).sqrt();
    assert!(within(report.mean()[0], mean, tolerance));
    assert!(within(
        report.standard_uncertainty()[0],
        variance.sqrt(),
        4.0 * report.uncertainty_standard_error()[0]
    ));
    let mutated = run(-rho);
    assert!(!within(mutated.mean()[0], mean, tolerance));
}

/// `y = exp(x)` with `x ~ N(0.5, 0.4²)`: mean `e^(μ + σ²/2)`, variance
/// `(e^(σ²) − 1) e^(2μ + σ²)`.
#[test]
fn lognormal_moments() {
    let (mu, sigma) = (0.5_f64, 0.4_f64);
    let input = CorrelatedGaussian::new([mu], [[sigma]]).expect("finite input");
    let report =
        propagate_monte_carlo(&input, &fixed(3, 5_000, 20), |&[x]| [x.exp()]).expect("finite");
    let s2 = sigma * sigma;
    let mean = (mu + s2 / 2.0).exp();
    let variance = s2.exp_m1() * (2.0 * mu + s2).exp();
    assert!(within(
        report.mean()[0],
        mean,
        4.0 * (variance / count(&report)).sqrt()
    ));
    assert!(within(
        report.standard_uncertainty()[0],
        variance.sqrt(),
        4.0 * report.uncertainty_standard_error()[0]
    ));
}

/// One shared source drives three inputs; an output that cancels it has
/// exactly zero variance and zero standard errors.
#[test]
fn rank_deficient_factor_and_exact_zero_variance() {
    let input =
        CorrelatedGaussian::new([0.0_f64, 0.0, 0.0], [[1.0], [2.0], [-1.0]]).expect("finite input");
    let report = propagate_monte_carlo(&input, &fixed(5, 1_000, 10), |&[a, b, c]| {
        [a + b + c, 2.0 * a - b]
    })
    .expect("finite model");
    assert_eq!(report.covariance()[1], [0.0, 0.0]);
    assert_eq!(report.mean()[1], 0.0);
    assert_eq!(report.mean_standard_error()[1], 0.0);
    assert_eq!(report.uncertainty_standard_error()[1], 0.0);
    let tolerance = 4.0 * ((4.0 * 4.0 + 0.0) / count(&report)).sqrt();
    assert!(within(report.covariance()[0][0], 4.0, tolerance));

    let first_order =
        propagate_factor_covariance(&[[1.0, 1.0, 1.0], [2.0, -1.0, 0.0]], input.factor())
            .expect("finite");
    assert_eq!(first_order, [[4.0, 0.0], [0.0, 0.0]]);
    let comparison = report.compare_first_order(&first_order).expect("finite");
    assert_eq!(comparison[1].mean_score(), 0.0);
    assert_eq!(comparison[1].uncertainty_score(), 0.0);
}

#[test]
fn draws_replay_from_counter_streams() {
    let input = CorrelatedGaussian::new(
        [1.0_f64, -1.0, 0.0],
        [[1.0, 0.5, 0.0], [0.0, 2.0, 1.0], [0.25, 0.0, 3.0]],
    )
    .expect("finite input");
    let seed = Seed::new(99);
    for sample in [0_u64, 1, 17, u64::MAX] {
        let pair = StandardNormal::<f64, SplitMix64>::pair_at(seed, sample, 0);
        assert_eq!(
            pair[0].to_bits(),
            StandardNormal::<f64, SplitMix64>::at(seed, sample, 0).to_bits()
        );
        let third = StandardNormal::<f64, SplitMix64>::at(seed, sample, 1);
        let mut draw = [0.0; 3];
        input.draw::<SplitMix64>(seed, sample, &mut draw);
        let expected = [
            1.0 + pair[0] + 0.5 * pair[1] + 0.0 * third,
            -1.0 + 0.0 * pair[0] + 2.0 * pair[1] + third,
            0.0 + 0.25 * pair[0] + 0.0 * pair[1] + 3.0 * third,
        ];
        assert_eq!(draw.map(f64::to_bits), expected.map(f64::to_bits));
    }

    let model = |&[a, b, c]: &[f64; 3]| [a * b - c, (a + c).sin()];
    let first = propagate_monte_carlo(&input, &fixed(42, 500, 8), model).expect("finite");
    let again = propagate_monte_carlo(&input, &fixed(42, 500, 8), model).expect("finite");
    assert_eq!(first, again);
    // Rebatching the same 4000 draws changes only the summation order.
    let rebatched = propagate_monte_carlo(&input, &fixed(42, 1_000, 4), model).expect("finite");
    assert_eq!(rebatched.samples(), first.samples());
    for (value, other) in first.mean().iter().zip(rebatched.mean()) {
        assert!(within(*value, *other, 1e-12 * (1.0 + value.abs())));
    }
    let other_seed = propagate_monte_carlo(&input, &fixed(43, 500, 8), model).expect("finite");
    assert_ne!(first.mean(), other_seed.mean());
}

#[test]
fn adaptive_policy_stops_at_tolerance_or_budget() {
    let input = CorrelatedGaussian::new([0.0_f64], [[1.0]]).expect("finite input");
    let square = |&[x]: &[f64; 1]| [x * x];
    let tolerance = 0.05;
    let policy = Policy::adaptive(Seed::new(8), batch(1_000), 100, tolerance).expect("valid");
    let report = propagate_monte_carlo(&input, &policy, square).expect("finite");
    assert_eq!(report.stop(), MonteCarloStop::ToleranceMet);
    assert!((MIN_ADAPTIVE_BATCHES..100).contains(&report.batches()));
    assert_eq!(report.samples(), 1_000 * report.batches());
    assert!(2.0 * report.mean_standard_error()[0] <= tolerance);
    assert!(2.0 * report.uncertainty_standard_error()[0] <= tolerance);
    // The batch before stopping had not met it: the run is the shortest.
    assert!(
        report.batches() > MIN_ADAPTIVE_BATCHES,
        "too loose to show the check"
    );
    let shorter = propagate_monte_carlo(&input, &fixed(8, 1_000, report.batches() - 1), square)
        .expect("finite");
    assert!(
        2.0 * shorter.mean_standard_error()[0] > tolerance
            || 2.0 * shorter.uncertainty_standard_error()[0] > tolerance
    );

    // A tolerance no run can meet uses the whole budget.
    let policy = Policy::adaptive(Seed::new(8), batch(1_000), 12, 1e-6).expect("valid");
    let report = propagate_monte_carlo(&input, &policy, square).expect("finite");
    assert_eq!(report.stop(), MonteCarloStop::BatchBudget);
    assert_eq!(report.batches(), 12);
    // A tolerance every run meets stops at the minimum, not before.
    let policy = Policy::adaptive(Seed::new(8), batch(1_000), 12, 1e9).expect("valid");
    let report = propagate_monte_carlo(&input, &policy, square).expect("finite");
    assert_eq!(report.stop(), MonteCarloStop::ToleranceMet);
    assert_eq!(report.batches(), MIN_ADAPTIVE_BATCHES);
    // A budget of exactly the minimum is accepted; one below could never
    // stop on tolerance.
    assert!(Policy::adaptive(Seed::new(8), batch(1_000), MIN_ADAPTIVE_BATCHES, 1e9).is_ok());
    assert_eq!(
        Policy::adaptive(Seed::new(8), batch(1_000), MIN_ADAPTIVE_BATCHES - 1, 1e9),
        Err(MonteCarloError::InvalidPolicy)
    );
}

/// The reported covariance is the sample covariance (denominator `N − 1`)
/// of exactly the draws `CorrelatedGaussian::draw` gives.
#[test]
fn covariance_is_the_sample_covariance_of_the_draws() {
    let input =
        CorrelatedGaussian::new([1.0_f64, -2.0], [[1.0, 0.0], [0.5, 2.0]]).expect("finite input");
    let report = propagate_monte_carlo(&input, &fixed(21, 2, 2), |&x| x).expect("finite");
    let draws: [[f64; 2]; 4] = core::array::from_fn(|sample| {
        let mut draw = [0.0; 2];
        input.draw::<SplitMix64>(Seed::new(21), sample as u64, &mut draw);
        draw
    });
    let mean: [f64; 2] =
        core::array::from_fn(|i| draws.iter().map(|draw| draw[i]).sum::<f64>() / 4.0);
    for row in 0..2 {
        assert!(within(report.mean()[row], mean[row], 1e-14));
        for column in 0..2 {
            let expected = draws
                .iter()
                .map(|draw| (draw[row] - mean[row]) * (draw[column] - mean[column]))
                .sum::<f64>()
                / 3.0;
            assert!(within(report.covariance()[row][column], expected, 1e-13));
        }
    }
}

/// Across independent seeds the interval `mean ± t₀.₉₇₅,₉ × standard error`
/// from ten batches covers the true mean of `y = x²` at its nominal 95 %.
/// With 400 runs the empirical rate has standard deviation 0.011; the
/// fixture accepts four of those below nominal.
#[test]
fn batch_standard_errors_have_nominal_coverage() {
    let input = CorrelatedGaussian::new([0.0_f64], [[1.0]]).expect("finite input");
    let t_quantile = 2.262_157_162_8; // Student t, 9 degrees of freedom, 0.975
    let runs = 400_u32;
    let covered = (0..runs)
        .filter(|&run| {
            let report =
                propagate_monte_carlo(&input, &fixed(1_000 + u64::from(run), 200, 10), |&[x]| {
                    [x * x]
                })
                .expect("finite");
            within(
                report.mean()[0],
                1.0,
                t_quantile * report.mean_standard_error()[0],
            )
        })
        .count();
    let rate = f64::from(u32::try_from(covered).expect("at most runs")) / f64::from(runs);
    assert!(
        rate >= 0.95 - 4.0 * (0.95 * 0.05 / f64::from(runs)).sqrt(),
        "rate {rate}"
    );
    assert!(rate <= 1.0 - 1e-9, "rate {rate}");
}

#[test]
fn single_precision_runs_natively() {
    let input = CorrelatedGaussian::new([0.0_f32], [[1.0]]).expect("finite input");
    let policy =
        MonteCarloPolicy::<f32, SplitMix64>::fixed(Seed::new(2), batch(2_000), 10).expect("valid");
    let report = propagate_monte_carlo(&input, &policy, |&[x]| [x * x]).expect("finite");
    let mean_error = (2.0_f32 / 20_000.0).sqrt();
    assert!((report.mean()[0] - 1.0).abs() <= 4.0 * mean_error);
}

#[test]
fn invalid_inputs_policies_and_outputs_are_typed_errors() {
    assert_eq!(
        CorrelatedGaussian::<f64, 1, 0>::new([0.0], [[]]),
        Err(MonteCarloError::EmptyDimension)
    );
    assert_eq!(
        CorrelatedGaussian::new([0.0_f64], [[f64::NAN]]),
        Err(MonteCarloError::NonFinite)
    );
    assert_eq!(
        CorrelatedGaussian::new([f64::INFINITY], [[1.0]]),
        Err(MonteCarloError::NonFinite)
    );
    let seed = Seed::new(0);
    for (size, batches) in [(1, 10), (10, 1), (u64::MAX, 2)] {
        assert_eq!(
            Policy::fixed(seed, batch(size), batches),
            Err(MonteCarloError::InvalidPolicy)
        );
    }
    for tolerance in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            Policy::adaptive(seed, batch(10), 10, tolerance),
            Err(MonteCarloError::InvalidPolicy)
        );
    }

    let input = CorrelatedGaussian::new([0.0_f64], [[1.0]]).expect("finite input");
    let policy = fixed(4, 100, 4);
    assert_eq!(
        propagate_monte_carlo(&input, &policy, |_| [0.0; 0]),
        Err(MonteCarloError::EmptyDimension)
    );
    assert_eq!(
        propagate_monte_carlo(&input, &policy, |&[x]| [1.0 / x]),
        Err(MonteCarloError::NonFiniteOutput { sample: None })
    );
    // The first draw above 1.5 is where a model that fails there must stop.
    let first = (0_u64..1_000)
        .find(|&sample| {
            let mut draw = [0.0];
            input.draw::<SplitMix64>(Seed::new(4), sample, &mut draw);
            draw[0] > 1.5
        })
        .expect("a normal stream exceeds 1.5");
    assert_eq!(
        propagate_monte_carlo(&input, &policy, |&[x]| [if x > 1.5 { f64::NAN } else { x }]),
        Err(MonteCarloError::NonFiniteOutput {
            sample: Some(first)
        })
    );
    // An output spread too small for the scalar's centered products.
    assert_eq!(
        propagate_monte_carlo(&input, &policy, |&[x]| [x * 1e-170]),
        Err(MonteCarloError::Unrepresentable)
    );
    // A draw that overflows is the input's fault, not the model's.
    let huge = CorrelatedGaussian::new([1.7e308_f64], [[1e308]]).expect("finite input");
    let first = (0_u64..1_000)
        .find(|&sample| {
            let mut draw = [0.0];
            huge.draw::<SplitMix64>(Seed::new(4), sample, &mut draw);
            !draw[0].is_finite()
        })
        .expect("a draw above about 0.098 overflows");
    assert_eq!(
        propagate_monte_carlo(&huge, &policy, |&[x]| [x * 1e-300]),
        Err(MonteCarloError::NonFiniteInput { sample: first })
    );
    let report = propagate_monte_carlo(&input, &policy, |&[x]| [x]).expect("finite");
    assert_eq!(
        report.compare_first_order(&[[f64::NAN]]),
        Err(MonteCarloError::NonFinite)
    );
}

#[test]
fn propagation_allocates_nothing() {
    let input =
        CorrelatedGaussian::new([0.0_f64, 1.0], [[1.0, 0.0], [0.5, 2.0]]).expect("finite input");
    let policy = fixed(6, 256, 4);
    let (report, allocations) =
        measure(|| propagate_monte_carlo(&input, &policy, |&[a, b]| [a * b, a + b]));
    assert!(report.is_ok());
    assert_eq!(allocations, AllocationDelta::default());
}
