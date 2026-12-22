//! Distribution functions against mpmath references at exact binary64
//! inputs (`distribution_fixtures`, from
//! `scripts/generate_distribution_fixtures.py`), plus the evaluation
//! policy, discrete quantile exactness and scalar genericity.
//!
//! Errors are in ulps of the reference (units of the least subnormal for a
//! subnormal reference); logarithms below 1 in magnitude in units of
//! `2^-53` absolute; quantiles in ulps of the root over
//! `max(1, conditioning)`. The bounds are the measured maxima rounded up,
//! plus one: regressions, not claims beyond the fixtures.

#![expect(
    clippy::float_cmp,
    reason = "edge values and exact discrete probabilities are compared exactly"
)]

use eunomia::{F32, F64, RealField};
use mnemosyne::counting::{AllocationDelta, measure};
use tyche_core::{
    Bernoulli, Beta, Binomial, ChiSquared, ContinuousDistribution, DiscreteDistribution,
    DistributionError, Exponential, FisherF, Gamma, Normal, Poisson, StudentT, Uniform,
};

use super::distribution_fixtures as fixtures;

const LEAST_SUBNORMAL: f64 = f64::from_bits(1);

fn ulp(reference: f64) -> f64 {
    let magnitude = reference.abs();
    if magnitude < f64::MIN_POSITIVE {
        LEAST_SUBNORMAL
    } else {
        // 2^(e - 52) for magnitude in [2^e, 2^(e + 1)), as bits.
        let biased = (magnitude.to_bits() >> 52) & 0x7ff;
        if biased > 52 {
            f64::from_bits((biased - 52) << 52)
        } else {
            f64::from_bits(1 << (biased - 1))
        }
    }
}

/// Error of `actual` against `hi + lo` in ulps of `hi`.
fn ulps(actual: f64, hi: f64, lo: f64) -> f64 {
    if hi.is_infinite() || actual.is_infinite() {
        return if actual == hi { 0.0 } else { f64::INFINITY };
    }
    if actual.is_nan() {
        return f64::INFINITY;
    }
    ((actual - hi) - lo).abs() / ulp(hi)
}

/// Error of a logarithm: ulps where the reference is at least 1 in
/// magnitude, units of `2^-53` absolute below.
fn log_error(actual: f64, hi: f64, lo: f64) -> f64 {
    if hi.abs() >= 1.0 || hi.is_infinite() {
        ulps(actual, hi, lo)
    } else if actual.is_finite() {
        ((actual - hi) - lo).abs() / f64::EPSILON * 2.0
    } else {
        f64::INFINITY
    }
}

#[derive(Default, Debug, Clone, Copy)]
struct Maxima {
    pdf: f64,
    ln_pdf: f64,
    cdf: f64,
    sf: f64,
    quantile: f64,
    isf: f64,
}

impl Maxima {
    fn forward(&mut self, row: &[f64], values: [f64; 4], context: &str) {
        let refs = &row[row.len() - 8..];
        let errors = [
            ulps(values[0], refs[0], refs[1]),
            log_error(values[1], refs[2], refs[3]),
            ulps(values[2], refs[4], refs[5]),
            ulps(values[3], refs[6], refs[7]),
        ];
        for (slot, (error, name)) in [&mut self.pdf, &mut self.ln_pdf, &mut self.cdf, &mut self.sf]
            .into_iter()
            .zip(errors.into_iter().zip(["pdf", "ln_pdf", "cdf", "sf"]))
        {
            assert!(error.is_finite(), "{context} {name} at {row:?}: {values:?}");
            *slot = slot.max(error);
        }
    }

    fn inverse(&mut self, row: &[f64], actual: f64, context: &str) {
        let n = row.len();
        let (root, conditioning, upper) = (row[n - 3], row[n - 2], row[n - 1] == 1.0);
        let error = ulps(actual, root, 0.0) / conditioning.max(1.0);
        assert!(
            error.is_finite(),
            "{context} inverse at {row:?}: {actual:e}"
        );
        let slot = if upper {
            &mut self.isf
        } else {
            &mut self.quantile
        };
        *slot = slot.max(error);
    }

    fn check(&self, name: &str, bounds: [f64; 6]) {
        let measured = [
            self.pdf,
            self.ln_pdf,
            self.cdf,
            self.sf,
            self.quantile,
            self.isf,
        ];
        println!(
            "{name}: pdf {:.2}, ln_pdf {:.2}, cdf {:.2}, sf {:.2}, quantile {:.2}, isf {:.2}",
            measured[0], measured[1], measured[2], measured[3], measured[4], measured[5]
        );
        for ((value, bound), function) in measured
            .into_iter()
            .zip(bounds)
            .zip(["pdf", "ln_pdf", "cdf", "sf", "quantile", "isf"])
        {
            assert!(value <= bound, "{name} {function}: {value:.2} > {bound}");
        }
    }
}

fn continuous(
    name: &str,
    forward: &[&[f64]],
    inverse: &[&[f64]],
    parameters: usize,
    build: impl Fn(&[f64]) -> Box<dyn ContinuousDistribution<f64>>,
    bounds: [f64; 6],
) {
    let mut maxima = Maxima::default();
    for row in forward {
        let distribution = build(&row[..parameters]);
        let x = row[parameters];
        maxima.forward(
            row,
            [
                distribution.pdf(x),
                distribution.ln_pdf(x),
                distribution.cdf(x),
                distribution.sf(x),
            ],
            name,
        );
    }
    for row in inverse {
        let distribution = build(&row[..parameters]);
        let p = row[parameters];
        let actual = if row[row.len() - 1] == 1.0 {
            distribution.isf(p)
        } else {
            distribution.quantile(p)
        };
        maxima.inverse(row, actual, name);
    }
    maxima.check(name, bounds);
}

fn rows<const N: usize>(table: &[[f64; N]]) -> Vec<&[f64]> {
    table.iter().map(<[f64; N]>::as_slice).collect()
}

#[test]
fn continuous_distributions_match_references() {
    continuous(
        "normal",
        &rows(fixtures::NORMAL),
        &rows(fixtures::NORMAL_QUANTILE),
        2,
        |p| Box::new(Normal::new(p[0], p[1]).expect("valid parameters")),
        BOUNDS_NORMAL,
    );
    continuous(
        "uniform",
        &rows(fixtures::UNIFORM),
        &rows(fixtures::UNIFORM_QUANTILE),
        2,
        |p| Box::new(Uniform::new(p[0], p[1]).expect("valid parameters")),
        BOUNDS_UNIFORM,
    );
    continuous(
        "exponential",
        &rows(fixtures::EXPONENTIAL),
        &rows(fixtures::EXPONENTIAL_QUANTILE),
        1,
        |p| Box::new(Exponential::new(p[0]).expect("valid parameters")),
        BOUNDS_EXPONENTIAL,
    );
    continuous(
        "gamma",
        &rows(fixtures::GAMMA),
        &rows(fixtures::GAMMA_QUANTILE),
        2,
        |p| Box::new(Gamma::new(p[0], p[1]).expect("valid parameters")),
        BOUNDS_GAMMA,
    );
    continuous(
        "chi-square",
        &rows(fixtures::CHI_SQUARED),
        &rows(fixtures::CHI_SQUARED_QUANTILE),
        1,
        |p| Box::new(ChiSquared::new(p[0]).expect("valid parameters")),
        BOUNDS_CHI_SQUARED,
    );
    continuous(
        "beta",
        &rows(fixtures::BETA),
        &rows(fixtures::BETA_QUANTILE),
        2,
        |p| Box::new(Beta::new(p[0], p[1]).expect("valid parameters")),
        BOUNDS_BETA,
    );
    continuous(
        "t",
        &rows(fixtures::STUDENT_T),
        &rows(fixtures::STUDENT_T_QUANTILE),
        1,
        |p| Box::new(StudentT::new(p[0]).expect("valid parameters")),
        BOUNDS_STUDENT_T,
    );
    continuous(
        "F",
        &rows(fixtures::FISHER_F),
        &rows(fixtures::FISHER_F_QUANTILE),
        2,
        |p| Box::new(FisherF::new(p[0], p[1]).expect("valid parameters")),
        BOUNDS_FISHER_F,
    );
}

#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "fixture counts are exact nonnegative integers below 2^53"
)]
fn count(value: f64) -> u64 {
    value as u64
}

fn discrete(
    name: &str,
    table: &[&[f64]],
    parameters: usize,
    build: impl Fn(&[f64]) -> Box<dyn DiscreteDistribution<f64>>,
    bounds: [f64; 4],
) {
    let mut maxima = Maxima::default();
    for row in table {
        let distribution = build(&row[..parameters]);
        let k = count(row[parameters]);
        maxima.forward(
            row,
            [
                distribution.pmf(k),
                distribution.ln_pmf(k),
                distribution.cdf(k),
                distribution.sf(k),
            ],
            name,
        );
    }
    maxima.check(name, [bounds[0], bounds[1], bounds[2], bounds[3], 0.0, 0.0]);
}

#[test]
fn discrete_distributions_match_references() {
    discrete(
        "binomial",
        &rows(fixtures::BINOMIAL),
        2,
        |p| Box::new(Binomial::new(count(p[0]), p[1]).expect("valid parameters")),
        BOUNDS_BINOMIAL,
    );
    discrete(
        "Poisson",
        &rows(fixtures::POISSON),
        1,
        |p| Box::new(Poisson::new(p[0]).expect("valid parameters")),
        BOUNDS_POISSON,
    );
}

// Measured maxima rounded up, plus one: pdf, ln_pdf, cdf, sf, quantile, isf.
const BOUNDS_NORMAL: [f64; 6] = [3.0, 2.0, 3.0, 3.0, 2.0, 2.0];
const BOUNDS_UNIFORM: [f64; 6] = [2.0, 2.0, 2.0, 2.0, 1.0, 1.0];
const BOUNDS_EXPONENTIAL: [f64; 6] = [2.0, 2.0, 2.0, 2.0, 2.0, 2.0];
const BOUNDS_GAMMA: [f64; 6] = [4.0, 2.0, 3.0, 3.0, 2.0, 3.0];
const BOUNDS_CHI_SQUARED: [f64; 6] = [2.0, 2.0, 3.0, 3.0, 2.0, 2.0];
const BOUNDS_BETA: [f64; 6] = [3.0, 2.0, 5.0, 5.0, 5.0, 5.0];
const BOUNDS_STUDENT_T: [f64; 6] = [5.0, 5.0, 5.0, 5.0, 3.0, 4.0];
const BOUNDS_FISHER_F: [f64; 6] = [4.0, 4.0, 4.0, 4.0, 4.0, 5.0];
const BOUNDS_BINOMIAL: [f64; 4] = [3.0, 3.0, 4.0, 5.0];
const BOUNDS_POISSON: [f64; 4] = [3.0, 2.0, 4.0, 4.0];

/// Smallest-`k` exactness of discrete quantiles against the distribution's
/// own (rounded) functions, from every starting distance.
#[test]
fn discrete_quantiles_are_exact_for_the_computed_functions() {
    let probabilities = [
        1e-300,
        1e-30,
        1e-10,
        0.001,
        0.025,
        0.1,
        0.3,
        0.5,
        0.7,
        0.9,
        0.975,
        0.999,
        1.0 - 1e-12,
    ];
    let check = |name: &str, distribution: &dyn DiscreteDistribution<f64>, lower: u64| {
        for p in probabilities {
            let k = distribution
                .quantile(p)
                .expect("a probability inside the unit interval");
            assert!(distribution.cdf(k) >= p, "{name} quantile({p})");
            if k > lower {
                assert!(distribution.cdf(k - 1) < p, "{name} quantile({p}) = {k}");
            }
            let k = distribution
                .isf(p)
                .expect("a probability inside the unit interval");
            assert!(distribution.sf(k) <= p, "{name} isf({p})");
            if k > lower {
                assert!(distribution.sf(k - 1) > p, "{name} isf({p}) = {k}");
            }
        }
    };
    for (n, p) in [
        (0, 0.3),
        (1, 0.5),
        (10, 0.5),
        (40, 0.01),
        (1000, 0.999),
        (1_000_000, 1e-6),
        (1 << 40, 0.37),
        ((1 << 53) - 1, 0.5),
        (25, 0.0),
        (25, 1.0),
    ] {
        let binomial = Binomial::new(n, p).expect("valid parameters");
        let lower = if p == 1.0 { n } else { 0 };
        check(&format!("binomial({n}, {p})"), &binomial, lower);
    }
    for lambda in [0.0, 1e-8, 0.3, 3.0, 50.0, 1e6, 1e15] {
        check(
            &format!("Poisson({lambda})"),
            &Poisson::new(lambda).expect("valid parameters"),
            0,
        );
    }
    for p in [0.0, 0.2, 0.5, 1.0] {
        let lower = u64::from(p == 1.0);
        check(
            &format!("Bernoulli({p})"),
            &Bernoulli::new(p).expect("valid parameters"),
            lower,
        );
    }
}

#[test]
fn quantiles_match_hand_values() {
    // SciPy 1.18.1 ppf values, which agree with these to the last digit.
    let close = |a: f64, b: f64| (a - b).abs() <= 4.0 * f64::EPSILON * b.abs();
    assert!(close(
        Normal::standard().quantile(0.975_f64),
        1.959_963_984_540_054
    ));
    assert!(close(
        StudentT::new(10.0_f64)
            .expect("valid parameters")
            .quantile(0.975),
        2.228_138_851_986_274
    ));
    assert!(close(
        ChiSquared::new(10.0_f64)
            .expect("valid parameters")
            .quantile(0.95),
        18.307_038_053_275_146
    ));
    assert!(close(
        FisherF::new(3.0_f64, 12.0)
            .expect("valid parameters")
            .quantile(0.95),
        3.490_294_819_497_605_4
    ));
    assert_eq!(
        Binomial::new(20, 0.3_f64)
            .expect("valid parameters")
            .quantile(0.5),
        Some(6)
    );
    assert_eq!(
        Poisson::new(4.5_f64)
            .expect("valid parameters")
            .quantile(0.9),
        Some(7)
    );
}

#[test]
fn continuous_evaluation_policy_at_edges() {
    let normal = Normal::new(1.0_f64, 2.0).expect("valid parameters");
    assert!(normal.pdf(f64::NAN).is_nan() && normal.cdf(f64::NAN).is_nan());
    assert_eq!(normal.cdf(f64::NEG_INFINITY), 0.0);
    assert_eq!(normal.sf(f64::NEG_INFINITY), 1.0);
    assert_eq!(normal.ln_pdf(f64::INFINITY), f64::NEG_INFINITY);
    assert_eq!(normal.quantile(0.0), f64::NEG_INFINITY);
    assert_eq!(normal.quantile(1.0), f64::INFINITY);
    assert_eq!(normal.isf(0.0), f64::INFINITY);
    for p in [-0.1, 1.1, f64::NAN] {
        assert!(normal.quantile(p).is_nan() && normal.isf(p).is_nan());
    }

    let gamma = Gamma::new(0.5_f64, 2.0).expect("valid parameters");
    assert_eq!(gamma.pdf(0.0), f64::INFINITY);
    assert_eq!(gamma.pdf(-1.0), 0.0);
    assert_eq!(gamma.ln_pdf(-1.0), f64::NEG_INFINITY);
    assert_eq!(gamma.cdf(-1.0), 0.0);
    assert_eq!(gamma.sf(0.0), 1.0);
    assert_eq!(gamma.quantile(0.0), 0.0);
    assert_eq!(gamma.quantile(1.0), f64::INFINITY);
    assert_eq!(
        Gamma::new(1.0_f64, 4.0).expect("valid parameters").pdf(0.0),
        0.25
    );
    assert_eq!(
        Gamma::new(3.0_f64, 4.0).expect("valid parameters").pdf(0.0),
        0.0
    );

    let beta = Beta::new(2.0_f64, 0.5).expect("valid parameters");
    assert_eq!(beta.pdf(1.0), f64::INFINITY);
    assert_eq!(beta.pdf(1.5), 0.0);
    assert_eq!(beta.cdf(1.5), 1.0);
    assert_eq!(beta.quantile(1.0), 1.0);
    assert_eq!(beta.isf(1.0), 0.0);

    let fisher = FisherF::new(2.0_f64, 7.0).expect("valid parameters");
    assert_eq!(fisher.pdf(0.0), 1.0);
    assert_eq!(
        FisherF::new(1.0_f64, 7.0)
            .expect("valid parameters")
            .pdf(0.0),
        f64::INFINITY
    );
    assert_eq!(
        FisherF::new(3.0_f64, 7.0)
            .expect("valid parameters")
            .pdf(0.0),
        0.0
    );
    assert_eq!(fisher.cdf(f64::INFINITY), 1.0);
    assert_eq!(fisher.isf(0.0), f64::INFINITY);

    let t = StudentT::new(3.0_f64).expect("valid parameters");
    assert_eq!(t.cdf(0.0), 0.5);
    assert_eq!(t.quantile(0.5), 0.0);
    assert_eq!(t.isf(0.5).to_bits(), 0.0_f64.to_bits());
    assert_eq!(t.cdf(f64::INFINITY), 1.0);
    assert_eq!(t.mean(), Some(0.0));
    assert_eq!(t.variance(), Some(3.0));
    assert_eq!(
        StudentT::new(2.0_f64).expect("valid parameters").variance(),
        None
    );
    assert_eq!(
        StudentT::new(0.5_f64).expect("valid parameters").mean(),
        None
    );
    assert_eq!(
        FisherF::new(3.0_f64, 4.0)
            .expect("valid parameters")
            .variance(),
        None
    );

    let uniform = Uniform::new(-f64::MAX, f64::MAX).expect("valid parameters");
    assert_eq!(uniform.cdf(0.0), 0.5);
    assert_eq!(uniform.quantile(0.75), f64::MAX / 2.0);
    assert!(uniform.pdf(0.0) > 0.0);
}

#[test]
fn discrete_evaluation_policy_at_edges() {
    let poisson = Poisson::new(0.0_f64).expect("valid parameters");
    assert_eq!(poisson.pmf(0), 1.0);
    assert_eq!(poisson.pmf(1), 0.0);
    assert_eq!(poisson.ln_pmf(0), 0.0);
    assert_eq!(poisson.quantile(1.0), Some(0));
    assert_eq!(
        Poisson::new(2.0_f64)
            .expect("valid parameters")
            .quantile(1.0),
        None
    );
    assert_eq!(
        Poisson::new(2.0_f64).expect("valid parameters").isf(0.0),
        None
    );
    assert_eq!(
        Poisson::new(2.0_f64)
            .expect("valid parameters")
            .quantile(f64::NAN),
        None
    );

    let binomial = Binomial::new(12, 1.0_f64).expect("valid parameters");
    assert_eq!(binomial.pmf(12), 1.0);
    assert_eq!(binomial.pmf(11), 0.0);
    assert_eq!(binomial.quantile(0.0), Some(12));
    assert_eq!(binomial.cdf(11), 0.0);
    assert_eq!(binomial.pmf(13), 0.0);
    assert_eq!(binomial.ln_pmf(13), f64::NEG_INFINITY);

    let coin = Bernoulli::new(1.0_f64).expect("valid parameters");
    assert_eq!(coin.quantile(0.0), Some(1));
    assert_eq!(coin.ln_pmf(1), 0.0);
}

#[test]
fn invalid_parameters_are_named() {
    assert_eq!(
        Normal::new(0.0_f64, 0.0),
        Err(DistributionError::NotPositive { parameter: "scale" })
    );
    assert_eq!(
        Normal::new(f64::NAN, 1.0),
        Err(DistributionError::NonFinite {
            parameter: "location"
        })
    );
    assert_eq!(
        Uniform::new(1.0_f64, 1.0),
        Err(DistributionError::EmptyInterval)
    );
    assert_eq!(
        Gamma::new(1.0_f64, f64::INFINITY),
        Err(DistributionError::NonFinite { parameter: "scale" })
    );
    assert_eq!(
        Poisson::new(-1.0_f64),
        Err(DistributionError::Negative { parameter: "rate" })
    );
    assert_eq!(
        Bernoulli::new(1.5_f64),
        Err(DistributionError::NotProbability {
            parameter: "probability"
        })
    );
    assert_eq!(
        Binomial::new(1 << 53, 0.5_f64),
        Err(DistributionError::TooManyTrials)
    );
    assert!(Binomial::new((1 << 53) - 1, 0.5_f64).is_ok());
    assert_eq!(
        StudentT::new(-2.0_f64),
        Err(DistributionError::NotPositive {
            parameter: "degrees_of_freedom"
        })
    );
    assert_eq!(
        DistributionError::EmptyInterval.to_string(),
        "uniform lower end is not below upper end"
    );
    let subnormal = 1e-310_f64;
    assert_eq!(
        StudentT::new(subnormal),
        Err(DistributionError::Subnormal {
            parameter: "degrees_of_freedom"
        })
    );
    assert_eq!(
        ChiSquared::new(subnormal),
        Err(DistributionError::Subnormal {
            parameter: "degrees_of_freedom"
        })
    );
    assert_eq!(
        Gamma::new(subnormal, 1.0),
        Err(DistributionError::Subnormal { parameter: "shape" })
    );
    assert_eq!(
        Beta::new(1.0, subnormal),
        Err(DistributionError::Subnormal { parameter: "beta" })
    );
    assert_eq!(
        FisherF::new(subnormal, 1.0),
        Err(DistributionError::Subnormal {
            parameter: "numerator"
        })
    );
    assert!(Gamma::new(f64::MIN_POSITIVE, 1.0).is_ok());
    // A subnormal scale is still a scale.
    assert!(Gamma::new(1.0, subnormal).is_ok());
    assert_eq!(
        DistributionError::Subnormal { parameter: "shape" }.to_string(),
        "distribution parameter shape is below the normal range"
    );
}

#[test]
fn extreme_inputs_give_limits_not_nan() {
    // Standardized squares that overflow.
    let normal = Normal::new(0.0_f64, 1.0).expect("valid parameters");
    assert_eq!(normal.ln_pdf(1e200), f64::NEG_INFINITY);
    assert_eq!(normal.pdf(1e200), 0.0);
    let t = StudentT::new(1e30_f64).expect("valid parameters");
    assert_eq!(t.ln_pdf(1e200), f64::NEG_INFINITY);
    // Shapes whose tail logarithm overflows: the root is the support's end.
    let tiny_t = StudentT::new(1e-306_f64).expect("valid parameters");
    assert_eq!(tiny_t.quantile(1e-300), f64::NEG_INFINITY);
    let tiny_gamma = Gamma::new(1e-306_f64, 1.0).expect("valid parameters");
    assert_eq!(tiny_gamma.quantile(1e-300), 0.0);
    // Parameters above 2^46 are refused (the first-order correction for their
    // rounded argument no longer holds); at 2^46 the F median stays exact.
    assert_eq!(
        FisherF::new(f64::MAX, 0.5),
        Err(DistributionError::TooLarge {
            parameter: "numerator"
        })
    );
    assert_eq!(
        Gamma::new(1e40_f64, 3.0),
        Err(DistributionError::TooLarge { parameter: "shape" })
    );
    let wide = 70_368_744_177_664.0_f64; // 2^46
    let fisher = FisherF::new(wide, wide).expect("valid parameters");
    assert!(
        (fisher.cdf(1.0) - 0.5).abs() <= f64::EPSILON,
        "{}",
        fisher.cdf(1.0)
    );
    // A power-of-two scale keeps x / theta exact, so any shape works:
    // P(k, k) = 1/2 + 1 / (3 sqrt(2 pi k)) + O(1/k).
    // P(k, k) = 1/2 + 1 / (3 sqrt(2 pi k)) + O(1/k): 1/2 + 1.33e-16 at
    // k = 1e30, which rounds to 1/2 + 2^-53.
    let gamma = Gamma::new(1e30_f64, 4.0).expect("valid parameters");
    assert_eq!(gamma.cdf(4e30), 0.5 + f64::EPSILON / 2.0);
    assert_eq!(gamma.sf(4e30), 0.5 - f64::EPSILON / 2.0);
    // Power-of-two scales, subnormal ones included, admit any shape.
    assert!(Gamma::new(1e40_f64, f64::from_bits(1)).is_ok());
    assert_eq!(
        Gamma::new(1e40_f64, 3.0 * f64::from_bits(1)),
        Err(DistributionError::TooLarge { parameter: "shape" })
    );
    assert_eq!(
        FisherF::new(1.0, 1e20_f64),
        Err(DistributionError::TooLarge {
            parameter: "denominator"
        })
    );
    // A tiny degree of freedom cancels the tail constant: the probabilities
    // stay inside [0, 1] (the complement near 0 is a documented limit).
    let skewed = FisherF::new(0.333_818_145_103_357_83_f64, 8.754_338_425_579_417e-301)
        .expect("valid parameters");
    let x = 1.473_304_938_149_459_8e151;
    assert!((0.0..=1.0).contains(&skewed.cdf(x)) && skewed.sf(x) == 1.0);
    let tiny_shape = ChiSquared::new(1e-20_f64).expect("valid parameters");
    assert_eq!(tiny_shape.cdf(f64::from_bits(1)), 1.0);
    assert_eq!(
        DistributionError::TooLarge { parameter: "shape" }.to_string(),
        "distribution parameter shape is above 2^46"
    );
    for (d1, d2) in [
        (wide, wide),
        (1e-300, wide),
        (wide, 1e-300),
        (1e-300, 1e-300),
    ] {
        let fisher = FisherF::new(d1, d2).expect("valid parameters");
        for x in [f64::from_bits(1), 1e-300, 1.0, 1e300, f64::MAX] {
            for value in [fisher.pdf(x), fisher.ln_pdf(x), fisher.cdf(x), fisher.sf(x)] {
                assert!(!value.is_nan(), "F({d1:e}, {d2:e}) at {x:e}");
            }
            assert!((0.0..=1.0).contains(&fisher.cdf(x)) && (0.0..=1.0).contains(&fisher.sf(x)));
        }
    }
}

fn rounds_once_from_binary64<T: RealField>() {
    let to = T::from_f64;
    let wide = Normal::new(1.0_f64, 3.0).expect("valid parameters");
    let narrow = Normal::new(to(1.0), to(3.0)).expect("valid parameters");
    for x in [-30.0, -2.5, 0.0, 1.0, 7.75] {
        assert_eq!(narrow.cdf(to(x)), to(wide.cdf(x)));
        assert_eq!(narrow.pdf(to(x)), to(wide.pdf(x)));
    }
    let wide = Binomial::new(30, 0.25_f64).expect("valid parameters");
    let narrow = Binomial::new(30, to(0.25)).expect("valid parameters");
    for k in 0..=30 {
        assert_eq!(narrow.cdf(k), to(wide.cdf(k)));
    }
    let p = to(0.3);
    let k = narrow
        .quantile(p)
        .expect("a probability inside the unit interval");
    assert!(narrow.cdf(k) >= p && (k == 0 || narrow.cdf(k - 1) < p));
}

#[test]
fn every_scalar_rounds_the_binary64_result_once() {
    rounds_once_from_binary64::<f32>();
    rounds_once_from_binary64::<f64>();
    rounds_once_from_binary64::<F32>();
    rounds_once_from_binary64::<F64>();
}

#[test]
fn evaluation_does_not_allocate() {
    let t = StudentT::new(7.5_f64).expect("valid parameters");
    let binomial = Binomial::new(1000, 0.4_f64).expect("valid parameters");
    let (sum, allocations) = measure(|| {
        let mut sum = 0.0;
        for i in 0..100 {
            let x = f64::from(i) / 10.0 - 5.0;
            sum += t.cdf(x) + t.pdf(x) + t.quantile(0.01 * f64::from(i).max(1.0) / 1.01);
        }
        sum + binomial.cdf(400)
            + f64::from(u32::try_from(binomial.quantile(0.9).unwrap_or(0)).unwrap_or(0))
    });
    assert!(sum.is_finite());
    assert_eq!(allocations, AllocationDelta::default());
}
