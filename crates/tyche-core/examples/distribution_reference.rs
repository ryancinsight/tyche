//! Distribution functions checked against closed forms derived by hand:
//! families that reduce to elementary functions at particular parameters.

use tyche_core::{
    Beta, Binomial, ChiSquared, ContinuousDistribution, DiscreteDistribution, DistributionError,
    Exponential, FisherF, Gamma, Normal, Poisson, StudentT,
};

/// `|actual - expected| <= ulps * eps * |expected|`.
fn check(name: &str, actual: f64, expected: f64, ulps: f64) {
    let error = (actual - expected).abs() / (f64::EPSILON * expected.abs());
    println!("{name:>32} = {actual:<24e} ({error:.2} ulps)");
    assert!(error <= ulps, "{name}: {actual:e} vs {expected:e}");
}

fn gamma_family() -> Result<(), DistributionError> {
    // Gamma(1, theta) is exponential with rate 1 / theta.
    let x = 7.25;
    let gamma = Gamma::new(1.0, 4.0)?;
    let exponential = Exponential::new(0.25)?;
    check(
        "Gamma(1, 4) sf(7.25)",
        gamma.sf(x),
        (-x / 4.0_f64).exp(),
        4.0,
    );
    check(
        "Exp(1/4) sf(7.25)",
        exponential.sf(x),
        (-x / 4.0_f64).exp(),
        2.0,
    );

    // Gamma(2, 1): P = 1 - (1 + x) e^-x, Q = (1 + x) e^-x, deep in the tail.
    let gamma = Gamma::new(2.0, 1.0)?;
    check(
        "Gamma(2, 1) sf(600)",
        gamma.sf(600.0),
        601.0 * (-600.0_f64).exp(),
        8.0,
    );
    check(
        "Gamma(2, 1) cdf(1e-8)",
        gamma.cdf(1e-8),
        5e-17 - 1e-24 / 3.0 + 1e-32 / 8.0,
        8.0,
    );

    // Chi-square with 2 degrees of freedom: 1 - e^(-x/2).
    let chi_square = ChiSquared::new(2.0)?;
    check(
        "ChiSq(2) sf(100)",
        chi_square.sf(100.0),
        (-50.0_f64).exp(),
        8.0,
    );
    check(
        "ChiSq(2) quantile(0.5)",
        chi_square.quantile(0.5),
        2.0 * core::f64::consts::LN_2,
        4.0,
    );

    Ok(())
}

fn beta_family() -> Result<(), DistributionError> {
    // Beta(2, 1): x^2; Beta(1, 3): 1 - (1 - x)^3.
    check(
        "Beta(2, 1) cdf(0.3)",
        Beta::new(2.0, 1.0)?.cdf(0.3),
        0.09,
        4.0,
    );
    check(
        "Beta(1, 3) sf(0.5)",
        Beta::new(1.0, 3.0)?.sf(0.5),
        0.125,
        4.0,
    );

    // Cauchy (t with one degree of freedom): 1/2 + atan(t) / pi, and the
    // lower tail 1 / (pi |t|) far out.
    let cauchy = StudentT::new(1.0)?;
    check("t(1) cdf(1)", cauchy.cdf(1.0), 0.75, 4.0);
    check(
        "t(1) cdf(-1e100)",
        cauchy.cdf(-1e100),
        1e-100 / core::f64::consts::PI,
        8.0,
    );
    check(
        "t(1) pdf(0)",
        cauchy.pdf(0.0),
        core::f64::consts::FRAC_1_PI,
        8.0,
    );
    // t with two degrees of freedom: 1/2 + t / (2 sqrt(t^2 + 2)).
    let t2 = StudentT::new(2.0)?;
    check(
        "t(2) cdf(3)",
        t2.cdf(3.0),
        0.5 + 3.0 / (2.0 * 11.0_f64.sqrt()),
        8.0,
    );

    // F(2, 2): x / (1 + x).
    let fisher = FisherF::new(2.0, 2.0)?;
    check("F(2, 2) cdf(3)", fisher.cdf(3.0), 0.75, 4.0);
    check("F(2, 2) sf(1e10)", fisher.sf(1e10), 1.0 / (1.0 + 1e10), 4.0);

    // The standard normal at zero and its 97.5th percentile.
    let normal = Normal::standard();
    check(
        "N(0,1) pdf(0)",
        normal.pdf(0.0),
        0.398_942_280_401_432_7,
        2.0,
    );
    check(
        "N(0,1) quantile(0.975)",
        normal.quantile(0.975),
        1.959_963_984_540_054,
        4.0,
    );

    Ok(())
}

fn discrete() -> Result<(), DistributionError> {
    // Binomial(10, 1/2): C(10, k) / 1024 and its partial sums.
    let binomial = Binomial::new(10, 0.5)?;
    check("Bin(10, 1/2) pmf(3)", binomial.pmf(3), 120.0 / 1024.0, 4.0);
    check("Bin(10, 1/2) cdf(3)", binomial.cdf(3), 176.0 / 1024.0, 4.0);
    check("Bin(10, 1/2) sf(7)", binomial.sf(7), 56.0 / 1024.0, 4.0);
    assert_eq!(binomial.quantile(176.0 / 1024.0), Some(3));

    // Poisson(2): e^-2 2^k / k!.
    let poisson = Poisson::new(2.0)?;
    check(
        "Poisson(2) pmf(4)",
        poisson.pmf(4),
        (-2.0_f64).exp() * 16.0 / 24.0,
        4.0,
    );
    check(
        "Poisson(2) cdf(1)",
        poisson.cdf(1),
        3.0 * (-2.0_f64).exp(),
        4.0,
    );
    assert_eq!(poisson.quantile(0.5), Some(2));
    Ok(())
}

fn main() -> Result<(), DistributionError> {
    gamma_family()?;
    beta_family()?;
    discrete()?;
    println!("all closed forms agree");
    Ok(())
}
