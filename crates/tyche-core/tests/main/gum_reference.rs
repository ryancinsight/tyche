//! JCGM 100:2008, synthetic hydrophone calibration and failure boundaries.

use eunomia::{F32, F64, RealField};
use mnemosyne::counting::{AllocationDelta, measure};
use tyche_core::uncertainty::gum::{
    Degrees::{self, Finite, Infinite, Unknown},
    Dependence::{Correlated, Independent, JointSample, Known},
    Evaluation::TypeA,
    GumError, Source, budget, propagate,
};
use tyche_core::{Covariance, PropagationError, SampleVariance};

fn close(x: f64, y: f64, tolerance: f64) {
    assert!((x - y).abs() <= tolerance, "{x:.16e} vs {y:.16e}");
}

fn input<Q>(id: &str, standard: Q, degrees: Degrees) -> Source<'_, Q> {
    Source {
        id,
        standard,
        degrees,
        evaluation: TypeA,
    }
}

fn nu(degrees: Degrees) -> f64 {
    let Finite(v) = degrees else {
        panic!("expected finite degrees")
    };
    v
}

fn rss<T: RealField>() {
    let [three, four] = [3., 4.].map(T::from_f64);
    let sources = [input("a", three, Finite(4.)), input("b", four, Finite(10.))];
    let jacobian = [[T::ONE, -T::ONE], [T::ONE, T::ZERO]];
    let report = propagate(&sources, &jacobian, Independent).expect("independent");
    assert_eq!(
        report.covariance,
        [[25., 9.], [9., 9.]].map(|row| row.map(T::from_f64))
    );
    let [a, b] = report.outputs;
    assert_eq!(a.standard(), T::from_f64(5.));
    close(
        nu(a.degrees().expect("defined")),
        625. / (81. / 4. + 256. / 10.),
        1e-12,
    );
    let c = a.coverage(0.95).expect("coverage");
    close(c.factor, 2.150_240_357_016_26, 2e-10);
    close(c.expanded.to_f64(), 10.751_201_785_081_3, 1e-6);
    close(
        b.coverage(0.95).expect("coverage").factor,
        2.776_445_105_197_794,
        2e-10,
    );
}

#[test]
fn root_sum_of_squares_four_scalars() {
    rss::<f32>();
    rss::<f64>();
    rss::<F32>();
    rss::<F64>();
}

#[test]
fn annex_g_4_1_product_keeps_fractional_degrees() {
    // Relative components in percent. Published values 1.03, 19.0, 2.09, 2.2.
    let s = [
        input("x", 0.25, Finite(9.)),
        input("y", 0.57, Finite(4.)),
        input("z", 0.82, Finite(14.)),
    ];
    let [result] = propagate(&s, &[[1.; 3]], Independent)
        .expect("product")
        .outputs;
    close(result.standard(), 1.03, 0.005);
    let c = result.coverage(0.95).expect("coverage");
    close(nu(c.degrees), 18.998_742_314_267_957, 1e-12);
    close(c.factor, 2.093_033_432_222_585, 2e-10);
    close(c.expanded, 2.154_706_506_12, 3e-10);
    close(c.expanded, 2.2, 0.05);
}

type Row = [f64; 3];

fn impedance([volts, milliamps, phase]: Row) -> Row {
    let z = 1000. * volts / milliamps;
    [z * phase.cos(), z * phase.sin(), z]
}

fn sample(rows: [Row; 5]) -> Covariance<f64, 3> {
    let mut c = Covariance::new();
    for row in rows {
        c.update(&row).expect("observation");
    }
    c
}

fn check_impedance(mean: Row, cov: [Row; 3], expected: Row) {
    for i in 0..3 {
        close(mean[i], [127.732, 219.847, 254.260][i], 0.0005);
        close(cov[i][i].sqrt(), expected[i], 2e-12);
    }
    for (a, b, r) in [(0, 1, -0.588), (0, 2, -0.485), (1, 2, 0.993)] {
        close(cov[a][b] / (cov[a][a] * cov[b][b]).sqrt(), r, 0.0005);
    }
}

#[test]
fn annex_h_2_paired_means_and_transformed_observations() {
    // Table H.2 raw observations, without rounded intermediate statistics.
    let rows = [
        [5.007, 19.663, 1.0456],
        [4.994, 19.639, 1.0438],
        [5.005, 19.640, 1.0468],
        [4.990, 19.685, 1.0428],
        [4.999, 19.678, 1.0433],
    ];
    let data = sample(rows);
    let mean = data.mean().expect("means");
    let [voltage, current, _] = mean;
    let [r, x, z] = impedance(mean);
    let j = [
        [r / voltage, -r / current, -x],
        [x / voltage, -x / current, r],
        [z / voltage, -z / current, 0.],
    ];
    let cov = data.covariance::<SampleVariance>().expect("covariance");
    let sources = core::array::from_fn::<_, 3, _>(|k| {
        input(["V", "I", "phase"][k], (cov[k][k] / 5.).sqrt(), Finite(4.))
    });
    let correlation = core::array::from_fn(|a| {
        core::array::from_fn(|b| data.pearson(a, b).expect("correlation"))
    });
    let model = JointSample {
        correlation: &correlation,
        observations: 5,
    };
    let report = propagate(&sources, &j, model).expect("paired");
    // H.3 prints 0.295 for X. Recomputed H.2.3 rounds to 0.296 (#289).
    check_impedance(
        [r, x, z],
        report.covariance,
        [0.071_071_407_397, 0.295_581_677_359, 0.236_336_130_082],
    );
    for (k, output) in report.outputs.iter().enumerate() {
        assert_eq!(output.degrees(), Ok(Finite(4.)));
        close(
            output.coverage(0.95).expect("paired").factor,
            2.776_445_105_197_794,
            2e-10,
        );
        close(
            budget(&sources, &j[k], model)
                .expect("budget")
                .variance()
                .total(),
            report.covariance[k][k],
            0.,
        );
    }
    // H.4 actually transforms each observation, then averages. X rounds to 0.295.
    let transformed = sample(rows.map(impedance));
    let means = transformed.mean().expect("means");
    let covariance = transformed
        .covariance::<SampleVariance>()
        .expect("covariance");
    let derived = core::array::from_fn::<_, 3, _>(|k| {
        input(
            ["R", "X", "Z"][k],
            (covariance[k][k] / 5.).sqrt(),
            Finite(4.),
        )
    });
    let paired = core::array::from_fn(|a| {
        core::array::from_fn(|b| transformed.pearson(a, b).expect("correlation"))
    });
    let identity = [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];
    let direct = propagate(
        &derived,
        &identity,
        JointSample {
            observations: 5,
            correlation: &paired,
        },
    )
    .expect("direct means");
    check_impedance(
        means,
        direct.covariance,
        [0.071_273_543_179, 0.295_489_085_61, 0.236_247_501_704],
    );
}

#[test]
fn signed_budget_and_covariance_do_not_establish_independence() {
    let sources = [
        input("signal", 2., Finite(4.)),
        input("reference", 2., Finite(4.)),
    ];
    let row = [1., -1.];
    for (rho, expected) in [(1., 0.), (0., 8.), (-1., 16.)] {
        let r = [[1., rho], [rho, 1.]];
        let report = propagate(&sources, &[row], Correlated(&r)).expect("PSD");
        close(report.covariance[0][0], expected, 0.);
        let reason = if expected == 0. {
            GumError::ZeroVariance
        } else {
            GumError::UnmodelledDependence
        };
        assert_eq!(report.outputs[0].coverage(0.95), Err(reason));
    }
    let r = [[1., 0.75], [0.75, 1.]];
    let b = budget(&sources, &[1., -2.], Correlated(&r)).expect("budget");
    close(b.variance().term(0, 1), -6., 0.);
    let mut named = b.shares().map(|(s, v)| (s.id, v));
    assert_eq!(named.next(), Some(("signal", -2.)));
    assert_eq!(named.next(), Some(("reference", 10.)));
    assert_eq!(
        propagate(&sources, &[row], Known(&r)),
        Err(GumError::InconsistentModel)
    );
    let known = sources.map(|s| Source {
        degrees: Infinite,
        ..s
    });
    let c = propagate(&known, &[row], Known(&r)).expect("known").outputs[0]
        .coverage(0.95)
        .expect("normal");
    close(c.factor, 1.959_963_984_540_054, 1e-12);
}

#[test]
fn invalid_models_and_inactive_unknowns() {
    let a = input("a", 1., Finite(1.));
    let b = input("b", 1., Unknown);
    let check = |s| propagate(&[a, s], &[[1., 0.]], Independent);
    for v in [-1., 0., f64::INFINITY, f64::NAN, f64::from_bits(1)] {
        assert_eq!(
            check(Source {
                degrees: Finite(v),
                ..b
            }),
            Err(GumError::Degrees(1))
        );
    }
    for v in [-1., f64::INFINITY, f64::NAN] {
        assert_eq!(
            check(Source { standard: v, ..b }),
            Err(GumError::Standard(1))
        );
    }
    assert_eq!(check(a), Err(GumError::Identifier(1)));
    assert_eq!(check(Source { id: " ", ..b }), Err(GumError::Identifier(1)));
    let [ok, missing, zero] = propagate(&[a, b], &[[1., 0.], [1., 1.], [0., 0.]], Independent)
        .expect("model")
        .outputs;
    assert_eq!(ok.degrees(), Ok(Finite(1.)));
    assert_eq!(missing.coverage(0.95), Err(GumError::UnknownDegrees(1)));
    assert_eq!(zero.coverage(0.95), Err(GumError::ZeroVariance));
    for p in [-0.5, 0., 1., 1.01, f64::NAN, f64::INFINITY] {
        assert_eq!(ok.coverage(p), Err(GumError::Probability));
    }
    let tail = ok.coverage(1.0_f64.next_down()).expect("finite upper tail");
    assert!(tail.factor > 1e15);
    assert_eq!(tail.interval(f64::MAX), Err(GumError::Range));
    assert_eq!(ok.coverage(f64::from_bits(1)), Err(GumError::Range));
}

#[test]
fn rejects_bad_correlation_or_joint_metadata() {
    let s = [input("a", 1., Finite(1.)), input("b", 1., Finite(1.))];
    let test = |model| propagate(&s, &[[1., 1.]], model);
    assert_eq!(
        test(Correlated(&[[1., 1.1], [1.1, 1.]])),
        Err(GumError::Correlation(0, 1))
    );
    assert_eq!(
        test(Correlated(&[[0., 0.], [0., 1.]])),
        Err(GumError::Correlation(0, 0))
    );
    assert!(matches!(
        test(Correlated(&[[1., 0.], [0.1, 1.]])),
        Err(GumError::Propagation(PropagationError::Asymmetric { .. }))
    ));
    for observations in [0, 1, 2, 3] {
        assert_eq!(
            test(JointSample {
                observations,
                correlation: &[[1., 0.], [0., 1.]]
            }),
            Err(GumError::InconsistentModel)
        );
    }
    let triple = [s[0], s[1], input("c", 1., Finite(1.))];
    let bad = [[1., 0.9, 0.9], [0.9, 1., -0.9], [0.9, -0.9, 1.]];
    assert!(matches!(
        propagate(&triple, &[[1.; 3]], Correlated(&bad)),
        Err(GumError::Propagation(
            PropagationError::NotPositiveSemidefinite { .. }
        ))
    ));
}

#[test]
fn scale_invariance_and_range_errors() {
    for scale in [1e-140, 1., 1e140] {
        let s = [
            input("x", scale, Finite(4.)),
            input("y", 2. * scale, Infinite),
        ];
        let result = propagate(&s, &[[1., -1.]], Independent).expect("rescaled");
        close(
            nu(result.outputs[0].degrees().expect("finite")),
            100.,
            2e-12,
        );
    }
    assert_eq!(
        propagate(&[input("tiny", 1e-200, Infinite)], &[[1.]], Independent),
        Err(GumError::Range)
    );
    assert_eq!(
        propagate(&[input("tiny", 1e-200, Infinite)], &[[1e-200]], Independent),
        Err(GumError::Range)
    );
}

#[test]
fn no_allocations_for_reporting_budget_and_interval() {
    let s = [input("x", 3., Finite(4.)), input("y", 4., Finite(10.))];
    let row = [1., -1.];
    let r = [[1., 0.5], [0.5, 1.]];
    let (result, delta) = measure(|| {
        let report = propagate(&s, &[row], Independent)?;
        let interval = report.outputs[0].coverage(0.95)?.interval(100.)?;
        let correlated = propagate(&s, &[row], Correlated(&r))?;
        let b = budget(&s, &row, Correlated(&r))?;
        Ok::<_, GumError>((interval, correlated, b))
    });
    let (interval, report, b) = result.expect("measurement");
    assert!(interval.upper > 110.);
    close(report.covariance[0][0], b.variance().total(), 0.);
    assert_eq!(delta, AllocationDelta::default());
}

#[cfg(feature = "aequitas")]
#[test]
fn hydrophone_pressure_and_sensitivity_sign() {
    use aequitas::systems::si::quantities::{
        ElectricPotential, ElectricPotentialPerPressure, Pressure, PressurePerElectricPotential,
    };
    use tyche_core::uncertainty::gum::{
        Evaluation::TypeB,
        si::{self, Effect},
    };
    // Synthetic p = V/M. 100 mV, 100 nV/Pa, 1% repeatability,
    // 2% certificate standard uncertainty. dp/dM = -p/M.
    let voltage = ElectricPotential::from_base(0.1);
    let sensitivity = ElectricPotentialPerPressure::from_base(1e-7);
    let p: Pressure = voltage / sensitivity;
    let gain = PressurePerElectricPotential::from_base(1e7);
    let effects = [
        Effect::new(
            input(
                "repeatability",
                ElectricPotential::from_base(0.001),
                Finite(9.),
            ),
            gain,
        ),
        Effect::new(
            Source {
                evaluation: TypeB,
                ..input(
                    "calibration",
                    ElectricPotentialPerPressure::from_base(2e-9),
                    Finite(24.),
                )
            },
            -p / sensitivity,
        ),
    ];
    let combined = si::combine(&effects, Independent).expect("independent");
    let sigma: Pressure = combined.standard();
    close(sigma.into_base(), 22_360.679_774_998, 1e-8);
    let c = si::coverage(combined, 0.95).expect("coverage");
    let mut factors: [tyche_core::uncertainty::gum::FactorCache; 2] = Default::default();
    for probability in [0.95, 0.99, 0.95] {
        assert_eq!(
            si::coverage_cached_in(combined, probability, &mut factors),
            si::coverage(combined, probability)
        );
    }
    close(nu(c.degrees), 225. / 7., 1e-12);
    close(c.factor, 2.036_578_352_305_747, 2e-10);
    let interval = si::interval(c, p).expect("interval");
    close(interval.lower.into_base(), 954_460.723_627_398, 1e-5);
    close(interval.upper.into_base(), 1_045_539.276_372_602, 1e-5);
    for (rho, units) in [(0.5, 3_f64), (-0.5, 7_f64)] {
        let r = [[1., rho], [rho, 1.]];
        let combined = si::combine(&effects, Correlated(&r)).expect("correlated");
        close(
            combined.standard().into_base(),
            10_000. * units.sqrt(),
            1e-8,
        );
        assert!(matches!(
            si::coverage(combined, 0.95),
            Err(GumError::UnmodelledDependence)
        ));
    }
}

#[test]
fn prepared_reuses_validation_but_recomputes_each_projection() {
    use tyche_core::uncertainty::gum::Prepared;
    let sources = [
        input("voltage", 2., Finite(4.)),
        input("gain", 3., Finite(4.)),
    ];
    let identity = [[1., 0.], [0., 1.]];
    let paired = [[1., -0.5], [-0.5, 1.]];
    for (model, reference) in [
        (Independent, &identity),
        (
            JointSample {
                correlation: &paired,
                observations: 5,
            },
            &paired,
        ),
    ] {
        let prepared = Prepared::new(&sources, model).expect("valid model");
        for row in [[1., -2.], [0., 0.], [-2., 3.], [0.25, 0.125]] {
            let weighted = [2. * row[0], 3. * row[1]];
            let dense = tyche_core::variance_budget(&weighted, reference).expect("oracle");
            let full = prepared.budget(&row).expect("terms");
            assert_eq!(full.variance(), &dense);
            for (actual, &expected) in prepared
                .shares(&row)
                .expect("shares")
                .iter()
                .zip(dense.shares())
            {
                close(*actual, expected, 0.);
            }
            let report = prepared.propagate(&[row]).expect("prepared");
            assert_eq!(report, propagate(&sources, &[row], model).expect("fresh"));
            close(report.covariance[0][0], dense.total(), 0.);
        }
        assert!(prepared.propagate(&[[f64::NAN, 0.]]).is_err());
        assert!(prepared.shares(&[f64::INFINITY, 0.]).is_err());
    }
}

#[test]
fn factor_cache_rekeys_and_never_reuses_a_width() {
    use tyche_core::uncertainty::gum::FactorCache;
    let s = [
        input("repeat", 2., Finite(4.)),
        input("gain", 3., Finite(8.)),
        input("known", 1., Infinite),
    ];
    let report = propagate(
        &s,
        &[
            [1., 0., 0.],
            [2., 0., 0.],
            [0., 1., 0.],
            [0., 0., 1.],
            [0., 0., 0.],
        ],
        Independent,
    )
    .expect("model");
    let mut cache = FactorCache::default();
    let (widths, delta) = measure(|| {
        let mut widths = [0.; 5];
        for (index, probability) in [
            (0, 0.95),
            (1, 0.95),
            (2, 0.95),
            (2, 0.99),
            (3, 0.99),
            (0, 0.95),
        ] {
            let output = report.outputs[index];
            let cached = output
                .coverage_cached(probability, &mut cache)
                .expect("factor");
            assert_eq!(cached, output.coverage(probability).expect("uncached"));
            widths[index] = cached.expanded;
        }
        assert_eq!(
            report.outputs[0].coverage_cached(1., &mut cache),
            Err(GumError::Probability)
        );
        assert_eq!(
            report.outputs[4].coverage_cached(0.95, &mut cache),
            Err(GumError::ZeroVariance)
        );
        widths
    });
    close(widths[1], 2. * widths[0], 0.);
    assert_eq!(delta, AllocationDelta::default());
}

#[test]
fn prepared_storage_is_bounded_and_shares_do_not_allocate() {
    use core::mem::size_of;
    use tyche_core::uncertainty::gum::{FactorCache, Prepared};
    assert_eq!(
        size_of::<Prepared<'_, '_, f64, 3>>(),
        size_of::<Prepared<'_, '_, f64, 128>>()
    );
    assert!(size_of::<FactorCache>() <= 40);
    let sources = [input("one", 1., Finite(4.)), input("two", 1., Finite(4.))];
    let r = [[1., 0.75], [0.75, 1.]];
    let (shares, delta) = measure(|| {
        let model = Prepared::new(
            &sources,
            JointSample {
                correlation: &r,
                observations: 5,
            },
        )
        .expect("model");
        let mut cache = FactorCache::default();
        for weight in [1., 2., 3.] {
            let [combined] = model
                .propagate(&[[weight, -1.]])
                .expect("projection")
                .outputs;
            std::hint::black_box(
                combined
                    .coverage_cached(0.95, &mut cache)
                    .expect("coverage"),
            );
        }
        model.shares(&[1., -2.]).expect("signed")
    });
    close(shares[0], -0.5, 0.);
    close(shares[1], 2.5, 0.);
    assert_eq!(delta, AllocationDelta::default());
}

#[test]
fn sparse_signed_budget_mirrors_pairs_and_skips_inactive_inputs() {
    let r = [[1., 0.25, 0.], [0.25, 1., 0.], [0., 0., 1.]];
    let s = [
        input("a", 1., Infinite),
        input("b", 2., Infinite),
        input("c", 3., Infinite),
    ];
    let b = budget(&s, &[4., -1., -0.], Known(&r)).expect("valid model");
    let v = b.variance();
    assert_eq!(v.terms(), &[[16., -2., 0.], [-2., 4., 0.], [0.; 3]]);
    assert_eq!(
        v.shares().map(f64::to_bits),
        [14., 2., 0.].map(f64::to_bits)
    );
    close(v.total(), 16., 0.);
    // Overflow in a product of gradients is harmless for a zero cross term.
    let big = 2.0_f64.powi(600);
    let small = 2.0_f64.powi(-600);
    let v = tyche_core::variance_budget(&[big, big], &[[small, 0.], [0., small]])
        .expect("finite terms");
    assert_eq!(v.terms(), &[[big, 0.], [0., big]]);
}

#[test]
fn streaming_marginals_are_independent_of_batch_size_and_row_errors() {
    use tyche_core::uncertainty::gum::Prepared;
    let s = [input("a", 1., Finite(4.)), input("b", 2., Finite(4.))];
    let r = [[1., -1.], [-1., 1.]];
    let rows = [[2., 1.], [1., -1.], [1., 0.]];
    for model in [
        Independent,
        Correlated(&r),
        JointSample {
            correlation: &r,
            observations: 5,
        },
    ] {
        let p = Prepared::new(&s, model).expect("valid model");
        let full = p.propagate(&rows).expect("batch");
        let ((), delta) = measure(|| {
            assert_eq!(p.marginals(&[]).len(), 0);
            let incoming = [rows[0], [f64::NAN, 1.], rows[1], rows[2]];
            let mut it = p.marginals(&incoming);
            assert_eq!(it.len(), 4);
            assert_eq!(it.next(), Some(Ok(full.outputs[0])));
            assert_eq!(
                it.next(),
                Some(Err(GumError::Propagation(PropagationError::NonFinite)))
            );
            assert_eq!(it.next(), Some(Ok(full.outputs[1])));
            assert_eq!(it.next(), Some(Ok(full.outputs[2])));
            assert_eq!(it.next(), None);
        });
        assert_eq!(delta, AllocationDelta::default());
    }
}

#[test]
fn bounded_factor_storage_tracks_degrees_and_rescales_on_hits() {
    use tyche_core::uncertainty::gum::FactorCache;
    assert_eq!(core::mem::size_of::<FactorCache>(), 24);
    let s = [input("a", 1., Finite(4.)), input("b", 1., Infinite)];
    let outputs = propagate(&s, &[[1., 0.], [2., 0.], [0., 1.], [0., 0.]], Independent)
        .expect("valid")
        .outputs;
    let mut bank: [FactorCache; 2] = Default::default();
    let ((), delta) = measure(|| {
        for (i, p) in [
            (0, 0.95),
            (0, 0.99),
            (1, 0.95),
            (2, 0.95),
            (0, 0.95),
            (2, 0.95),
            (0, 0.90),
            (1, 0.99),
        ] {
            let x = outputs[i];
            assert_eq!(x.coverage_cached_in(p, &mut bank), x.coverage(p));
            assert_eq!(x.coverage_cached_in(p, &mut []), x.coverage(p));
        }
        assert_eq!(
            outputs[0].coverage_cached_in(f64::NAN, &mut bank),
            Err(GumError::Probability)
        );
        assert_eq!(
            outputs[3].coverage_cached_in(0.95, &mut bank),
            Err(GumError::ZeroVariance)
        );
    });
    assert_eq!(delta, AllocationDelta::default());
}
