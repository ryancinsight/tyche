//! Representation and allocation invariants.
//!
//! Allocation windows count allocations made by the calling thread only,
//! through the stack's shared `mnemosyne::counting` instrument.

use super::correlation_range::gamma;
use core::mem::size_of;
use core::num::NonZeroU32;
use eunomia::{F32, F64, RealField};
use mnemosyne::counting::{AllocationDelta, measure};
use std::borrow::Cow;

use tyche_core::{
    Categorical, CategoryCount, CheckedMoments, CorrelationScreening, Counter, Design,
    DigitalShift, DiscreteImportance, DiscreteWeights, LatinHypercube, PopulationVariance,
    RuntimeSobol, Seed, Sobol, SobolDimensions, SobolRange, SplitMix64, StandardNormal,
    Unscrambled, UserDomain, WeightedCategorical,
};

#[test]
fn static_policies_and_counter_samplers_are_zero_sized() {
    type TestDomain = UserDomain<{ u64::from_le_bytes(*b"alloctst") }>;

    assert_eq!(size_of::<SplitMix64>(), 0);
    assert_eq!(size_of::<TestDomain>(), 0);
    assert_eq!(size_of::<Counter<TestDomain, SplitMix64>>(), 0);
    assert_eq!(size_of::<StandardNormal<f64, SplitMix64>>(), 0);
    assert_eq!(
        size_of::<Categorical<SplitMix64>>(),
        size_of::<CategoryCount>()
    );
    assert_eq!(
        size_of::<WeightedCategorical<'static, f64, SplitMix64>>(),
        size_of::<DiscreteWeights<'static, f64>>()
    );
    assert_eq!(
        size_of::<DiscreteImportance<'static, f64, SplitMix64>>(),
        2 * size_of::<DiscreteWeights<'static, f64>>()
    );
    assert_eq!(size_of::<PopulationVariance>(), 0);
    assert_eq!(size_of::<Unscrambled>(), 0);
    assert_eq!(size_of::<DigitalShift<SplitMix64>>(), size_of::<Seed>());
    assert_eq!(size_of::<Sobol<3, Unscrambled>>(), size_of::<SobolRange>());
    assert_eq!(
        size_of::<RuntimeSobol<Unscrambled>>(),
        size_of::<SobolRange>() + size_of::<SobolDimensions>()
    );
}

#[test]
fn repeated_sampling_and_statistics_allocate_nothing() {
    type TestDomain = UserDomain<{ u64::from_le_bytes(*b"alloctst") }>;

    let design = LatinHypercube::<4, SplitMix64>::new(
        Seed::new(21),
        NonZeroU32::new(128).expect("constant is positive"),
    );
    let mut point = [0.0; 4];
    let sobol_range = SobolRange::new(0, NonZeroU32::new(128).expect("constant is positive"))
        .expect("range is representable");
    let sobol = Sobol::<3, Unscrambled>::new(sobol_range, Unscrambled)
        .expect("three dimensions are supported");
    let runtime_sobol = RuntimeSobol::new(
        SobolDimensions::new(3).expect("three dimensions are supported"),
        sobol_range,
        DigitalShift::<SplitMix64>::new(Seed::new(21)),
    );
    let mut sobol_point = [0.0; 3];
    let mut sobol_rows = [0.0; 128 * 3];
    let mut moments = CheckedMoments::new();
    let categorical =
        Categorical::<SplitMix64>::new(CategoryCount::new(4).expect("positive category count"));
    let weighted_masses = [1.0_f64, 2.0, 3.0, 4.0];
    let weighted = WeightedCategorical::<f64, SplitMix64>::new(Cow::Borrowed(&weighted_masses[..]))
        .expect("valid masses");
    let target_masses = [4.0_f64, 3.0, 2.0, 1.0];
    let importance = DiscreteImportance::<f64, SplitMix64>::new(
        Cow::Borrowed(&target_masses[..]),
        Cow::Borrowed(&weighted_masses[..]),
    )
    .expect("compatible target and proposal");

    let ((), allocations) = measure(|| {
        for index in 0..design.sample_count() {
            design
                .sample_unit_into(index, &mut point)
                .expect("valid index");
            let index = u64::try_from(index).expect("bounded count");
            point[1] = Counter::<TestDomain, SplitMix64>::unit(Seed::new(21), index, 0);
            point[2] = StandardNormal::<f64, SplitMix64>::at(Seed::new(21), index, 0);
            sobol
                .sample_unit_into(
                    usize::try_from(index).expect("bounded index"),
                    &mut sobol_point,
                )
                .expect("valid index");
            runtime_sobol
                .sample_unit_slice_into(
                    usize::try_from(index).expect("bounded index"),
                    &mut sobol_point,
                )
                .expect("valid index and output length");
            let categorical_index = categorical.at(Seed::new(21), index);
            let weighted_index = weighted.at(Seed::new(21), index);
            let importance_sample = importance.at(Seed::new(21), index);
            point[3] = f64::from(
                u32::try_from(categorical_index.get() + weighted_index.get())
                    .expect("bounded category sum"),
            ) + importance_sample.likelihood_ratio();
            moments.update(point[0]).expect("finite");
        }
        runtime_sobol
            .sample_unit_rows_into(&mut sobol_rows)
            .expect("row-major output has the exact required length");
    });

    assert_eq!(moments.count(), 128);
    assert_eq!(allocations, AllocationDelta::default());
}

/// Observations `(x0, x1)` of two parameters. With responses `y0 = x0 + 2*x1`
/// and `y1 = 3*x0 - x1` every Welford update below is exact: each mean update
/// divides a difference by the count and the quotient is a dyadic integer
/// (the third observation of every column equals the running mean, so the
/// division by three has a zero numerator), and every centered product is a
/// small integer. The only rounding left is the final quotient.
const DESIGN_OBSERVATIONS: [(f64, f64); 4] = [(-1.0, 1.0), (-1.0, -1.0), (-1.0, 0.0), (3.0, 0.0)];

/// Exact squared correlations `C^2/(A*B)` of the design, output-major with the
/// constant third parameter last, as `(C^2, A*B)` integer pairs. Centered
/// sums: `A = (12, 2)`, `B = (20, 110)`, `C = (12, 4; 36, -2)`, hence
/// `144/240`, `16/40`, `1296/1320`, `4/220`; the constant column has zero
/// variance and reports zero by the zero-variance policy.
const DESIGN_INDICES: [(f64, f64); 6] = [
    (144.0, 240.0),
    (16.0, 40.0),
    (0.0, 1.0),
    (1296.0, 1320.0),
    (4.0, 220.0),
    (0.0, 1.0),
];

/// Exponent triples that keep the scaled moments in the ordinary range.
const SCALE_EXPONENTS_F32: [i32; 3] = [-40, 0, 40];
const SCALE_EXPONENTS_F64: [i32; 3] = [-300, 0, 300];

/// Run the full screening lifecycle at each power-of-two scale and return the
/// reports, so the measured window computes values instead of discarding them.
fn scaled_design_reports<T: RealField>(exponents: [i32; 3]) -> [[[T; 3]; 2]; 3] {
    exponents.map(|exponent| {
        let scale = T::ONE.scale_binary(exponent);
        let mut screening = CorrelationScreening::<T, 3, 2>::new();
        for (x0, x1) in DESIGN_OBSERVATIONS {
            let (x0, x1) = (T::from_f64(x0), T::from_f64(x1));
            screening
                .update_outputs(
                    &[x0 * scale, x1 * scale, T::ONE],
                    &[
                        (x0 + T::from_f64(2.0) * x1) * scale,
                        (T::from_f64(3.0) * x0 - x1) * scale,
                    ],
                )
                .expect("finite representable observation");
        }
        *screening
            .report()
            .expect("four observations")
            .squared_correlations_by_output()
    })
}

/// Relative bound between a reported index and the nearest `T` to its exact
/// value `v`. With exact moments the report is `v(1 + theta)` where the
/// finalization rounds three times (`C*C`, `A*B`, the quotient; the
/// normalized path rounds the same three operations), so
/// `|theta| <= gamma_3 = 3u/(1 - 3u)` with `u = EPSILON/2`. The reference
/// `from_f64(C^2)/from_f64(A*B)` is one further rounded quotient of exact
/// integers, `v(1 + theta0)` with `|theta0| <= u`, so the ratio of the two
/// differs from one by at most `(gamma_3 + u)/(1 - u)`.
fn assert_design_reports<T: RealField>(reports: &[[[T; 3]; 2]; 3]) {
    let unit = T::EPSILON / T::from_f64(2.0);
    for report in reports {
        for (actual, (numerator, denominator)) in report.iter().flatten().zip(DESIGN_INDICES) {
            let expected = T::from_f64(numerator) / T::from_f64(denominator);
            assert!(
                (*actual - expected).abs() <= expected * ((gamma::<T>(3) + unit) / (T::ONE - unit)),
                "{actual:?} != {expected:?}"
            );
        }
    }
}

#[test]
fn construction_updates_and_report_allocate_nothing() {
    let (reports, allocations) = measure(|| {
        (
            scaled_design_reports::<f32>(SCALE_EXPONENTS_F32),
            scaled_design_reports::<F32>(SCALE_EXPONENTS_F32),
            scaled_design_reports::<f64>(SCALE_EXPONENTS_F64),
            scaled_design_reports::<F64>(SCALE_EXPONENTS_F64),
        )
    });
    assert_eq!(allocations, AllocationDelta::default());
    assert_design_reports(&reports.0);
    assert_design_reports(&reports.1);
    assert_design_reports(&reports.2);
    assert_design_reports(&reports.3);
}
