//! Representation and allocation invariants.
//!
//! Allocation windows count allocations made by the calling thread only,
//! through the stack's shared `mnemosyne::counting` instrument.

use core::mem::size_of;
use core::num::NonZeroU32;
use eunomia::{F32, F64, RealField};
use mnemosyne::counting::{AllocationDelta, measure};
use std::borrow::Cow;

use tyche_core::{
    Categorical, CategoryCount, CorrelationScreening, Counter, Design, DigitalShift,
    DiscreteImportance, DiscreteWeights, LatinHypercube, Moments, PopulationVariance, RuntimeSobol,
    Seed, Sobol, SobolDimensions, SobolRange, SplitMix64, StandardNormal, Unscrambled, UserDomain,
    WeightedCategorical,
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
    let mut moments = Moments::new();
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
            moments.update(point[0]);
        }
        runtime_sobol
            .sample_unit_rows_into(&mut sobol_rows)
            .expect("row-major output has the exact required length");
    });

    assert_eq!(moments.count(), 128);
    assert_eq!(allocations, AllocationDelta::default());
}

/// Squared correlations of the sign-column design below, output-major: the
/// responses `x0 + 2*x1` and `3*x0 - x1` over orthogonal balanced columns of
/// equal variance give `(1/5, 4/5, 0)` and `(9/10, 1/10, 0)`.
const DESIGN_INDICES: [f64; 6] = [0.2, 0.8, 0.0, 0.9, 0.1, 0.0];

/// Rounding budget of four Welford updates and the final quotient, in units
/// of native epsilon: a bounded number of roundings on well-conditioned
/// laws stays within 32 epsilons at every power-of-two scale.
const DESIGN_ROUNDING_EPSILONS: f64 = 32.0;

/// Exponent triples that keep the scaled moments in the ordinary range.
const SCALE_EXPONENTS_F32: [i32; 3] = [-40, 0, 40];
const SCALE_EXPONENTS_F64: [i32; 3] = [-300, 0, 300];

/// Run the full screening lifecycle at each power-of-two scale and return the
/// reports, so the measured window computes values instead of discarding them.
fn scaled_design_reports<T: RealField>(exponents: [i32; 3]) -> [[[T; 3]; 2]; 3] {
    exponents.map(|exponent| {
        let scale = T::ONE.scale_binary(exponent);
        let mut screening = CorrelationScreening::<T, 3, 2>::new();
        for (x0, x1) in [(-1.0, -1.0), (-1.0, 1.0), (1.0, -1.0), (1.0, 1.0)] {
            let (x0, x1) = (T::from_f64(x0), T::from_f64(x1));
            screening.update_outputs(
                &[x0 * scale, x1 * scale, T::ONE],
                &[
                    (x0 + T::from_f64(2.0) * x1) * scale,
                    (T::from_f64(3.0) * x0 - x1) * scale,
                ],
            );
        }
        *screening
            .report()
            .expect("four observations")
            .squared_correlations_by_output()
    })
}

fn assert_design_reports<T: RealField>(reports: &[[[T; 3]; 2]; 3]) {
    let bound = T::from_f64(DESIGN_ROUNDING_EPSILONS) * T::EPSILON;
    for report in reports {
        for (actual, expected) in report.iter().flatten().zip(DESIGN_INDICES) {
            assert!(
                (*actual - T::from_f64(expected)).abs() <= bound,
                "{actual:?} != {expected}"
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
