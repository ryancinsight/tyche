use super::*;

fn fit_one_observation<T: RealField>(
    resample_size: usize,
) -> (Option<BaggingError<LineError>>, usize) {
    let model = OriginLine::default();
    let design = Bootstrap::<SplitMix64>::new(1, resample_size).expect("positive sizes");
    let outcome = Bagging::new(design, NonZeroU32::MIN)
        .fit::<_, T>(&model, SEED, &[(T::ONE, T::ONE)])
        .err();
    (outcome, model.fits.get())
}

fn unallocatable_resamples_report_their_size<T: RealField>() {
    assert_eq!(
        fit_one_observation::<T>(1),
        (None, 1),
        "a resample that fits is fitted"
    );
    // `usize::MAX` overflows the capacity computation. The second size is the
    // largest element count whose byte length is at most `isize::MAX`: the
    // capacity check admits it and the allocator refuses it because no host
    // address space holds 2^63 bytes.
    let largest_layout = isize::MAX.cast_unsigned() / size_of::<usize>();
    for resample_size in [usize::MAX, largest_layout] {
        assert_eq!(
            fit_one_observation::<T>(resample_size),
            (Some(BaggingError::ResampleAllocation { resample_size }), 0),
            "no member fits when the resample cannot be allocated"
        );
    }
}

#[test]
fn fit_rejects_an_unallocatable_resample_with_a_typed_error() {
    unallocatable_resamples_report_their_size::<f32>();
    unallocatable_resamples_report_their_size::<f64>();
    unallocatable_resamples_report_their_size::<F32>();
    unallocatable_resamples_report_their_size::<F64>();
}

/// Trained state of `2^17` bytes. `u32::MAX` of them need `2^49` bytes, 512
/// TiB: below `isize::MAX`, so the capacity check admits the request, and
/// above the user address space of 64-bit x86-64 (128 TiB) and aarch64 (256
/// TiB), so the allocator refuses it. A state is returned by value, so the
/// size is bounded by the test thread's stack, which rules out a size whose
/// product overflows `Layout`.
struct Oversized([u8; 1 << 17]);

/// Counts fits; never produces a state, as none could be stored.
#[derive(Default)]
struct RefusedFit {
    fits: Cell<usize>,
}

impl<T: RealField> TrainableModel<T> for RefusedFit {
    type Observation = ();
    type Input = ();
    type Fitted = Oversized;
    type Error = LineError;

    fn fit(&self, _: &[()], _: &[usize]) -> Result<Oversized, LineError> {
        self.fits.set(self.fits.get() + 1);
        Err(LineError::DegenerateDesign)
    }

    fn predict(&self, fitted: &Oversized, (): &()) -> Result<T, LineError> {
        Ok(T::from_integer(i64::from(fitted.0[0])))
    }
}

fn unallocatable_member_storage_reports_the_member_count<T: RealField>() {
    let model = RefusedFit::default();
    let design = Bootstrap::<SplitMix64>::new(1, 1).expect("positive sizes");
    let members = NonZeroU32::MAX;
    let outcome = Bagging::new(design, members)
        .fit::<_, T>(&model, SEED, &[()])
        .err();
    assert_eq!(
        outcome,
        Some(BaggingError::MemberAllocation {
            members: members.get()
        })
    );
    assert_eq!(model.fits.get(), 0, "no member fits without storage");
}

#[test]
fn fit_rejects_unallocatable_member_storage_with_a_typed_error() {
    unallocatable_member_storage_reports_the_member_count::<f32>();
    unallocatable_member_storage_reports_the_member_count::<f64>();
    unallocatable_member_storage_reports_the_member_count::<F32>();
    unallocatable_member_storage_reports_the_member_count::<F64>();
}

fn over_length_observations_report_the_population_length<T: RealField>() {
    let model = OriginLine::default();
    let design =
        Bootstrap::<SplitMix64>::new(ORDINATES.len(), ORDINATES.len()).expect("positive sizes");
    let mut data = observations::<T>();
    data.push((T::ONE, T::ONE));
    let outcome = Bagging::new(design, NonZeroU32::MIN)
        .fit::<_, T>(&model, SEED, &data)
        .err();
    assert_eq!(
        outcome,
        Some(BaggingError::PopulationLength {
            expected: ORDINATES.len(),
            actual: ORDINATES.len() + 1
        })
    );
    assert_eq!(model.fits.get(), 0, "no member fits a mismatched set");
}

#[test]
fn over_length_observations_report_population_length() {
    over_length_observations_report_the_population_length::<f32>();
    over_length_observations_report_the_population_length::<f64>();
    over_length_observations_report_the_population_length::<F32>();
    over_length_observations_report_the_population_length::<F64>();
}

#[test]
fn bagging_failures_display_their_context() {
    let failures = [
        (
            BaggingError::<LineError>::PopulationLength {
                expected: 9,
                actual: 10,
            },
            "bagging received 10 observations for a population of 9",
        ),
        (
            BaggingError::ResampleAllocation { resample_size: 5 },
            "bagging cannot allocate a resample of 5 indices",
        ),
        (
            BaggingError::MemberAllocation { members: 6 },
            "bagging cannot allocate storage for 6 trained states",
        ),
        (
            BaggingError::Model(LineError::DegenerateDesign),
            "bagging member fit failed",
        ),
    ];
    for (failure, text) in failures {
        assert_eq!(failure.to_string(), text);
    }
}

#[test]
fn model_failure_exposes_its_source() {
    let failure = BaggingError::Model(LineError::DegenerateDesign);
    let source = failure.source().expect("a member failure is the source");
    assert_eq!(
        source.downcast_ref::<LineError>(),
        Some(&LineError::DegenerateDesign)
    );
    let own_failures = [
        BaggingError::<LineError>::PopulationLength {
            expected: 9,
            actual: 10,
        },
        BaggingError::ResampleAllocation { resample_size: 1 },
        BaggingError::MemberAllocation { members: 1 },
    ];
    for failure in own_failures {
        assert_eq!(
            failure.source().map(ToString::to_string),
            None,
            "{failure} has no source"
        );
    }
}
