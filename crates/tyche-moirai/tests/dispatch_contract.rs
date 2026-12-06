//! Moirai adapter contracts.

use core::num::NonZeroU32;
use moirai_core::executor::ExecutorConfig;
use moirai_executor::HybridExecutor;
use tyche_core::{
    Design, LatinHypercube, Parameter, ParameterSpace, SampleIndexError, Seed, SplitMix64, Study,
};
use tyche_moirai::{DispatchError, MoiraiDispatch};

#[path = "../../tyche-core/tests/fixtures/mod.rs"]
mod fixtures;

use fixtures::{BorrowingModel, CopyResponse};

struct RejectingDesign;

impl Design<2> for RejectingDesign {
    fn sample_count(&self) -> usize {
        3
    }

    fn sample_unit_into(
        &self,
        index: usize,
        output: &mut [f64; 2],
    ) -> Result<(), SampleIndexError> {
        if index == 1 || index >= self.sample_count() {
            return Err(SampleIndexError::new(index, self.sample_count()));
        }
        *output = [0.25, 0.75];
        Ok(())
    }
}

#[test]
fn dispatch_preserves_logical_indices() {
    let space = ParameterSpace::new([
        Parameter::borrowed("x", 0.0, 1.0).expect("valid"),
        Parameter::borrowed("y", 10.0, 20.0).expect("valid"),
    ])
    .expect("unique");
    let design = LatinHypercube::<2, SplitMix64>::new(
        Seed::new(44),
        NonZeroU32::new(257).expect("positive"),
    );
    let study = Study::borrowed("parallel", space, design).expect("named");
    let mut executor = HybridExecutor::new(ExecutorConfig {
        worker_threads: 2,
        ..ExecutorConfig::default()
    })
    .expect("executor");
    let mut output: Vec<Option<Result<f64, core::convert::Infallible>>> =
        (0..257).map(|_| None).collect();
    MoiraiDispatch::<7>::new(&executor)
        .evaluate_into(&study, &BorrowingModel::<1>, &CopyResponse, &mut output)
        .expect("dispatch");
    for (index, slot) in output.into_iter().enumerate() {
        let actual = slot.expect("initialized").expect("infallible");
        assert_eq!(
            actual.to_bits(),
            study.sample(index).expect("valid").values()[1].to_bits()
        );
    }
    executor.shutdown().expect("shutdown");
}

#[test]
fn dispatch_surfaces_design_contract_violations() {
    let space = ParameterSpace::new([
        Parameter::borrowed("x", 0.0, 1.0).expect("valid"),
        Parameter::borrowed("y", 10.0, 20.0).expect("valid"),
    ])
    .expect("unique");
    let study = Study::borrowed("invalid-design", space, RejectingDesign).expect("named");
    let mut executor = HybridExecutor::new(ExecutorConfig {
        worker_threads: 2,
        ..ExecutorConfig::default()
    })
    .expect("executor");
    let mut output: Vec<Option<Result<f64, core::convert::Infallible>>> =
        (0..study.sample_count()).map(|_| None).collect();

    let error = MoiraiDispatch::<2>::new(&executor)
        .evaluate_into(&study, &BorrowingModel::<1>, &CopyResponse, &mut output)
        .expect_err("contract violation");
    assert!(matches!(
        error,
        DispatchError::DesignContract {
            index: 1,
            sample_count: 3
        }
    ));

    executor.shutdown().expect("shutdown");
}

#[test]
fn seeded_replay_matches_independent_bits_across_worker_counts() {
    // Independent integer Mix13, affine stride 1, offset 4, eight strata.
    // The dyadic unit interval avoids parameter-conversion rounding.
    let expected = [
        4_603_632_457_832_350_012,
        4_603_935_407_968_540_598,
        4_605_102_667_200_475_048,
        4_606_534_087_373_538_175,
        4_584_850_063_000_145_632,
        4_597_982_417_879_699_448,
        4_599_532_121_839_228_295,
        4_600_764_054_590_006_122,
    ];
    let space = ParameterSpace::new([
        Parameter::borrowed("x", 0.0, 1.0).expect("valid"),
        Parameter::borrowed("y", 0.0, 1.0).expect("valid"),
    ])
    .expect("unique");
    let design = LatinHypercube::<2, SplitMix64>::new(
        Seed::new(0x5459_4348_455F_4C48),
        NonZeroU32::new(8).expect("positive"),
    );
    let study = Study::borrowed("seeded replay", space, design).expect("named");
    assert_eq!(SplitMix64::VERSION.get(), 2);
    for workers in [1, 2, 4] {
        let mut executor = HybridExecutor::new(ExecutorConfig {
            worker_threads: workers,
            ..ExecutorConfig::default()
        })
        .expect("executor");
        let mut output = [None; 8];
        MoiraiDispatch::<3>::new(&executor)
            .evaluate_into(&study, &BorrowingModel::<1>, &CopyResponse, &mut output)
            .expect("dispatch");
        executor.shutdown().expect("shutdown");
        let actual = output.map(|slot| slot.expect("initialized").expect("infallible").to_bits());
        assert_eq!(actual, expected, "workers={workers}");
    }
}
