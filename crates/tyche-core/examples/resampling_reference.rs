//! Exact enumerated bootstrap intervals, moving-block indices and the IID
//! mean standard error, each checked against an independent value.

use core::num::NonZeroU64;
use tyche_core::uncertainty::{BootstrapIntervalError, BootstrapIntervalPolicy};

fn main() -> Result<(), BootstrapIntervalError> {
    let policy = BootstrapIntervalPolicy::new(1, NonZeroU64::new(4).expect("positive"))?;
    let replicate_means = [0.0_f64, 1.0, 1.0, 2.0];
    let percentile = policy.percentile(&replicate_means)?;
    let basic = policy.basic(1.0, &replicate_means)?;
    assert_eq!(percentile.lower().to_bits(), 0.0_f64.to_bits());
    assert_eq!(percentile.upper().to_bits(), 1.0_f64.to_bits());
    assert_eq!(basic.lower().to_bits(), 1.0_f64.to_bits());
    assert_eq!(basic.upper().to_bits(), 2.0_f64.to_bits());
    println!(
        "percentile=[{}, {}], basic=[{}, {}]",
        percentile.lower(),
        percentile.upper(),
        basic.lower(),
        basic.upper()
    );
    let u = f64::EPSILON;
    let rounded = policy.basic(1.0 - 3.0 * u, &[-2.0 - 4.0 * u; 4])?;
    assert_eq!(rounded.lower().to_bits(), (4.0 - 2.0 * u).to_bits());
    assert_eq!(rounded.upper().to_bits(), (4.0 - 2.0 * u).to_bits());
    moving_block_reference();
    iid_mean_error_reference();
    Ok(())
}

fn moving_block_reference() {
    use tyche_core::sampling::MovingBlockBootstrap;
    use tyche_core::{Seed, SplitMix64};

    let design = MovingBlockBootstrap::<SplitMix64>::new(5, 2, 3).expect("valid");
    let mut indices = [0; 6];
    design
        .fill_into(Seed::new(17), 0, &mut indices)
        .expect("valid");
    assert_eq!(indices, [0, 1, 2, 3, 2, 3]);
    println!("moving-block indices={indices:?}");
}

fn iid_mean_error_reference() {
    use tyche_core::{CheckedMoments, SampleVariance};

    let mut moments = CheckedMoments::<f64>::new();
    for value in [0.0, 0.0, 0.0, 4.0] {
        moments.update(value).expect("finite");
    }
    let deviation = moments
        .standard_deviation::<SampleVariance>()
        .expect("finite");
    let error = moments.iid_mean_standard_error().expect("finite");
    assert_eq!(deviation.to_bits(), 2.0_f64.to_bits());
    assert_eq!(error.to_bits(), 1.0_f64.to_bits());
    println!("IID sample standard deviation={deviation}, mean standard error={error}");
}
