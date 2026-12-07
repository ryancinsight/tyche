//! Exact enumerated bootstrap intervals, with a fixed rank convention.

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
    Ok(())
}
