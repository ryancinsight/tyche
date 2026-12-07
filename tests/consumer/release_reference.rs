use tyche_core::{CheckedMean, Covariance, SampleVariance, SplitMix64};
fn main() -> Result<(), Box<dyn std::error::Error>> {
    assert_eq!(SplitMix64::VERSION.get(), 2);
    let mut mean = CheckedMean::<f64>::new();
    mean.update(0.0)?;
    mean.update(2.0_f64.powi(600))?;
    assert_eq!(mean.mean()?.to_bits(), 2.0_f64.powi(599).to_bits());
    let mut stats = Covariance::<f64, 2>::new();
    for row in [[1.0, 5.0], [1.0, 5.0], [1.0, 5.0], [5.0, -3.0]] {
        stats.update(&row)?;
    }
    assert_eq!(stats.covariance::<SampleVariance>()?.map(|r| r.map(f64::to_bits)),
               [[4.0_f64, -8.0], [-8.0, 16.0]].map(|r| r.map(f64::to_bits)));
    use core::num::NonZeroU64;
    use tyche_core::uncertainty::BootstrapIntervalPolicy;
    let policy = BootstrapIntervalPolicy::new(1, NonZeroU64::new(4).expect("positive"))?;
    let values = [0.0_f64, 1.0, 1.0, 2.0];
    let percentile = policy.percentile(&values)?;
    let basic = policy.basic(1.0, &values)?;
    assert_eq!([percentile.lower(), percentile.upper()].map(f64::to_bits), [0.0_f64, 1.0].map(f64::to_bits));
    assert_eq!([basic.lower(), basic.upper()].map(f64::to_bits), [1.0_f64, 2.0].map(f64::to_bits));
    Ok(())
}
