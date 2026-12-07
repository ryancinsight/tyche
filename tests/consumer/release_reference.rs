use tyche_core::{CheckedMean, Covariance, SampleVariance, SplitMix64};
fn main() -> Result<(), tyche_core::CovarianceError> {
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
    Ok(())
}
