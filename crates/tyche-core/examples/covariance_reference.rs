//! Covariance of paired observations with a hand-computed oracle.

use tyche_core::{Covariance, PopulationVariance, SampleVariance};

fn main() {
    let mut covariance = Covariance::<f64, 2>::new();
    for row in [[1.0, 2.0], [3.0, 0.0], [2.0, 1.0], [2.0, 1.0]] {
        covariance.update(&row).expect("finite observations");
    }
    // Means (2,1); centered cross-products [[2,-2],[-2,2]].
    assert_eq!(
        covariance.mean().expect("nonempty").map(f64::to_bits),
        [2.0_f64.to_bits(), 1.0_f64.to_bits()]
    );
    let population = covariance
        .covariance::<PopulationVariance>()
        .expect("defined");
    let expected = [[0.5_f64, -0.5], [-0.5, 0.5]];
    assert_eq!(
        population.map(|row| row.map(f64::to_bits)),
        expected.map(|row| row.map(f64::to_bits))
    );
    let sample = covariance.covariance::<SampleVariance>().expect("defined");
    assert_eq!(sample[0][1].to_bits(), (-2.0_f64 / 3.0).to_bits());
    assert_eq!(
        covariance.pearson(0, 1).expect("defined").to_bits(),
        (-1.0_f64).to_bits()
    );
}
