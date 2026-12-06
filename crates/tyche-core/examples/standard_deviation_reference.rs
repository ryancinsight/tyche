//! Representable population standard deviation with unrepresentable variance.
use tyche_core::statistics::CheckedMoments;
use tyche_core::{CovarianceError, PopulationVariance};

fn main() {
    let s = 2.0_f64.powi(-537);
    let mut moments = CheckedMoments::new();
    for value in [-s, s, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0] {
        moments.update(value).expect("finite");
    }
    assert_eq!(
        moments.variance::<PopulationVariance>(),
        Err(CovarianceError::Unrepresentable)
    );
    assert_eq!(
        moments
            .standard_deviation::<PopulationVariance>()
            .expect("finite root")
            .to_bits(),
        (s * 0.5).to_bits()
    );
}
