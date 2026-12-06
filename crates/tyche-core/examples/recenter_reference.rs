//! Cross-product and mean after exact cancellation of a translated origin.
use tyche_core::Covariance;

fn main() {
    let e = 2.0_f64.powi(-60);
    let mut covariance = Covariance::<f64, 2>::new();
    for row in [[0.0, 1.0], [0.0, -1.0], [3.0, 3.0 * e]] {
        covariance.update(&row).expect("finite");
    }
    assert_eq!(
        covariance.mean().expect("defined")[1].to_bits(),
        e.to_bits()
    );
    assert_eq!(
        covariance.centered_products()[0][1].to_bits(),
        (6.0 * e).to_bits()
    );
}
