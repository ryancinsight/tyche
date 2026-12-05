//! Finite-moment witnesses at gradual-underflow rounding midpoints.
//!
//! This module states the numerical contract of the squared-correlation
//! finalization. It is a forward-error bound, not a correctly rounded
//! quotient: with unit roundoff `u`, the three roundings before the final
//! scaling give relative error at most `gamma_3 = 3u/(1-3u)`, and a
//! subnormal result adds half a least-subnormal unit. Within that bound of a
//! rounding midpoint the final bit, and so zero versus nonzero, may fall
//! either way; outside it the classification is strict.

use eunomia::{F32, F64, FloatElement, RealField};

use super::squared_correlation;

/// Half a least-subnormal unit: the final scaling to a subnormal rounds to
/// nearest.
const HALF_UNIT: f64 = 0.5;

/// Unit roundoff `u = EPSILON/2` of round-to-nearest.
fn unit_roundoff<T: RealField>() -> T {
    T::EPSILON / T::from_f64(2.0)
}

/// `gamma_3 = 3u/(1 - 3u)`: relative error bound of the three roundings
/// before the final scaling (the two products and the quotient).
fn gamma_3<T: RealField>() -> T {
    let three = T::from_f64(3.0) * unit_roundoff::<T>();
    three / (T::ONE - three)
}

/// Bound on `|actual_units - units|` for a witness whose exact index is
/// `units` least-subnormal units within one relative `EPSILON` of the
/// midpoint (the recorded property of the witnesses). The pre-rounding value
/// is the exact index times `(1 + eta)(1 + theta)` with `|eta| <= EPSILON`
/// (witness offset) and `|theta| <= gamma_3`; rounding to a whole unit adds
/// at most [`HALF_UNIT`]. At `units = 1.5` this is about `0.5 + 3.75 EPSILON`.
fn midpoint_envelope<T: RealField>(units: T) -> T {
    let witness = T::EPSILON;
    let gamma = gamma_3::<T>();
    T::from_f64(HALF_UNIT) + units * (witness + gamma + witness * gamma)
}

/// Offset of the covariance from one, in the classification test. The exact
/// index at covariance `1 -/+ m` is `(1 -/+ m)^2` times the midpoint, and
/// the computed pre-rounding value carries a factor within `1 +/- gamma_3`.
/// The computed value lies strictly below (above) the midpoint when
/// `(1 - m)^2 (1 + gamma_3) < 1` (`(1 + m)^2 (1 - gamma_3) > 1`), i.e.
/// `m > gamma_3/2`, about `0.75 EPSILON` to first order. One `EPSILON`
/// exceeds it (the second-order terms are of order `EPSILON^2`) and is the
/// least offset on the binary grid of `1 +/- m` that does.
fn classification_margin<T: RealField>() -> T {
    T::EPSILON
}

fn assert_within_envelope<T: RealField>(left: T, right: T, covariance: T, exponent: i32, units: T) {
    let actual = squared_correlation(covariance, left, right);
    let actual_units = actual.scale_binary(-exponent);
    assert!(
        (actual_units - units).abs() <= midpoint_envelope(units),
        "{actual_units:?} units, expected {units:?}"
    );
}

#[test]
fn midpoint_witnesses_stay_within_the_forward_error_envelope() {
    for (a, b, c, units) in [
        (0x5e80_0000, 0x5eaa_aab3, 0x3980_0003, 1.5),
        (0x6500_0001, 0x64ff_fffe, 0x3f80_0000, 0.5),
    ] {
        let (a, b, c) = (f32::from_bits(a), f32::from_bits(b), f32::from_bits(c));
        assert_within_envelope(a, b, c, -149, units);
        assert_within_envelope(
            F32::from_f32(a),
            F32::from_f32(b),
            F32::from_f32(c),
            -149,
            F32::from_f32(units),
        );
    }
    for (a, b, c, units) in [
        (
            0x5fc0_0000_0000_0000,
            0x5fd5_5555_5555_555b,
            0x3e40_0000_0000_0002,
            1.5,
        ),
        (
            0x6190_0000_0000_0001,
            0x617f_ffff_ffff_fffe,
            0x3ff0_0000_0000_0000,
            0.5,
        ),
    ] {
        let (a, b, c) = (f64::from_bits(a), f64::from_bits(b), f64::from_bits(c));
        assert_within_envelope(a, b, c, -1074, units);
        assert_within_envelope(
            F64::from_f64(a),
            F64::from_f64(b),
            F64::from_f64(c),
            -1074,
            F64::from_f64(units),
        );
    }
}

/// Covariance `1 -/+ margin` over centered sums `2^left * 2^right`, whose
/// exact index is `(1 -/+ margin)^2 * 2^-150` (binary32) or `2^-1075`
/// (binary64): half a least-subnormal unit, scaled by `1 -/+ 2 margin`.
fn check_away_from_midpoint<T: RealField>(left_exponent: i32, right_exponent: i32, unit: T) {
    let left = T::ONE.scale_binary(left_exponent);
    let right = T::ONE.scale_binary(right_exponent);
    let margin = classification_margin::<T>();
    assert_eq!(squared_correlation(T::ONE - margin, left, right), T::ZERO);
    assert_eq!(squared_correlation(T::ONE + margin, left, right), unit);
}

#[test]
fn zero_classification_is_strict_away_from_the_rounding_midpoint() {
    check_away_from_midpoint::<f32>(75, 75, f32::from_bits(1));
    check_away_from_midpoint::<F32>(75, 75, F32::from_f32(f32::from_bits(1)));
    check_away_from_midpoint::<f64>(537, 538, f64::from_bits(1));
    check_away_from_midpoint::<F64>(537, 538, F64::from_f64(f64::from_bits(1)));
}
