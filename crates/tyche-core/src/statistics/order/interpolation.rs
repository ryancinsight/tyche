//! Type-7 interpolation between adjacent observations without spurious
//! overflow, cancellation loss or double rounding near the subnormal range.

use eunomia::{FloatElement, RealField};

use super::probability::{binary_parts, binary_ratio};

// Finite midpoint: avoid overflow while preserving subnormal sums.
pub(super) fn midpoint<T: RealField>(lower: T, upper: T) -> T {
    let two = T::ONE + T::ONE;
    let sum = lower + upper;
    if sum.is_finite() {
        sum / two
    } else {
        lower / two + upper / two
    }
}

#[expect(
    clippy::cast_precision_loss,
    reason = "only the interpolation weight is rounded; rank and complementary numerator were computed exactly"
)]
pub(super) fn interpolate_rational<T: RealField>(
    lower: T,
    upper: T,
    remainder: u64,
    denominator: u64,
) -> T {
    let complement = denominator - remainder;
    if remainder == complement {
        return midpoint(lower, upper);
    }
    if lower == upper {
        return lower;
    }
    if let Some(value) = interpolate_low_binade(lower, upper, remainder, denominator) {
        return value;
    }
    // Widen narrower formats before forming interpolation weights. Rounding a
    // coefficient first in binary32 can magnify its error near cancellation.
    // Preserve native arithmetic for f64 and any future wider RealField.
    if T::EPSILON > T::from_f64(f64::EPSILON) {
        return T::from_f64(interpolate_rational(
            lower.to_f64(),
            upper.to_f64(),
            remainder,
            denominator,
        ));
    }
    if lower < T::ZERO
        && upper > T::ZERO
        && let Some(value) =
            opposite_sign_sum(lower.to_f64(), upper.to_f64(), remainder, denominator)
    {
        return T::from_f64(value).clamp(lower, upper);
    }
    // Convert the smaller weight, never `1 - rounded_near_one_weight`.
    // Otherwise (d-1)/d can erase the entire contribution of the other end.
    let near_upper = remainder > complement;
    let imbalance = remainder.abs_diff(complement);
    if imbalance <= denominator / 2 {
        // Around the midpoint, two independently rounded near-half weights
        // can both become 1/2, erasing a representable cancellation residual.
        // Keep the signed imbalance exact before converting its magnitude.
        let weight = T::from_f64(imbalance as f64 / denominator as f64);
        let signed_weight = if near_upper { weight } else { -weight };
        return interpolate_centered(lower, upper, signed_weight);
    }
    let small = remainder.min(complement) as f64 / denominator as f64;
    interpolate_near(lower, upper, T::from_f64(small), near_upper)
}

// In the lowest normal binade and the subnormal range, every endpoint is an
// integer multiple of the minimum subnormal. Both endpoint integers have at
// most 53 magnitude bits for the supported binary formats.
#[expect(
    clippy::cast_possible_truncation,
    reason = "scaled low-binade IEEE endpoints are exact signed integers with at most 53 magnitude bits"
)]
fn low_binade_units<T: RealField>(lower: T, upper: T) -> Option<(i64, i64, i32)> {
    let maximum_exponent = T::max_value().binary_exponent().expect("finite maximum");
    let minimum_normal_exponent = 1 - maximum_exponent;
    let magnitude = lower.abs().max_scalar(upper.abs());
    if magnitude.binary_exponent().expect("distinct endpoints") > minimum_normal_exponent {
        return None;
    }
    let minimum_exponent =
        minimum_normal_exponent + T::EPSILON.binary_exponent().expect("positive epsilon");
    let lower_units = lower.scale_binary(-minimum_exponent).to_f64() as i64;
    let upper_units = upper.scale_binary(-minimum_exponent).to_f64() as i64;
    Some((lower_units, upper_units, minimum_exponent))
}

// The u64-weighted endpoint sum fits signed i128. Decide ties to even before
// converting back, so a value immediately above half a subnormal unit cannot
// first round to half and then incorrectly round again to zero.
fn interpolate_low_binade<T: RealField>(
    lower: T,
    upper: T,
    remainder: u64,
    denominator: u64,
) -> Option<T> {
    let (lower_units, upper_units, minimum_exponent) = low_binade_units(lower, upper)?;
    let numerator = i128::from(lower_units) * i128::from(denominator - remainder)
        + i128::from(upper_units) * i128::from(remainder);
    let divisor = i128::from(denominator);
    let quotient = numerator.div_euclid(divisor);
    let residual = numerator.rem_euclid(divisor);
    let round_up = residual * 2 > divisor || (residual * 2 == divisor && quotient % 2 != 0);
    let rounded = quotient + i128::from(round_up);
    if rounded == 0 && numerator < 0 {
        return Some(-T::ZERO);
    }
    let units = i64::try_from(rounded).expect("rounded units lie between the endpoint integers");
    Some(T::from_integer(units).scale_binary(minimum_exponent))
}

// An exact binary fraction can need a denominator as large as 2^1074. Its
// 53-bit significand times the nonnegative endpoint difference still fits
// u128 (at most 107 bits). Dividing that contribution by a power of two avoids
// constructing the enormous denominator or rounding a normalized product.
fn interpolate_binary_low_binade<T: RealField>(lower: T, upper: T, fraction: f64) -> Option<T> {
    let (lower_units, upper_units, minimum_exponent) = low_binade_units(lower, upper)?;
    let (significand, shift) = binary_parts(fraction);
    let span = u128::try_from(i128::from(upper_units) - i128::from(lower_units))
        .expect("nondecreasing finite endpoints");
    let product = span * u128::from(significand);
    let (whole, residual, half) = if shift >= 128 {
        (0, 0, 1)
    } else if shift == 0 {
        (product, 0, 1)
    } else {
        (
            product >> shift,
            product & ((1_u128 << shift) - 1),
            1_u128 << (shift - 1),
        )
    };
    let floor = i128::from(lower_units)
        + i128::try_from(whole).expect("binary interpolation is bounded by the endpoints");
    let round_up = residual > half || (residual == half && floor % 2 != 0);
    let rounded = floor + i128::from(round_up);
    if rounded == 0 && floor < 0 {
        return Some(-T::ZERO);
    }
    let units = i64::try_from(rounded).expect("rounded units lie between the endpoint integers");
    Some(T::from_integer(units).scale_binary(minimum_exponent))
}

pub(super) fn interpolate_fraction<T: RealField>(lower: T, upper: T, fraction: f64) -> T {
    if let Some(exact) = binary_ratio(fraction) {
        return interpolate_rational(lower, upper, exact.numerator, exact.denominator.get());
    }
    if lower == upper {
        return lower;
    }
    if let Some(value) = interpolate_binary_low_binade(lower, upper, fraction) {
        return value;
    }
    // A reduced denominator larger than u64 with a 53-bit significand implies
    // a fraction below 2^-11, so the lower endpoint is always nearer. Keep
    // binary64 intermediates: this weight itself may not fit binary32 although
    // its product with the data does.
    T::from_f64(interpolate_near(
        lower.to_f64(),
        upper.to_f64(),
        fraction,
        false,
    ))
}

fn interpolate_centered<T: RealField>(lower: T, upper: T, signed_weight: T) -> T {
    if lower == upper {
        return lower;
    }
    let magnitude = lower.abs().max_scalar(upper.abs());
    let exponent = magnitude
        .binary_exponent()
        .expect("nonzero finite magnitude");
    let scale = exponent.min(0);
    let scaled_lower = lower.scale_binary(-scale);
    let scaled_upper = upper.scale_binary(-scale);
    let center = midpoint(scaled_lower, scaled_upper);
    let half_span = midpoint(-scaled_lower, scaled_upper);
    half_span
        .scalar_fmadd(signed_weight, center)
        .scale_binary(scale)
        .clamp(lower, upper)
}

fn interpolate_near<T: RealField>(lower: T, upper: T, small: T, near_upper: bool) -> T {
    if lower == upper {
        return lower;
    }
    // Normalize small observations before interpolation, then round back once.
    // Direct multiplication of a subnormal difference can round to zero before
    // adding it to a nonzero endpoint (e.g. [1,3] ulps at weight 1/4).
    let magnitude = lower.abs().max_scalar(upper.abs());
    let exponent = magnitude
        .binary_exponent()
        .expect("nonzero finite magnitude");
    if exponent < 0 {
        return interpolate_near_normalized(
            lower.scale_binary(-exponent),
            upper.scale_binary(-exponent),
            small,
            near_upper,
        )
        .scale_binary(exponent)
        .clamp(lower, upper);
    }
    interpolate_near_normalized(lower, upper, small, near_upper).clamp(lower, upper)
}

fn interpolate_near_normalized<T: RealField>(lower: T, upper: T, small: T, near_upper: bool) -> T {
    let difference = upper - lower;
    if difference.is_finite() {
        if near_upper {
            difference.scalar_fmadd(-small, upper)
        } else {
            difference.scalar_fmadd(small, lower)
        }
    } else if near_upper {
        // Overflowing spans necessarily straddle zero. Each weighted term is
        // finite and their sum cannot overflow because their signs differ.
        lower * small + upper * (T::ONE - small)
    } else {
        lower * (T::ONE - small) + upper * small
    }
}

// Avoid losing a small residual to a rounded span or rounded weights.
// Each exact weighted significand has <=117 bits. If alignment exceeds
// 128 bits, the terms differ by > 2^10 and cannot nearly cancel.
#[expect(
    clippy::cast_precision_loss,
    reason = "round only after exact weighted subtraction"
)]
fn opposite_sign_sum(lower: f64, upper: f64, numerator: u64, denominator: u64) -> Option<f64> {
    fn product(value: f64, weight: u64) -> (u128, u32) {
        let bits = value.to_bits();
        let exponent = u32::try_from((bits >> 52) & 2047).expect("eleven exponent bits");
        let mantissa = (bits & ((1 << 52) - 1)) | (u64::from(exponent != 0) << 52);
        (u128::from(mantissa) * u128::from(weight), exponent.max(1))
    }
    let (a, e) = product(lower, denominator - numerator);
    let (b, f) = product(upper, numerator);
    let base = e.min(f);
    if e - base > a.leading_zeros() || f - base > b.leading_zeros() {
        return None;
    }
    let left = a.checked_shl(e - base)?;
    let right = b.checked_shl(f - base)?;
    let magnitude = left.abs_diff(right) as f64 / denominator as f64;
    let signed = if left > right { -magnitude } else { magnitude };
    Some(signed.scale_binary(i32::try_from(base).ok()? - 1075))
}
