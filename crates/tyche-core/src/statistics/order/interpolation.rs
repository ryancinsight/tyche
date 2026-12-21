//! Type-7 interpolation between adjacent observations without spurious
//! overflow, cancellation loss or double rounding near the subnormal range.

use eunomia::{RealElement, RealField};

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
    if let Some(value) = interpolate_dyadic(lower, upper, complement, remainder, denominator) {
        return value;
    }
    if let Some(value) = interpolate_quotient(lower, upper, complement, remainder, denominator) {
        return value;
    }
    interpolate_rounded_weight(lower, upper, complement, remainder, denominator)
}

// An integer weight below 2^53 converts to binary64 exactly; larger ones only
// when their low bits are zero. `None` when the conversion would round.
#[expect(
    clippy::cast_precision_loss,
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "the round trip detects any rounding of the integer weight"
)]
fn exact_weight<T: RealField>(weight: u64) -> Option<T> {
    let converted = weight as f64;
    (converted < 18_446_744_073_709_551_616.0 && converted as u64 == weight)
        .then(|| T::from_f64(converted))
}

// Power-of-two denominator: both weights c/d and r/d are exact binary
// fractions whenever the integers c and r are, so `l·(c/d) + u·(r/d)` is
// evaluated as if exactly and rounded once, subnormal results included
// (tyche #224). The provider kernel keeps intermediate products that would
// overflow or underflow on their own.
fn interpolate_dyadic<T: RealField>(
    lower: T,
    upper: T,
    complement: u64,
    remainder: u64,
    denominator: u64,
) -> Option<T> {
    if !denominator.is_power_of_two() {
        return None;
    }
    let shift = i32::try_from(denominator.trailing_zeros()).expect("at most 63");
    let lower_weight = exact_weight::<T>(complement)?.scale_binary(-shift);
    let upper_weight = exact_weight::<T>(remainder)?.scale_binary(-shift);
    Some(
        T::fused_product_sum([lower, upper], [lower_weight, upper_weight], T::ZERO)
            .clamp(lower, upper),
    )
}

// General denominator below 2^53: evaluate the exact numerator `E = l·c + u·r`
// rounded once, divide, and add back both the division remainder (exact with
// a fused multiply-add) and the rounding error of `E` (one more provider sum
// against the rounded numerator). The result is within one unit in the last
// place and keeps the sign of `E`; it never turns a representable nonzero
// quotient into zero. Endpoints are rescaled by a power of two so neither the
// numerator nor the correction terms overflow or leave the normal range.
fn interpolate_quotient<T: RealField>(
    lower: T,
    upper: T,
    complement: u64,
    remainder: u64,
    denominator: u64,
) -> Option<T> {
    if denominator >= 1 << 53 {
        return None;
    }
    let (complement_weight, remainder_weight, divisor) = (
        exact_weight::<T>(complement)?,
        exact_weight::<T>(remainder)?,
        exact_weight::<T>(denominator)?,
    );
    let maximum_exponent = T::max_value().binary_exponent().expect("finite maximum");
    let exponent = lower
        .abs()
        .max_scalar(upper.abs())
        .binary_exponent()
        .expect("distinct finite endpoints");
    // |E| < 2^(exponent + 1 + 53); a nonzero E near the subnormal range forces
    // both endpoints below 2^(exponent), so scaling them up cannot overflow.
    let scale = if exponent > maximum_exponent - 55 {
        -55
    } else if exponent < 160 - maximum_exponent {
        128
    } else {
        0
    };
    let least_subnormal = T::ONE.scale_binary(
        1 - maximum_exponent + T::EPSILON.binary_exponent().expect("positive epsilon"),
    );
    let scaled = |value: T| {
        let result = value.scale_binary(scale);
        // Keep the sign of an endpoint flushed by downscaling: it can only
        // break an exact tie of the dominant term.
        if result == T::ZERO && value != T::ZERO {
            least_subnormal.copysign(value)
        } else {
            result
        }
    };
    let endpoints = [scaled(lower), scaled(upper)];
    let weights = [complement_weight, remainder_weight];
    let numerator = T::fused_product_sum(endpoints, weights, T::ZERO);
    if numerator == T::ZERO {
        return Some(T::ZERO);
    }
    let quotient = numerator / divisor;
    let division_remainder = (-quotient).scalar_fmadd(divisor, numerator);
    let numerator_error = T::fused_product_sum(endpoints, weights, -numerator);
    let value = quotient + (division_remainder + numerator_error) / divisor;
    Some(value.scale_binary(-scale).clamp(lower, upper))
}

// Denominators of 2^53 or more that are not powers of two. Only one weight is
// rounded, and never as `1 - rounded_near_one_weight`, which can erase the
// other endpoint's contribution.
//
// Around the midpoint, two independently rounded near-half weights can both
// become 1/2 and erase a representable cancellation residual. Keep the signed
// imbalance `|r - c|/d` exact before converting it, and evaluate
// `l/2 + u/2 + h·(u - l)` with `h = ±imbalance/(2d)`: the small term is one
// provider sum, and the whole is a second provider sum rounded once.
// Elsewhere evaluate `anchor + w·(other - anchor)` with the smaller weight `w`
// as one provider sum.
#[expect(
    clippy::cast_precision_loss,
    reason = "only the interpolation weight is rounded; rank and complementary numerator were computed exactly"
)]
fn interpolate_rounded_weight<T: RealField>(
    lower: T,
    upper: T,
    complement: u64,
    remainder: u64,
    denominator: u64,
) -> T {
    let near_upper = remainder > complement;
    let imbalance = remainder.abs_diff(complement);
    let half = T::ONE.scale_binary(-1);
    if imbalance <= denominator / 2 {
        let magnitude = T::from_f64(imbalance as f64 / denominator as f64).scale_binary(-1);
        let signed = if near_upper { magnitude } else { -magnitude };
        let offset = T::fused_product_difference([upper, lower], [signed, signed], T::ZERO);
        return T::fused_product_sum([lower, upper], [half, half], offset).clamp(lower, upper);
    }
    let weight = T::from_f64(remainder.min(complement) as f64 / denominator as f64);
    if near_upper {
        T::fused_product_difference([lower, upper], [weight, weight], upper)
    } else {
        T::fused_product_difference([upper, lower], [weight, weight], lower)
    }
    .clamp(lower, upper)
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
    // a fraction below 2^-11, so the lower endpoint is always nearer. The
    // binary64 fraction is exact: `l + f·(u - l)` is one provider sum, rounded
    // once in binary64. Keep binary64: this weight itself may not fit binary32
    // although its product with the data does.
    let (lower, upper) = (lower.to_f64(), upper.to_f64());
    T::from_f64(
        f64::fused_product_difference([upper, lower], [fraction, fraction], lower)
            .clamp(lower, upper),
    )
}
