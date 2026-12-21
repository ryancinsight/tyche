//! Type-7 interpolation between adjacent observations without spurious
//! overflow, cancellation loss or double rounding near the subnormal range.

use eunomia::{FloatElement, NumericElement, RealElement, RealField};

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
    // Every RealField format is at most binary64 (f32, f64 and their F32/F64
    // wrappers), so evaluate in binary64 and round once into `T`: exact for
    // f64 and F64. Widening binary32 before forming weights also avoids
    // magnifying a rounded binary32 coefficient near cancellation. The
    // kernels below are concrete binary64, one instantiation for every `T`.
    T::from_f64(interpolate_binary64(
        lower.to_f64(),
        upper.to_f64(),
        complement,
        remainder,
        denominator,
    ))
}

// Distinct finite binary64 endpoints above the smallest normal binade, with
// unequal integer weights `c = complement`, `r = remainder`, `d = c + r`.
fn interpolate_binary64(
    lower: f64,
    upper: f64,
    complement: u64,
    remainder: u64,
    denominator: u64,
) -> f64 {
    // Only endpoints of opposite signs can cancel (tyche #224). Same-sign
    // endpoints take the one-fma anchored form, which cannot cancel and costs
    // a quarter of a provider sum on the common path.
    if !(lower < 0.0 && upper > 0.0) {
        return interpolate_anchored(lower, upper, complement, remainder, denominator);
    }
    if let Some(value) = interpolate_dyadic(lower, upper, complement, remainder, denominator) {
        return value;
    }
    if let Some(value) = interpolate_quotient(lower, upper, complement, remainder, denominator) {
        return value;
    }
    if let Some(value) =
        interpolate_exact_single_weight(lower, upper, complement, remainder, denominator)
    {
        return value;
    }
    interpolate_rounded_weight(lower, upper, complement, remainder, denominator)
}

// Opposite-sign endpoints, power-of-two denominator of 2^54 or more where only
// one weight has at most 53 significant bits. This is the common case of a
// binary64 probability below one half: `binary_ratio` yields a numerator of at
// most 53 bits whose complement needs more. That one exact weight `w` gives
// `anchor + w·(other - anchor)` as one provider sum, rounded once.
fn interpolate_exact_single_weight(
    lower: f64,
    upper: f64,
    complement: u64,
    remainder: u64,
    denominator: u64,
) -> Option<f64> {
    if !denominator.is_power_of_two() {
        return None;
    }
    let shift = i32::try_from(denominator.trailing_zeros()).expect("at most 63");
    if let Some(weight) = exact_weight(remainder) {
        let weight = weight.scale_binary(-shift);
        return Some(
            f64::fused_product_difference([upper, lower], [weight, weight], lower)
                .clamp(lower, upper),
        );
    }
    let weight = exact_weight(complement)?.scale_binary(-shift);
    Some(f64::fused_product_difference([lower, upper], [weight, weight], upper).clamp(lower, upper))
}

// `numerator / denominator` for `numerator <= denominator`, rounded once to
// binary64. Otherwise the integer quotient keeps at least 63 significant bits
// plus a sticky bit, so the single integer-to-float conversion rounds
// correctly.
#[expect(
    clippy::cast_precision_loss,
    reason = "one correctly rounded conversion of the extended quotient"
)]
pub(super) fn rounded_ratio(numerator: u64, denominator: u64) -> f64 {
    // Below 2^53 both integers convert exactly and the division rounds once;
    // a power-of-two divisor rounds only the numerator's conversion. Both are
    // the common binary64 probabilities and avoid a 128-bit division.
    if denominator < 1 << 53 || denominator.is_power_of_two() {
        return numerator as f64 / denominator as f64;
    }
    if numerator == 0 {
        return 0.0;
    }
    let numerator = u128::from(numerator);
    let shift = numerator.leading_zeros() - 1;
    let shifted = numerator << shift;
    let divisor = u128::from(denominator);
    let sticky = u128::from(shifted % divisor != 0);
    let quotient = (shifted / divisor) | sticky;
    (quotient as f64).scale_binary(-i32::try_from(shift).expect("below 128"))
}

// An integer weight converts to binary64 exactly when it has at most 53
// significant bits. `None` when the conversion would round.
#[expect(
    clippy::cast_precision_loss,
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "the round trip detects any rounding of the integer weight"
)]
fn exact_weight(weight: u64) -> Option<f64> {
    let converted = weight as f64;
    (converted < 18_446_744_073_709_551_616.0 && converted as u64 == weight).then_some(converted)
}

// Opposite-sign endpoints, power-of-two denominator, weights of at most 53
// significant bits: both `c/d` and `r/d` are exact binary fractions, so
// `l·(c/d) + u·(r/d)` is evaluated as if exactly and rounded once, subnormal
// results included. The
// provider kernel keeps intermediate products that would overflow or
// underflow on their own.
fn interpolate_dyadic(
    lower: f64,
    upper: f64,
    complement: u64,
    remainder: u64,
    denominator: u64,
) -> Option<f64> {
    if !denominator.is_power_of_two() {
        return None;
    }
    let shift = i32::try_from(denominator.trailing_zeros()).expect("at most 63");
    let lower_weight = exact_weight(complement)?.scale_binary(-shift);
    let upper_weight = exact_weight(remainder)?.scale_binary(-shift);
    Some(
        f64::fused_product_sum([lower, upper], [lower_weight, upper_weight], 0.0)
            .clamp(lower, upper),
    )
}

// Opposite-sign endpoints, denominator below 2^53 and not a power of two:
// evaluate the exact numerator `E = l·c + u·r` rounded once, divide, and add
// back the division remainder (exact with a fused multiply-add) and the
// rounding error of `E` (one more provider sum against the rounded
// numerator). The binary64 result is within one unit in the last place and
// keeps the sign of `E`; a nonzero quotient never becomes zero. Endpoints are
// rescaled by a power of two so neither the numerator nor the correction
// terms overflow or leave the normal range. Unscaling a result that lies in
// the subnormal range rounds once more, still within one unit there.
fn interpolate_quotient(
    lower: f64,
    upper: f64,
    complement: u64,
    remainder: u64,
    denominator: u64,
) -> Option<f64> {
    if denominator >= 1 << 53 {
        return None;
    }
    let weights = [exact_weight(complement)?, exact_weight(remainder)?];
    let divisor = exact_weight(denominator)?;
    let exponent = lower
        .abs()
        .max(upper.abs())
        .binary_exponent()
        .expect("distinct finite endpoints");
    // |E| < 2^(exponent + 1 + 53). A nonzero E near the subnormal range forces
    // both endpoints below 2^-794, so scaling them up cannot overflow.
    let scale = if exponent > f64::MAX_EXP - 1 - 55 {
        -55
    } else if exponent < 160 + f64::MIN_EXP {
        128
    } else {
        0
    };
    let least_subnormal = f64::from_bits(1);
    let scaled = |value: f64| {
        let result = value.scale_binary(scale);
        // Keep the sign of an endpoint flushed by downscaling: it can only
        // break an exact tie of the dominant term.
        if result == 0.0 && value != 0.0 {
            least_subnormal.copysign(value)
        } else {
            result
        }
    };
    let endpoints = [scaled(lower), scaled(upper)];
    let numerator = f64::fused_product_sum(endpoints, weights, 0.0);
    if numerator == 0.0 {
        return Some(0.0);
    }
    let quotient = numerator / divisor;
    let division_remainder = (-quotient).scalar_fmadd(divisor, numerator);
    let numerator_error = f64::fused_product_sum(endpoints, weights, -numerator);
    let value = quotient + (division_remainder + numerator_error) / divisor;
    Some(value.scale_binary(-scale).clamp(lower, upper))
}

// Opposite-sign endpoints with a denominator of 2^53 or more whose weights
// are not exact: a non-power-of-two denominator, or a power of two where both
// weights need more than 53 bits (only an explicit `EmpiricalProbability`
// reaches either). Only one weight is rounded, correctly by `rounded_ratio`,
// and never as `1 - rounded_near_one_weight`, which can erase the other
// endpoint's contribution. Exact handling is tracked in tyche #239.
//
// Around the midpoint, two independently rounded near-half weights can both
// become 1/2 and erase a representable cancellation residual. Keep the signed
// imbalance `|r - c|/d` exact before converting it, and evaluate
// `l/2 + u/2 + h·(u - l)` with `h = ±imbalance/(2d)`: the small term `h·(u - l)`
// is one provider sum (rounded), and adding it to `l/2 + u/2` is a second
// provider sum, rounded once. Elsewhere evaluate `anchor + w·(other - anchor)`
// with the smaller weight `w` as one provider sum. These rounded weights carry
// no sign or near-zero guarantee.
fn interpolate_rounded_weight(
    lower: f64,
    upper: f64,
    complement: u64,
    remainder: u64,
    denominator: u64,
) -> f64 {
    let near_upper = remainder > complement;
    let imbalance = remainder.abs_diff(complement);
    if imbalance <= denominator / 2 {
        let magnitude = rounded_ratio(imbalance, denominator) * 0.5;
        let signed = if near_upper { magnitude } else { -magnitude };
        let offset = f64::fused_product_difference([upper, lower], [signed, signed], 0.0);
        return f64::fused_product_sum([lower, upper], [0.5, 0.5], offset).clamp(lower, upper);
    }
    let weight = rounded_ratio(remainder.min(complement), denominator);
    if near_upper {
        f64::fused_product_difference([lower, upper], [weight, weight], upper)
    } else {
        f64::fused_product_difference([upper, lower], [weight, weight], lower)
    }
    .clamp(lower, upper)
}

// Endpoints of one sign (or one zero): `anchor + w·(other - anchor)` with the
// smaller weight `w` cannot cancel, so one fused multiply-add suffices. The
// difference of same-sign finite values cannot overflow, and the fused
// product cannot underflow before the addition. The result is within two
// units in the last place.
fn interpolate_anchored(
    lower: f64,
    upper: f64,
    complement: u64,
    remainder: u64,
    denominator: u64,
) -> f64 {
    let difference = upper - lower;
    let weight = rounded_ratio(remainder.min(complement), denominator);
    if remainder > complement {
        difference.scalar_fmadd(-weight, upper)
    } else {
        difference.scalar_fmadd(weight, lower)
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
