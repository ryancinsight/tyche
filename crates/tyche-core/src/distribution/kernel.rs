//! Binary64 arithmetic shared by the distributions: double words for
//! standardized arguments, exponent-scaled exponentials, and the discrete
//! quantile search.
//!
//! Every distribution evaluates in `f64` and rounds once to its scalar. A
//! standardized argument such as `(x - mu) / sigma` is carried as a double
//! word `hi + lo` (the exact value to about `2^-106`), the special function
//! is evaluated at `hi` and the result is corrected to first order for `lo`
//! with the function's derivative, so the rounding of the argument is not
//! amplified by a steep tail.

use eunomia::FloatElement;

/// A double word `hi + lo` with `|lo| <= ulp(hi) / 2`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Dw {
    pub(crate) hi: f64,
    pub(crate) lo: f64,
}

impl Dw {
    pub(crate) const fn exact(value: f64) -> Self {
        Self { hi: value, lo: 0.0 }
    }

    pub(crate) fn neg(self) -> Self {
        Self {
            hi: -self.hi,
            lo: -self.lo,
        }
    }
}

/// `a + b = s + e` exactly (Knuth); an infinite or NaN `s` comes back
/// with a zero low word, so double-word arithmetic on an overflowed value
/// keeps the infinity instead of turning it into NaN.
#[inline]
pub(crate) fn two_sum(a: f64, b: f64) -> Dw {
    let hi = a + b;
    if !hi.is_finite() {
        return Dw::exact(hi);
    }
    let b_virtual = hi - a;
    let lo = (a - (hi - b_virtual)) + (b - b_virtual);
    Dw { hi, lo }
}

/// Dekker's split of `a` into two 26-bit halves, for `|a| <= 2^995`.
#[inline]
fn split(a: f64) -> (f64, f64) {
    const SPLITTER: f64 = 134_217_729.0; // 2^27 + 1
    let t = SPLITTER * a;
    let hi = t - (t - a);
    (hi, a - hi)
}

/// `a b = p + e` exactly (Dekker) while the product and the factors are in
/// range; huge factors are scaled by `2^-64` first. Without FMA, so the
/// result is the same on every target.
#[inline]
pub(crate) fn two_prod(a: f64, b: f64) -> Dw {
    const BIG: f64 = 3.940_200_619_639_448e299; // 2^995
    let hi = a * b;
    if !hi.is_finite() {
        return Dw { hi, lo: 0.0 };
    }
    if a.abs() > BIG || b.abs() > BIG {
        let (a, b, up) = if a.abs() > b.abs() {
            (a * TWO_M64, b, TWO_64)
        } else {
            (a, b * TWO_M64, TWO_64)
        };
        let scaled = two_prod(a, b);
        return Dw {
            hi,
            lo: scaled.lo * up,
        };
    }
    let (ah, al) = split(a);
    let (bh, bl) = split(b);
    let lo = ((ah * bh - hi) + ah * bl + al * bh) + al * bl;
    Dw { hi, lo }
}

const TWO_64: f64 = 18_446_744_073_709_551_616.0;
const TWO_M64: f64 = 1.0 / TWO_64;

/// `(a.hi + a.lo) + b` as a double word.
#[inline]
pub(crate) fn add_f64(a: Dw, b: f64) -> Dw {
    let s = two_sum(a.hi, b);
    if !s.hi.is_finite() {
        return s;
    }
    let hi = s.hi + (s.lo + a.lo);
    Dw {
        hi,
        lo: (s.hi - hi) + (s.lo + a.lo),
    }
}

/// `a + b` for double words.
#[inline]
pub(crate) fn add(a: Dw, b: Dw) -> Dw {
    let s = two_sum(a.hi, b.hi);
    if !s.hi.is_finite() {
        return s;
    }
    let tail = s.lo + (a.lo + b.lo);
    let hi = s.hi + tail;
    Dw {
        hi,
        lo: (s.hi - hi) + tail,
    }
}

/// `a b` for a double word and a binary64 number.
#[inline]
pub(crate) fn mul_f64(a: Dw, b: f64) -> Dw {
    let p = two_prod(a.hi, b);
    if !p.hi.is_finite() {
        return p;
    }
    let tail = p.lo + a.lo * b;
    let hi = p.hi + tail;
    Dw {
        hi,
        lo: (p.hi - hi) + tail,
    }
}

/// `a / b` for double words, `b` nonzero.
#[inline]
pub(crate) fn div(a: Dw, b: Dw) -> Dw {
    let q = a.hi / b.hi;
    if !q.is_finite() || q == 0.0 {
        return Dw::exact(q);
    }
    let p = two_prod(q, b.hi);
    if !p.hi.is_finite() {
        // q b rounds past the range (a near the largest number): q alone.
        return Dw::exact(q);
    }
    let remainder = ((a.hi - p.hi) - p.lo + a.lo) - q * b.lo;
    let correction = remainder / b.hi;
    let hi = q + correction;
    Dw {
        hi,
        lo: (q - hi) + correction,
    }
}

/// `a b` for double words.
#[inline]
pub(crate) fn mul(a: Dw, b: Dw) -> Dw {
    let p = two_prod(a.hi, b.hi);
    if !p.hi.is_finite() {
        return p;
    }
    let tail = p.lo + (a.hi * b.lo + a.lo * b.hi);
    let hi = p.hi + tail;
    Dw {
        hi,
        lo: (p.hi - hi) + tail,
    }
}

/// `n ln 2` as a double word, exact in its high word for `|n| < 2^21`.
#[inline]
pub(crate) fn ln_2_times(n: i32) -> Dw {
    let n = f64::from(n);
    two_sum(n * LN_2_HI, n * LN_2_LO)
}

/// `ln v` as a double word for finite `v > 0`, subnormal included:
/// `ln m + e ln 2` with `v = m 2^e`, `m` in `[sqrt(1/2), sqrt 2)`, so the
/// one rounded logarithm is below `0.35` in magnitude and the result is
/// within about `2^-55` absolute.
pub(crate) fn ln_dw(v: f64) -> Dw {
    let (mut m, mut e) = frexp(v);
    if m < core::f64::consts::FRAC_1_SQRT_2 {
        m *= 2.0;
        e -= 1;
    }
    add_f64(ln_2_times(e), <f64 as FloatElement>::ln(m))
}

/// Whether `value` is a positive normal binary64 number, so that its
/// logarithm keeps its relative accuracy as absolute accuracy.
#[inline]
pub(crate) fn is_normal_positive(value: f64) -> bool {
    (f64::MIN_POSITIVE..=f64::MAX).contains(&value)
}

/// `x = m 2^e` with `m` in `[0.5, 1)`, for finite nonzero `x`.
#[inline]
pub(crate) fn frexp(x: f64) -> (f64, i32) {
    const EXPONENT_MASK: u64 = 0x7ff0_0000_0000_0000;
    let (x, bias) = if x.abs() < f64::MIN_POSITIVE {
        (x * TWO_64, 64)
    } else {
        (x, 0)
    };
    let raw = x.to_bits();
    let exponent = ((raw & EXPONENT_MASK) >> 52) as i32 - 1022;
    let mantissa = f64::from_bits((raw & !EXPONENT_MASK) | 0x3fe0_0000_0000_0000);
    (mantissa, exponent - bias)
}

/// The product of positive finite normal factors without intermediate
/// overflow or underflow: the mantissas are multiplied (each in `[1/2,
/// 1)`, so their product stays normal for up to 1000 factors) and the
/// exponents added, then the result is scaled once.
pub(crate) fn scaled_product(factors: &[f64]) -> f64 {
    let mut mantissa = 1.0;
    let mut exponent = 0i32;
    for &factor in factors {
        let (m, e) = frexp(factor);
        mantissa *= m;
        exponent += e;
    }
    scale2(mantissa, exponent)
}

/// `x 2^n`, rounded once.
#[inline]
pub(crate) fn scale2(x: f64, n: i32) -> f64 {
    if x == 0.0 || !x.is_finite() {
        return x;
    }
    let (m, e) = frexp(x);
    let m = m * 2.0; // in [1, 2), exact
    let exponent = i64::from(e) + i64::from(n) - 1;
    if exponent > 1023 {
        return f64::INFINITY.copysign(x);
    }
    if exponent >= -1022 {
        #[expect(clippy::cast_possible_truncation, reason = "in -1022..=1023")]
        return m * pow2(exponent as i32);
    }
    if exponent >= -1134 {
        // A normal factor times a power of two in the subnormal range:
        // one correctly rounded multiplication.
        #[expect(clippy::cast_possible_truncation, reason = "in -1074..=-963")]
        return (m * pow2(-60)) * pow2((exponent + 60) as i32);
    }
    0.0_f64.copysign(x)
}

/// `2^n` for `-1074 <= n <= 1023` (0 or `inf` outside).
#[inline]
fn pow2(n: i32) -> f64 {
    if n > 1023 {
        f64::INFINITY
    } else if n >= -1022 {
        #[expect(
            clippy::cast_sign_loss,
            reason = "n + 1023 is in 1..=2046 on this branch"
        )]
        f64::from_bits(((n + 1023) as u64) << 52)
    } else if n >= -1074 {
        #[expect(
            clippy::cast_sign_loss,
            reason = "n + 1074 is in 0..=51 on this branch"
        )]
        f64::from_bits(1u64 << ((n + 1074) as u64))
    } else {
        0.0
    }
}

const LN_2_HI: f64 = 0.693_147_180_369_123_8; // fdlibm's ln2_hi: low 21 bits zero
const LN_2_LO: f64 = 1.908_214_929_270_587_7e-10;

/// `exp(e) * multiplier * 2^k` for a double-word exponent, rounded about
/// once: the exponent is reduced by a multiple of `ln 2` before `exp`, so
/// neither `exp(e)` nor the product under- or overflows on the way.
/// `multiplier` is a positive normal number near 1.
pub(crate) fn exp_scaled(e: Dw, multiplier: f64, k: i32) -> f64 {
    if e.hi.is_nan() {
        return f64::NAN;
    }
    if e.hi == f64::NEG_INFINITY {
        return 0.0;
    }
    if e.hi == f64::INFINITY {
        return f64::INFINITY;
    }
    let turns = (e.hi * core::f64::consts::LOG2_E).round();
    if turns > 4000.0 + f64::from(-k.min(0)) {
        return f64::INFINITY;
    }
    if turns < -4000.0 - f64::from(k.max(0)) {
        return 0.0;
    }
    let reduced = (e.hi - turns * LN_2_HI) - turns * LN_2_LO + e.lo;
    let value = <f64 as FloatElement>::exp(reduced) * multiplier;
    #[expect(
        clippy::cast_possible_truncation,
        reason = "|turns| <= 4000 + 1100 after the checks above"
    )]
    let turns = turns as i32;
    scale2(value, turns + k)
}

/// Smallest `k` in `[low, high]` with `holds(k)`, given `holds(high)` (when
/// `high` is `None`, `holds` must become true eventually) and a starting
/// guess. Gallops from the guess, then bisects, so a guess within a few
/// steps costs a few evaluations. The answer is exact for the predicate as
/// evaluated: `holds(k)` and, for `k > low`, not `holds(k - 1)`. `None`
/// only where `high` is `None` and `holds` fails up to `u64::MAX`.
pub(crate) fn smallest_holding(
    guess: u64,
    low: u64,
    high: Option<u64>,
    mut holds: impl FnMut(u64) -> bool,
) -> Option<u64> {
    let clamp = |k: u64| high.map_or(k, |high| k.min(high)).max(low);
    let mut k = clamp(guess);
    if holds(k) {
        // Search down: find a failing `below` (or reach `low`).
        let mut step = 1u64;
        let mut above = k;
        loop {
            if above == low {
                return Some(low);
            }
            let below = above.saturating_sub(step).max(low);
            if holds(below) {
                above = below;
                step = step.saturating_mul(2);
            } else {
                return Some(bisect(below, above, &mut holds));
            }
        }
    }
    // Search up: find a holding `above`.
    let mut step = 1u64;
    loop {
        let next = clamp(k.saturating_add(step));
        if next == k {
            // `high` reached without holding: the predicate's contract says
            // `holds(high)`, so this is only reachable at `u64::MAX`.
            return None;
        }
        if holds(next) {
            return Some(bisect(k, next, &mut holds));
        }
        k = next;
        step = step.saturating_mul(2);
    }
}

/// Smallest `k` in `(failing, holding]` with `holds(k)`.
fn bisect(mut failing: u64, mut holding: u64, holds: &mut impl FnMut(u64) -> bool) -> u64 {
    while holding - failing > 1 {
        let middle = failing + (holding - failing) / 2;
        if holds(middle) {
            holding = middle;
        } else {
            failing = middle;
        }
    }
    holding
}

#[cfg(test)]
#[expect(
    clippy::float_cmp,
    reason = "exact results are the contract under test"
)]
mod tests {
    use super::{
        Dw, add, add_f64, div, exp_scaled, frexp, mul, mul_f64, scale2, scaled_product,
        smallest_holding, two_prod, two_sum,
    };

    #[test]
    fn infinities_stay_infinite() {
        let inf = Dw::exact(f64::INFINITY);
        assert_eq!(two_sum(f64::MAX, f64::MAX), Dw::exact(f64::INFINITY));
        assert_eq!(add(inf, Dw::exact(1.0)), inf);
        assert_eq!(add_f64(inf.neg(), 1.0), inf.neg());
        assert_eq!(mul(inf, Dw::exact(2.0)), inf);
        assert_eq!(mul_f64(Dw::exact(f64::MAX), 2.0), inf);
        assert_eq!(div(Dw::exact(f64::MAX), Dw::exact(0.5)), inf);
    }

    #[test]
    fn scaled_products_round_once_past_the_range() {
        // 2^-600 * 2^-600 * 2^1100 = 2^-100, with no intermediate underflow.
        let small = 2.409_919_865_102_884e-181; // 2^-600
        let big = f64::MAX;
        assert_eq!(
            scaled_product(&[small, small, 2.0_f64.powi(1000), 2.0_f64.powi(100)]),
            2.0_f64.powi(-100)
        );
        assert_eq!(scaled_product(&[3.0, 5.0]), 15.0);
        assert_eq!(scaled_product(&[big, 0.5]), f64::MAX * 0.5);
    }

    #[test]
    fn error_free_transformations_are_exact() {
        let s = two_sum(1.0, 1e-20);
        assert_eq!((s.hi, s.lo), (1.0, 1e-20));
        let p = two_prod(1.0 + f64::EPSILON, 1.0 + f64::EPSILON);
        assert_eq!(p.hi, 1.0 + 2.0 * f64::EPSILON);
        assert_eq!(p.lo, f64::EPSILON * f64::EPSILON);
        // 2^996 (1 + eps)^2 = 2^996 (1 + 2 eps) + 2^996 eps^2, through the
        // scaled path.
        let big = 6.696_928_794_914_171e299; // 2^996
        let huge = two_prod(big * (1.0 + f64::EPSILON), 1.0 + f64::EPSILON);
        assert_eq!(huge.hi, big * (1.0 + 2.0 * f64::EPSILON));
        assert_eq!(huge.lo, big * f64::EPSILON * f64::EPSILON);
        let q = div(Dw::exact(1.0), Dw::exact(3.0));
        assert_eq!(q.hi, 1.0 / 3.0);
        assert!((q.lo - 1.850_371_707_708_594e-17).abs() < 1e-32, "{q:?}");
    }

    #[test]
    fn scaling_rounds_once() {
        assert_eq!(frexp(1.0), (0.5, 1));
        assert_eq!(frexp(f64::from_bits(1)), (0.5, -1073));
        assert_eq!(scale2(0.75, -1074), f64::from_bits(1));
        assert_eq!(scale2(0.5, 1024), 8.988_465_674_311_58e307);
        assert_eq!(scale2(0.5, 1025), f64::INFINITY);
        assert_eq!(scale2(1.0, -1075), 0.0);
        assert_eq!(scale2(3.0, -1075), f64::from_bits(2));
        assert_eq!(exp_scaled(Dw::exact(-800.0), 1.0, 0), 0.0);
        let value = exp_scaled(Dw::exact(-800.0), 1.0, 400);
        let expected = 9.471_368_697_830_903e-228; // exp(-800) 2^400, mpmath
        assert!((value / expected - 1.0).abs() < 4e-16, "{value:e}");
    }

    #[test]
    fn search_is_exact_from_any_guess() {
        for target in [0u64, 1, 2, 37, 1000, 123_456] {
            for guess in [0u64, 1, 36, 37, 38, 999, 5000, 1 << 40] {
                let found = smallest_holding(guess, 0, Some(1 << 40), |k| k >= target)
                    .expect("holds at the upper end");
                assert_eq!(found, target, "guess {guess}");
                let open =
                    smallest_holding(guess, 0, None, |k| k >= target).expect("holds eventually");
                assert_eq!(open, target, "guess {guess}, unbounded");
            }
        }
    }
}
