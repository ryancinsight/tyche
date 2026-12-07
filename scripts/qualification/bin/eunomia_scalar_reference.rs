//! Independent exact-dyadic and rational F01 consumer probe for registry Eunomia 0.12.1.
use eunomia::{Bf16, FloatElement, NumericElement, F16, F32, F64};

fn exact<T: FloatElement>(exponent: i32, expected: f64) {
    let value = FloatElement::powi(<T as FloatElement>::from_f64(2.0), exponent);
    assert_eq!(
        NumericElement::to_f64(value).to_bits(),
        expected.to_bits(),
        "{}: 2^{exponent}",
        core::any::type_name::<T>()
    );
    let negative = FloatElement::powi(<T as FloatElement>::from_f64(-2.0), exponent);
    let signed = if exponent % 2 == 0 { expected } else { -expected };
    assert_eq!(NumericElement::to_f64(negative).to_bits(), signed.to_bits());
}

fn layout<T, Storage>() {
    assert_eq!(core::mem::size_of::<T>(), core::mem::size_of::<Storage>());
    assert_eq!(core::mem::align_of::<T>(), core::mem::align_of::<Storage>());
}

fn main() {
    // Binary64 normal encodings of the minimum positive subnormals of narrower formats.
    // No Eunomia operation is used to construct these expected values.
    let f32_min = f64::from_bits(0x36a0_0000_0000_0000); // 2^-149
    let f16_min = f64::from_bits(0x3e70_0000_0000_0000); // 2^-24
    let bf16_min = f64::from_bits(0x37a0_0000_0000_0000); // 2^-133
    exact::<f32>(-149, f32_min);
    exact::<F32>(-149, f32_min);
    exact::<f64>(-1074, f64::from_bits(1));
    exact::<F64>(-1074, f64::from_bits(1));
    exact::<F16>(-24, f16_min);
    exact::<Bf16>(-133, bf16_min);

    layout::<F32, f32>();
    layout::<F64, f64>();
    layout::<F16, u16>();
    layout::<Bf16, u16>();

    // (1031 * 2^-18)^-2 = 2^36 / 1031^2. With unit roundoff 2^-11,
    // the provider's documented bound is ((1-u)^-2 - 1)*y + 2^-25.
    let base = 1031.0 * f64::from_bits(0x3ed0_0000_0000_0000);
    let reference = 68_719_476_736.0 / 1_062_961.0;
    let u = 1.0 / 2048.0;
    let bound = (1.0 / ((1.0 - u) * (1.0 - u)) - 1.0) * reference + f16_min / 2.0;
    let value = FloatElement::powi(<F16 as FloatElement>::from_f64(base), -2);
    let actual = NumericElement::to_f64(value);
    assert!(actual.is_finite() && (actual - reference).abs() <= bound,
        "F16 reciprocal carry: {actual}, expected {reference}, bound {bound}");
    println!("F01: six signed dyadic rows, four scalar layouts, F16 carry = {actual}; oracle = {reference}; bound = {bound}");
}
