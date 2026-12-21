//! Isolated registry consumer for the Aequitas coordinate contract.

use aequitas::{
    systems::{
        ct::{HuDifference, StandardHu},
        si::{dimensions, units},
    },
    unit::{CoordinateDescriptor, CoordinateKind, CoordinateWireError},
};

fn main() {
    // Independent version-1 wire fixture: magic, version, seven SI axes,
    // linear kind, binary64 scale 1 and positive zero offset, ASCII tag.
    let expected = b"AEQCOORD\x01\x00\x00\x00\x00\x01\x00\x00\x00\x00\x00\x00\x00\x00\x00\xf0\x3f\x00\x00\x00\x00\x00\x00\x00\x00temperature_difference";
    assert_eq!(expected.len(), 55);
    let interval =
        CoordinateDescriptor::linear::<dimensions::TemperatureDifference, units::Celsius>();
    assert_eq!(CoordinateDescriptor::decode(expected), Ok(interval));
    assert_eq!(interval.exponents(), [0, 0, 0, 0, 1, 0, 0]);
    assert_eq!(interval.kind(), CoordinateKind::Linear);
    assert_eq!(interval.scale().to_bits(), 1.0_f64.to_bits());
    assert_eq!(interval.offset(), None);
    let mut encoded = [0_u8; 55];
    interval.encode(&mut encoded).expect("encode interval");
    assert_eq!(&encoded, expected);

    let point =
        CoordinateDescriptor::affine::<dimensions::ThermodynamicTemperature, units::Celsius>();
    assert_eq!(point.kind(), CoordinateKind::Point);
    assert_eq!(point.offset().map(f64::to_bits), Some(273.15_f64.to_bits()));
    assert!(point.verify_wire(expected).is_err());
    let inch = CoordinateDescriptor::linear::<dimensions::Length, units::Inch>();
    assert_eq!(inch.scale().to_bits(), 0.0254_f64.to_bits());
    assert_eq!(StandardHu::DESCRIPTOR.kind(), CoordinateKind::Point);
    assert_eq!(HuDifference::DESCRIPTOR.kind(), CoordinateKind::Linear);

    encoded[8] = 2;
    assert_eq!(
        CoordinateDescriptor::decode(&encoded),
        Err(CoordinateWireError::Version)
    );
    encoded[8] = 1;
    encoded[32] = 0x80; // negative zero is noncanonical for a linear record
    assert_eq!(
        CoordinateDescriptor::decode(&encoded),
        Err(CoordinateWireError::Coefficients)
    );
    assert_eq!(
        CoordinateDescriptor::decode(&expected[..33]),
        Err(CoordinateWireError::Length)
    );
}
