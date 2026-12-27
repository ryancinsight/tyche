//! Typed counter-addressed pseudorandom streams.

mod bounded;
mod domain;
mod scalar;
mod seed;
mod splitmix;

pub use domain::{StreamDomain, UserDomain};
pub use scalar::SampleScalar;
pub use seed::Seed;
pub use splitmix::{Counter, SplitMix64, StreamAlgorithm, StreamVersion};

pub(in crate::sampling) use bounded::bounded_index;
pub(in crate::sampling) use domain::{
    BootstrapIndex, CategoricalSelection, FloydSelection, LatinHypercubeJitter,
    LatinHypercubeOffset, LatinHypercubeStride, PermutationSwap, SelectionScan, SobolDigitalShift,
    SobolOwen, StandardNormalAngle, StandardNormalRadius, WeightedSelection,
};
