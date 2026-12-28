//! Random-access sampling contracts, typed streams, and designs.

mod contract;
mod counter;
mod design;
mod distribution;
mod moving_block;
mod permutation;
mod resampling;
mod stratified;

pub use contract::{Design, SampleIndexError};
pub use counter::{
    Counter, SampleScalar, Seed, SplitMix64, StreamAlgorithm, StreamDomain, StreamVersion,
    UserDomain,
};
pub use design::{
    DigitalShift, LatinHypercube, RuntimeSampleError, RuntimeSobol, Sobol, SobolDimensionError,
    SobolDimensions, SobolRange, SobolRangeError, SobolScramble, Unscrambled,
};
#[cfg(feature = "hermes")]
pub use distribution::HermesSampler;
pub use distribution::{
    Categorical, CategoryCount, CategoryIndex, DiscreteImportance, DiscreteWeights,
    ImportanceError, ImportanceSample, WeightError, WeightedCategorical,
};
pub use distribution::{SampleStream, StandardNormal, StreamExhausted};
pub use moving_block::{MovingBlockBootstrap, MovingBlockError};
pub use permutation::{Permutation, PermutationError, Subsample};
pub use resampling::{Bootstrap, BootstrapError, BootstrapEvaluationError};
pub use stratified::{StratifiedBootstrap, StratifiedError};
