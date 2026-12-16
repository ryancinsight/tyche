//! Exact empirical ranks and borrowed order statistics.
//!
//! [`SortedSample`] queries already sorted observations; [`SelectionSample`]
//! selects only the needed order statistics from unsorted ones. Both accept an
//! exact rational [`EmpiricalProbability`] or a checked binary64
//! [`UnitProbability`]; for type-7 interpolation the probability's type selects
//! the rank contract through [`LinearQuantileProbability`].

mod error;
mod interpolation;
mod probability;
pub(crate) use probability::binary_parts;
mod selection;
mod sorted;

#[cfg(test)]
mod rank_tests;

pub use error::OrderError;
pub use probability::{
    EmpiricalProbability, LinearQuantileProbability, UnitProbability, binary_upper_tail_index,
};
pub use selection::{SelectionSample, floor_quantiles_in_place};
pub use sorted::SortedSample;
