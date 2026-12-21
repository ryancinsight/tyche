//! Allocation-free random-access affine-permutation Latin hypercube.

use core::{marker::PhantomData, num::NonZeroU32};

use super::super::{Design, SampleIndexError};
use super::{counter_coordinate, design_index, stratum_index};
use crate::sampling::counter::{
    Counter, LatinHypercubeJitter, LatinHypercubeOffset, LatinHypercubeStride, Seed,
    StreamAlgorithm,
};

/// The largest binary64 value below one.
const ONE_BELOW: f64 = 1.0 - f64::EPSILON / 2.0;

/// A deterministic Latin hypercube with `PARAMETERS` compile-time dimensions.
///
/// Each dimension uses an affine permutation `a*i+b (mod n)` whose stride is
/// coprime with `n`. The complete design therefore places exactly one point in
/// every stratum of every dimension without storing an `n × PARAMETERS`
/// design matrix.
#[must_use]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct LatinHypercube<const PARAMETERS: usize, A> {
    seed: Seed,
    sample_count: NonZeroU32,
    strides: [u32; PARAMETERS],
    offsets: [u32; PARAMETERS],
    algorithm: PhantomData<A>,
}

impl<const PARAMETERS: usize, A: StreamAlgorithm> LatinHypercube<PARAMETERS, A> {
    /// Construct a random-access design.
    ///
    /// A non-zero sample count is carried by [`NonZeroU32`]. Bounding the
    /// count to 32 bits keeps every stratum exactly representable in `f64`. A
    /// zero-dimensional design is rejected by [`crate::ParameterSpace`].
    ///
    /// # Examples
    ///
    /// ```
    /// use std::num::NonZeroU32;
    /// use tyche_core::sampling::{LatinHypercube, Seed, Design, SplitMix64};
    ///
    /// let seed = Seed::new(42);
    /// let lh = LatinHypercube::<3, SplitMix64>::new(
    ///     seed,
    ///     NonZeroU32::new(10).unwrap(),
    /// );
    /// assert_eq!(lh.sample_count(), 10);
    /// ```
    pub fn new(seed: Seed, sample_count: NonZeroU32) -> Self {
        let count = sample_count.get();
        let mut strides = [1; PARAMETERS];
        let mut offsets = [0; PARAMETERS];
        for dimension in 0..PARAMETERS {
            let coordinate = counter_coordinate(dimension);
            let candidate = stratum_index(
                Counter::<LatinHypercubeStride, A>::word(seed, coordinate, 0) % u64::from(count),
            );
            strides[dimension] = coprime_stride(candidate, count);
            offsets[dimension] = stratum_index(
                Counter::<LatinHypercubeOffset, A>::word(seed, coordinate, 0) % u64::from(count),
            );
        }
        Self {
            seed,
            sample_count,
            strides,
            offsets,
            algorithm: PhantomData,
        }
    }

    /// Stable study seed.
    pub const fn seed(&self) -> Seed {
        self.seed
    }

    /// Stratum containing a sample in one dimension.
    ///
    /// # Errors
    ///
    /// Returns [`SampleIndexError`] for an out-of-range sample or dimension.
    pub fn stratum(&self, sample: usize, dimension: usize) -> Result<usize, SampleIndexError> {
        let sample_count = design_index(self.sample_count.get());
        if sample >= sample_count || dimension >= PARAMETERS {
            return Err(SampleIndexError::new(sample, sample_count));
        }
        let Ok(sample) = u32::try_from(sample) else {
            unreachable!("invariant: validated sample index is bounded by u32 count");
        };
        let count = u64::from(self.sample_count.get());
        let product = u64::from(self.strides[dimension]) * u64::from(sample);
        let stratum = stratum_index((product + u64::from(self.offsets[dimension])) % count);
        Ok(design_index(stratum))
    }
}

impl<const PARAMETERS: usize, A: StreamAlgorithm> Design<PARAMETERS>
    for LatinHypercube<PARAMETERS, A>
{
    fn sample_count(&self) -> usize {
        design_index(self.sample_count.get())
    }

    fn sample_unit_into(
        &self,
        index: usize,
        output: &mut [f64; PARAMETERS],
    ) -> Result<(), SampleIndexError> {
        let sample_count = design_index(self.sample_count.get());
        if index >= sample_count {
            return Err(SampleIndexError::new(index, sample_count));
        }
        let inverse_count = 1.0 / f64::from(self.sample_count.get());
        for (dimension, coordinate) in output.iter_mut().enumerate() {
            let stratum = self.stratum(index, dimension)?;
            let Ok(stratum) = u32::try_from(stratum) else {
                unreachable!("invariant: stratum is bounded by u32 count");
            };
            let jitter = Counter::<LatinHypercubeJitter, A>::unit::<f64>(
                self.seed,
                counter_coordinate(index),
                counter_coordinate(dimension),
            );
            *coordinate = unit_coordinate(stratum, jitter, inverse_count);
        }
        Ok(())
    }
}

// `(stratum + jitter)/n` in `[0, 1)`. For the top stratum the product rounds
// to one when the jitter is within about `n·2^-54` of one; clamp to the
// largest binary64 value below one to keep the documented half-open interval
// (#218). In-range coordinates are unchanged.
#[inline]
fn unit_coordinate(stratum: u32, jitter: f64, inverse_count: f64) -> f64 {
    ((f64::from(stratum) + jitter) * inverse_count).min(ONE_BELOW)
}

fn coprime_stride(candidate: u32, modulus: u32) -> u32 {
    if modulus == 1 {
        return 1;
    }
    let mut stride = candidate.max(1);
    loop {
        if greatest_common_divisor(stride, modulus) == 1 {
            return stride;
        }
        stride = if stride + 1 == modulus { 1 } else { stride + 1 };
    }
}

const fn greatest_common_divisor(mut left: u32, mut right: u32) -> u32 {
    while right != 0 {
        let remainder = left % right;
        left = right;
        right = remainder;
    }
    left
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sampling::SplitMix64;

    #[test]
    fn coefficient_and_jitter_domains_do_not_reproduce_prior_aliases() {
        let seed = Seed::new(0x5459_4348_455F_444F);
        for dimension in 0..6_u64 {
            let later_dimension = dimension + 2;
            let stride =
                Counter::<LatinHypercubeStride, SplitMix64>::word(seed, later_dimension, 0);
            let offset =
                Counter::<LatinHypercubeOffset, SplitMix64>::word(seed, later_dimension, 0);
            let first_jitter =
                Counter::<LatinHypercubeJitter, SplitMix64>::word(seed, 0, dimension);
            let second_jitter =
                Counter::<LatinHypercubeJitter, SplitMix64>::word(seed, 1, dimension);

            assert_ne!(first_jitter, stride);
            assert_ne!(second_jitter, offset);
        }
    }
}

#[cfg(test)]
mod unit_interval_tests {
    use super::{ONE_BELOW, unit_coordinate};

    #[test]
    fn top_stratum_with_largest_jitter_stays_below_one() {
        assert_eq!(ONE_BELOW.to_bits(), 1.0_f64.next_down().to_bits());
        for count in (2_u32..2_000).chain([1 << 20, 1_000_000_007, u32::MAX]) {
            let inverse = 1.0 / f64::from(count);
            let unclamped = (f64::from(count - 1) + ONE_BELOW) * inverse;
            let coordinate = unit_coordinate(count - 1, ONE_BELOW, inverse);
            assert!(coordinate < 1.0, "{count}");
            if unclamped < 1.0 {
                assert_eq!(coordinate.to_bits(), unclamped.to_bits());
            }
        }
    }
}
