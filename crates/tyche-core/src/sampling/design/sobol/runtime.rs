//! Runtime-dimensional Sobol design with caller-owned output storage.

use super::{RuntimeSampleError, SobolDimensions, SobolRange, SobolScramble, kernel};

/// An allocation-free Sobol view for a runtime-selected dimension count.
///
/// Runtime selection retains specialized kernels for widths one to three.
/// Wider designs share a bounded slice kernel and caller-owned output.
///
/// # Examples
///
/// ```
/// use core::num::NonZeroU32;
/// use tyche_core::{RuntimeSobol, SobolDimensions, SobolRange, Unscrambled};
///
/// let design = RuntimeSobol::new(
///     SobolDimensions::new(2).unwrap(),
///     SobolRange::new(0, NonZeroU32::new(2).unwrap()).unwrap(),
///     Unscrambled,
/// );
/// let mut rows = [f64::NAN; 4];
/// design.sample_unit_rows_into(&mut rows).unwrap();
/// assert_eq!(rows, [0.0, 0.0, 0.5, 0.5]);
/// ```
#[must_use]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct RuntimeSobol<S> {
    dimensions: SobolDimensions,
    range: SobolRange,
    scramble: S,
}

impl<S: SobolScramble> RuntimeSobol<S> {
    /// Construct a runtime-dimensional design from validated dimensions.
    pub const fn new(dimensions: SobolDimensions, range: SobolRange, scramble: S) -> Self {
        Self {
            dimensions,
            range,
            scramble,
        }
    }

    /// Validated dimension count.
    pub const fn dimensions(&self) -> SobolDimensions {
        self.dimensions
    }

    /// Configured contiguous sequence range.
    pub const fn range(&self) -> SobolRange {
        self.range
    }

    /// Scrambling policy.
    #[must_use]
    pub const fn scramble(&self) -> &S {
        &self.scramble
    }

    /// Number of sample points.
    #[must_use]
    pub fn sample_count(&self) -> usize {
        self.range.sample_count_usize()
    }

    /// Fill a caller-owned slice with one normalized point.
    ///
    /// # Errors
    ///
    /// Returns [`RuntimeSampleError::OutputLength`] when `output.len()` does
    /// not equal [`Self::dimensions`], or [`RuntimeSampleError::SampleIndex`]
    /// when `index >= self.sample_count()`.
    #[inline]
    pub fn sample_unit_slice_into(
        &self,
        index: usize,
        output: &mut [f64],
    ) -> Result<(), RuntimeSampleError> {
        match self.dimensions.get() {
            1 => sample_dimension::<1, S>(self.range, &self.scramble, index, output)?,
            2 => sample_dimension::<2, S>(self.range, &self.scramble, index, output)?,
            3 => sample_dimension::<3, S>(self.range, &self.scramble, index, output)?,
            width => {
                if output.len() != width {
                    return Err(RuntimeSampleError::OutputLength {
                        expected: width,
                        actual: output.len(),
                    });
                }
                kernel::wide(
                    self.range.point_index(index)?,
                    width,
                    &self.scramble,
                    output,
                );
            }
        }
        Ok(())
    }

    /// Fill a caller-owned row-major buffer with the complete design.
    ///
    /// Dimension dispatch and output validation occur once for the complete
    /// range. Rows are contiguous and no temporary point or collection is
    /// allocated.
    ///
    /// # Errors
    ///
    /// Returns [`RuntimeSampleError::OutputMatrixLength`] unless `output`
    /// contains exactly `self.sample_count() * self.dimensions().get()` scalar
    /// slots. The output remains unchanged when validation fails.
    pub fn sample_unit_rows_into(&self, output: &mut [f64]) -> Result<(), RuntimeSampleError> {
        let sample_count = self.sample_count();
        let dimensions = self.dimensions.get();
        let Some(expected) = sample_count.checked_mul(dimensions) else {
            return Err(RuntimeSampleError::OutputMatrixLength {
                sample_count,
                dimensions,
                actual: output.len(),
            });
        };
        if output.len() != expected {
            return Err(RuntimeSampleError::OutputMatrixLength {
                sample_count,
                dimensions,
                actual: output.len(),
            });
        }

        let start = self.range.start();
        match dimensions {
            1 => kernel::fill(start, &mut [0; 1], &self.scramble, output),
            2 => kernel::fill(start, &mut [0; 2], &self.scramble, output),
            3 => kernel::fill(start, &mut [0; 3], &self.scramble, output),
            width => kernel::wide(start, width, &self.scramble, output),
        }
        Ok(())
    }
}

#[inline]
fn sample_dimension<const PARAMETERS: usize, S: SobolScramble>(
    range: SobolRange,
    scramble: &S,
    index: usize,
    output: &mut [f64],
) -> Result<(), RuntimeSampleError> {
    let actual = output.len();
    let Ok(output) = <&mut [f64; PARAMETERS]>::try_from(output) else {
        return Err(RuntimeSampleError::OutputLength {
            expected: PARAMETERS,
            actual,
        });
    };
    let point_index = range.point_index(index)?;
    kernel::sample(point_index, scramble, output);
    Ok(())
}
