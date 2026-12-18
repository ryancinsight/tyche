//! Equal-width histogram geometry shared across statistical consumers.
//!
//! Each interval is half-open except the closed final edge. Nonfinite
//! observations are never indexed; the caller chooses whether to reject or
//! omit them. Finite out-of-range behavior is statically dispatched.

use alloc::{vec, vec::Vec};
use core::fmt;
use core::marker::PhantomData;
use core::ops::AddAssign;

/// Invalid uniform grid geometry.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum GridError {
    /// Zero bins.
    ZeroBins,
    /// Bin positions exceed binary64 exact integer precision.
    TooManyBins,
    /// At least one bound is nonfinite.
    NonFiniteRange {
        /// Lower bound.
        min: f64,
        /// Upper bound.
        max: f64,
    },
    /// The bounds are not strictly increasing.
    InvalidRange {
        /// Lower bound.
        min: f64,
        /// Upper bound.
        max: f64,
    },
    /// Width is not finite and strictly positive.
    InvalidBinWidth {
        /// Computed or requested width.
        width: f64,
    },
}

impl fmt::Display for GridError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::ZeroBins => formatter.write_str("histogram requires at least one bin"),
            Self::TooManyBins => {
                formatter.write_str("histogram bin count exceeds binary64 index precision")
            }
            Self::NonFiniteRange { min, max } => {
                write!(formatter, "nonfinite range [{min}, {max}]")
            }
            Self::InvalidRange { min, max } => write!(formatter, "invalid range [{min}, {max}]"),
            Self::InvalidBinWidth { width } => write!(formatter, "invalid bin width {width}"),
        }
    }
}

impl core::error::Error for GridError {}

/// How a finite sample outside the grid is counted.
pub trait OutOfRange: Copy + Default {
    /// Bin for position `raw = (v − min) / w` (corrected to an integer
    /// bin at rounded edges); `inside` is `min ≤ v ≤ upper`.
    fn bin(raw: f64, inside: bool, last: usize) -> Option<usize>;
}

/// Exclude samples outside `[min, upper]`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct DropOutOfRange;

/// Count samples below `min` in bin 0 and above the upper edge in the last bin.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct ClampOutOfRange;

impl OutOfRange for DropOutOfRange {
    #[inline]
    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "saturating floor for finite histogram positions"
    )]
    fn bin(raw: f64, inside: bool, last: usize) -> Option<usize> {
        // `raw ≥ 0` when inside; `as usize` floors and `v == upper` → last.
        inside.then(|| (raw as usize).min(last))
    }
}

impl OutOfRange for ClampOutOfRange {
    #[inline]
    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "saturating histogram index followed by upper clamp"
    )]
    fn bin(raw: f64, _inside: bool, last: usize) -> Option<usize> {
        // A negative `raw` saturates to 0 under `as usize`.
        Some((raw as usize).min(last))
    }
}

/// Equal-width histogram bins with an explicit out-of-range policy `O`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BinGrid<O: OutOfRange> {
    min: f64,
    upper: f64,
    width: f64,
    inverse_width: f64,
    bins: usize,
    policy: PhantomData<O>,
}

impl<O: OutOfRange> BinGrid<O> {
    /// `bins` bins of width `(max − min) / bins` over `[min, max]`.
    ///
    /// # Errors
    ///
    /// [`GridError::ZeroBins`], [`GridError::NonFiniteRange`] or
    /// [`GridError::InvalidRange`] (`min ≥ max`) or an unrepresentable width.
    #[expect(
        clippy::cast_precision_loss,
        reason = "bin width is computed in binary64"
    )]
    pub fn uniform(min: f64, max: f64, bins: usize) -> Result<Self, GridError> {
        if !min.is_finite() || !max.is_finite() {
            return Err(GridError::NonFiniteRange { min, max });
        }
        if min >= max {
            return Err(GridError::InvalidRange { min, max });
        }
        if bins == 0 {
            return Err(GridError::ZeroBins);
        }
        let width = (max - min) / bins as f64;
        if !width.is_finite() || width <= 0.0 {
            return Err(GridError::InvalidBinWidth { width });
        }
        Self::checked(min, max, width, bins)
    }

    /// `bins` bins of explicit `width` starting at `min`; the upper edge is
    /// `min + bins · width`.
    ///
    /// # Errors
    ///
    /// [`GridError::ZeroBins`]; [`GridError::InvalidBinWidth`]
    /// for a non-finite or non-positive `width`; or
    /// [`GridError::NonFiniteRange`] for a non-finite `min` or upper edge.
    #[expect(clippy::cast_precision_loss, reason = "bin geometry uses binary64")]
    pub fn with_width(min: f64, width: f64, bins: usize) -> Result<Self, GridError> {
        if bins == 0 {
            return Err(GridError::ZeroBins);
        }
        if !width.is_finite() || width <= 0.0 {
            return Err(GridError::InvalidBinWidth { width });
        }
        let upper = min + width * bins as f64;
        if !min.is_finite() || !upper.is_finite() {
            return Err(GridError::NonFiniteRange { min, max: upper });
        }
        Self::checked(min, upper, width, bins)
    }

    fn checked(min: f64, upper: f64, width: f64, bins: usize) -> Result<Self, GridError> {
        if (bins as u128) > (1_u128 << 53) {
            return Err(GridError::TooManyBins);
        }
        if upper <= min {
            return Err(GridError::InvalidRange { min, max: upper });
        }
        // Multiple requested intervals must be distinguishable at both bounds.
        if bins > 1 && width < (min.next_up() - min).max(upper - upper.next_down()) {
            return Err(GridError::InvalidBinWidth { width });
        }
        Ok(Self {
            min,
            upper,
            width,
            inverse_width: 1.0 / width,
            bins,
            policy: PhantomData,
        })
    }

    /// Number of bins.
    #[inline]
    #[must_use]
    pub fn bins(&self) -> usize {
        self.bins
    }

    /// Bin width `w`.
    #[inline]
    #[must_use]
    pub fn width(&self) -> f64 {
        self.width
    }

    /// Bin of `value`, or `None` for a non-finite or dropped sample.
    #[inline]
    #[must_use]
    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        clippy::cast_precision_loss,
        reason = "finite in-range positions are saturated and bounded by the grid"
    )]
    pub fn index(&self, value: f64) -> Option<usize> {
        if !value.is_finite() {
            return None;
        }
        let inside = (self.min..=self.upper).contains(&value);
        let raw = self.raw_position(value);
        let last = self.bins - 1;
        if !inside || last == 0 {
            return O::bin(raw, inside, last);
        }
        let index = (raw as usize).min(last);
        let corrected = self.corrected_index(value, index);
        // Preserve the public policy contract, including fractional raw
        // positions when the estimate does not need edge correction.
        let position = if corrected == index {
            raw
        } else {
            corrected as f64
        };
        O::bin(position, true, last)
    }

    #[inline]
    fn raw_position(&self, value: f64) -> f64 {
        let delta = value - self.min;
        if self.inverse_width.is_finite() {
            delta * self.inverse_width
        } else {
            delta / self.width
        }
    }

    #[inline]
    #[expect(clippy::cast_precision_loss, reason = "grid edges use binary64")]
    fn corrected_index(&self, value: f64, index: usize) -> usize {
        let last = self.bins - 1;
        // Check the representable edges, including cancellation near zero.
        let edge = |k: usize| self.min + self.width * k as f64;
        if index > 0 && value < edge(index) {
            if index == 1 || value >= edge(index - 1) {
                return index - 1;
            }
            return self.search_edges(value, 0, index);
        }
        if index < last && value >= edge(index + 1) {
            if index + 1 == last || value < edge(index + 2) {
                return index + 1;
            }
            return self.search_edges(value, index + 1, self.bins);
        }
        index
    }

    // Large reciprocal-rounding errors are exceptional. Keep the identical
    // representable-edge search out of the hot classification loop.
    #[cold]
    #[inline(never)]
    #[expect(clippy::cast_precision_loss, reason = "grid edges use binary64")]
    fn search_edges(&self, value: f64, mut lo: usize, mut hi: usize) -> usize {
        while hi - lo > 1 {
            let mid = lo + (hi - lo) / 2;
            if value < self.min + self.width * mid as f64 {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        lo
    }

    /// Add one to `counts[index(v)]` for every binned sample.
    ///
    /// # Panics
    ///
    /// Panics when `counts.len() < bins`.
    pub fn accumulate<C>(&self, samples: impl IntoIterator<Item = f64>, counts: &mut [C])
    where
        C: AddAssign + From<u8>,
    {
        assert!(
            counts.len() >= self.bins,
            "histogram count buffer too short"
        );
        for bin in samples.into_iter().filter_map(|v| self.index(v)) {
            counts[bin] += C::from(1);
        }
    }

    /// Fresh counts for `samples`, one entry per bin.
    #[must_use]
    pub fn count<C>(&self, samples: impl IntoIterator<Item = f64>) -> Vec<C>
    where
        C: AddAssign + From<u8> + Copy + Default,
    {
        let mut counts = vec![C::default(); self.bins];
        self.accumulate(samples, &mut counts);
        counts
    }
}

impl BinGrid<ClampOutOfRange> {
    /// Integer count index with the same edge correction as the public policy.
    /// The common in-range case avoids converting a corrected index back to
    /// binary64 and dispatching through the policy. Out-of-range or nonfinite
    /// inputs retain the public behavior, even for custom sample conversions.
    #[inline]
    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "in-range position is saturated and bounded by the grid"
    )]
    pub(crate) fn count_index(&self, value: f64) -> Option<usize> {
        if !(self.min..=self.upper).contains(&value) {
            return self.index(value);
        }
        let index = (self.raw_position(value) as usize).min(self.bins - 1);
        Some(self.corrected_index(value, index))
    }
}
