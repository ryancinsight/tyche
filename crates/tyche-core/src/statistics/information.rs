//! Dense hard-assignment histogram and Shannon information in nats.
//!
//! Estimators reject any nonfinite observation (rather than silently assigning
//! it a category or changing the population between marginal and joint
//! estimates). Constant channels are valid and occupy category zero.
//! The `shannon_entropy` function also accepts fractional counts from external kernels.

use alloc::vec::Vec;
use core::fmt;

use super::histogram::{BinGrid, ClampOutOfRange, GridError};
use super::shape::add_compensated;

/// Maximum dense histogram length (32 MiB of binary64 entries).
pub const MAX_HISTOGRAM_CELLS: usize = 4_194_304;

/// Invalid input to a hard-assignment information estimator.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum InformationError {
    /// No channels or observations.
    Empty,
    /// Fewer than two bins.
    TooFewBins,
    /// Channels have different lengths.
    LengthMismatch,
    /// A sample is not finite.
    NonFinite {
        /// Zero-based channel.
        channel: usize,
        /// Zero-based sample index.
        index: usize,
    },
    /// Dense histogram size exceeds the configured maximum.
    TooManyCells,
    /// Histogram allocation failed.
    AllocationFailed,
    /// Input probabilities are not a finite, normalized mass function.
    InvalidProbabilities,
    /// Histogram range cannot be represented.
    Grid(GridError),
}

impl fmt::Display for InformationError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Empty => formatter.write_str("empty information sample"),
            Self::TooFewBins => {
                formatter.write_str("information estimator requires at least two bins")
            }
            Self::LengthMismatch => formatter.write_str("channel lengths differ"),
            Self::NonFinite { channel, index } => {
                write!(
                    formatter,
                    "nonfinite observation at channel {channel}, index {index}"
                )
            }
            Self::TooManyCells => formatter.write_str("dense histogram exceeds 4_194_304 cells"),
            Self::AllocationFailed => formatter.write_str("histogram allocation failed"),
            Self::InvalidProbabilities => formatter.write_str("invalid probability mass function"),
            Self::Grid(error) => fmt::Display::fmt(error, formatter),
        }
    }
}

impl core::error::Error for InformationError {}

/// Compute normalized probabilities in row-major channel order.
///
/// Each variable uses its own finite range and equal-width intervals (with a
/// closed last interval). A constant variable maps to bin zero. Every channel
/// must be finite and have the same positive length. The output sums to one
/// up to floating-point rounding.
///
/// # Errors
/// Invalid shapes, nonfinite samples, unrepresentable grids, size overflow or
/// allocation failure are reported explicitly.
#[expect(
    clippy::cast_precision_loss,
    reason = "normalization expresses the count in binary64"
)]
pub fn hard_histogram<T: Copy + Into<f64>>(
    channels: &[&[T]],
    bins: usize,
) -> Result<Vec<f64>, InformationError> {
    let mut probabilities = histogram_counts(channels, bins, 1.0_f64)?;
    let total = channels[0].len() as f64;
    for probability in &mut probabilities {
        *probability /= total;
    }
    Ok(probabilities)
}

// For integer labels spanning 0..bins the equal-width grid maps every
// label to itself: floor(k * bins / (bins - 1)) = k below the maximum.
// Prove both endpoints occur on each axis before accepting the counts.
// Any fractional, nonfinite or shifted observation uses the general path.
#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::float_cmp,
    reason = "exact integer round trip tests category membership"
)]
#[inline]
fn category(value: f64, bins: usize) -> Option<usize> {
    let label = value as u32;
    ((label as usize) < bins && f64::from(label) == value).then_some(label as usize)
}

fn count_categories<T: Copy + Into<f64>, C: Copy + core::ops::AddAssign>(
    channels: &[&[T]],
    bins: usize,
    counts: &mut [C],
    one: C,
) -> Option<bool> {
    let last = bins - 1;
    match channels {
        [values] => {
            let mut low = false;
            let mut high = false;
            for &value in *values {
                let label = category(value.into(), bins)?;
                low |= label == 0;
                high |= label == last;
                counts[label] += one;
            }
            Some(low && high)
        }
        [first, second] => {
            let mut seen = [false; 4];
            for (&x, &y) in first.iter().zip(second.iter()) {
                let row = category(x.into(), bins)?;
                let col = category(y.into(), bins)?;
                seen[0] |= row == 0;
                seen[1] |= row == last;
                seen[2] |= col == 0;
                seen[3] |= col == last;
                counts[row * bins + col] += one;
            }
            Some(seen.into_iter().all(core::convert::identity))
        }
        _ => None,
    }
}

// A completed category scan already owns exact counts, even when the
// observed range did not span the entire category domain. Rebin the
// occupied categories using the same BinGrid rather than rereading samples.
fn category_map(min: usize, max: usize, bins: usize) -> Option<Vec<usize>> {
    let mut map = Vec::new();
    map.try_reserve_exact(max - min + 1).ok()?;
    if min == max {
        map.push(0);
    } else {
        let low = f64::from(u32::try_from(min).ok()?);
        let high = f64::from(u32::try_from(max).ok()?);
        let grid = BinGrid::<ClampOutOfRange>::uniform(low, high, bins).ok()?;
        for label in min..=max {
            map.push(grid.count_index(f64::from(u32::try_from(label).ok()?))?);
        }
    }
    Some(map)
}

fn rebin_categories<C: Copy + Default + PartialEq + core::ops::AddAssign>(
    counts: &mut [C],
    bins: usize,
    axes: usize,
) -> Option<()> {
    let zero = C::default();
    let mut lo = [bins; 2];
    let mut hi = [0; 2];
    for (index, &count) in counts.iter().enumerate() {
        if count == zero {
            continue;
        }
        let (row, col) = if axes == 1 {
            (index, 0)
        } else {
            (index / bins, index % bins)
        };
        lo[0] = lo[0].min(row);
        hi[0] = hi[0].max(row);
        lo[1] = lo[1].min(col);
        hi[1] = hi[1].max(col);
    }
    if lo[0] > hi[0] || lo[1] > hi[1] {
        return None;
    }
    let rows = category_map(lo[0], hi[0], bins)?;
    let cols = category_map(lo[1], hi[1], bins)?;
    // The observed integer labels occupy a range no wider than bins - 1.
    // The maps must therefore be strictly increasing. Verify this before
    // mutating the buffer, falling back to the general estimator otherwise.
    if rows.windows(2).any(|w| w[0] >= w[1]) || cols.windows(2).any(|w| w[0] >= w[1]) {
        return None;
    }
    let stride = if axes == 1 { 1 } else { bins };
    // Flattened destinations increase strictly with source indices. If a
    // destination is another source, its move must be in the same direction.
    // Move decreasing indices forward and increasing indices backward so
    // each destination is vacant before it is written. No second dense
    // histogram is needed; cells outside the observed rectangle are zero.
    for (row, &mapped_row) in rows.iter().enumerate() {
        for (col, &mapped_col) in cols.iter().enumerate() {
            let source = (lo[0] + row) * stride + lo[1] + col;
            let dest = mapped_row * stride + mapped_col;
            if dest < source {
                counts.swap(source, dest);
            }
        }
    }
    for (row, &mapped_row) in rows.iter().enumerate().rev() {
        for (col, &mapped_col) in cols.iter().enumerate().rev() {
            let source = (lo[0] + row) * stride + lo[1] + col;
            let dest = mapped_row * stride + mapped_col;
            if dest > source {
                counts.swap(source, dest);
            }
        }
    }
    Some(())
}

fn point_mass_count<T: Copy + Into<f64>, C: Copy + Default + core::ops::AddAssign>(
    channels: &[&[T]],
    one: C,
) -> Option<C> {
    // A finite point mass has one occupied cell irrespective of its value.
    // For varying data this check stops at the first unequal observation.
    if channels.iter().all(|values| {
        let first = values[0].into();
        first.is_finite()
            && values.iter().all(|&sample| {
                let value = sample.into();
                (first..=first).contains(&value)
            })
    }) {
        // Form the count in either supported accumulator without narrowing.
        let mut remaining = channels[0].len();
        let mut total = C::default();
        let mut weight = one;
        while remaining > 0 {
            if remaining & 1 != 0 {
                total += weight;
            }
            remaining >>= 1;
            if remaining > 0 {
                weight += weight;
            }
        }
        return Some(total);
    }
    None
}

// Reject obvious non-category ranges before a speculative scan. This is
// only a cheap rejection filter: the scan still validates every observation.
#[inline]
fn should_scan_categories<T: Copy + Into<f64>>(
    channels: &[&[T]],
    bins: usize,
    len: usize,
    cells: usize,
) -> bool {
    channels.len() <= 2
        && len >= bins
        && len >= 256
        && cells <= len
        && channels.iter().all(|values| {
            category(values[0].into(), bins).is_some()
                && category(values[len - 1].into(), bins).is_some()
        })
}

fn histogram_counts<T: Copy + Into<f64>, C: Copy + Default + PartialEq + core::ops::AddAssign>(
    channels: &[&[T]],
    bins: usize,
    one: C,
) -> Result<Vec<C>, InformationError> {
    let len = channels.first().ok_or(InformationError::Empty)?.len();
    if len == 0 {
        return Err(InformationError::Empty);
    }
    if bins < 2 {
        return Err(InformationError::TooFewBins);
    }
    let cells = channels.iter().try_fold(1usize, |size, _| {
        size.checked_mul(bins)
            .filter(|&count| count <= MAX_HISTOGRAM_CELLS)
            .ok_or(InformationError::TooManyCells)
    })?;
    if channels.iter().any(|values| values.len() != len) {
        return Err(InformationError::LengthMismatch);
    }
    let mut counts = Vec::new();
    counts
        .try_reserve_exact(cells)
        .map_err(|_| InformationError::AllocationFailed)?;
    counts.resize(cells, C::default());
    if let Some(total) = point_mass_count(channels, one) {
        counts[0] = total;
        return Ok(counts);
    }
    if should_scan_categories(channels, bins, len, cells) {
        match count_categories(channels, bins, &mut counts, one) {
            Some(true) => return Ok(counts),
            Some(false) if rebin_categories(&mut counts, bins, channels.len()).is_some() => {
                return Ok(counts);
            }
            _ => {}
        }
        counts.fill(C::default());
    }
    let mut grids = Vec::new();
    grids
        .try_reserve_exact(channels.len())
        .map_err(|_| InformationError::AllocationFailed)?;
    for (channel, values) in channels.iter().enumerate() {
        let mut min = f64::INFINITY;
        let mut max = f64::NEG_INFINITY;
        for (index, &sample) in values.iter().enumerate() {
            let value = sample.into();
            if !value.is_finite() {
                return Err(InformationError::NonFinite { channel, index });
            }
            // Nonfinite values have already been rejected. Ordinary
            // comparisons suffice for bounds; signed zeros occupy one bin.
            if value < min {
                min = value;
            }
            if value > max {
                max = value;
            }
        }
        // Constant coordinates are a point mass, not an invalid uniform grid.
        let grid = if min < max {
            Some(
                BinGrid::<ClampOutOfRange>::uniform(min, max, bins)
                    .map_err(InformationError::Grid)?,
            )
        } else {
            None
        };
        grids.push(grid);
    }

    // Keep the common one- and two-channel paths free of dynamic channel
    // iteration. All paths still use the same checked edge classifier.
    match (channels, grids.as_slice()) {
        ([values], [Some(grid)]) => {
            count_axis(values, grid, 0, 1, &mut counts, one)?;
        }
        ([first, second], [Some(first_grid), Some(second_grid)]) => {
            for (index, (&left, &right)) in first.iter().zip(second.iter()).enumerate() {
                let row = checked_bin(first_grid, left.into(), 0, index)?;
                let col = checked_bin(second_grid, right.into(), 1, index)?;
                counts[row * bins + col] += one;
            }
        }
        ([first, _], [Some(grid), None]) => {
            count_axis(first, grid, 0, bins, &mut counts, one)?;
        }
        ([_, second], [None, Some(grid)]) => {
            count_axis(second, grid, 1, 1, &mut counts, one)?;
        }
        (_, _) => {
            for index in 0..len {
                let mut cell = 0;
                for (axis, (channel, grid)) in channels.iter().zip(&grids).enumerate() {
                    let bin = match grid {
                        Some(grid) => checked_bin(grid, channel[index].into(), axis, index)?,
                        None => 0,
                    };
                    cell = cell * bins + bin;
                }
                counts[cell] += one;
            }
        }
    }
    Ok(counts)
}

#[inline]
fn checked_bin(
    grid: &BinGrid<ClampOutOfRange>,
    value: f64,
    channel: usize,
    index: usize,
) -> Result<usize, InformationError> {
    grid.count_index(value)
        .ok_or(InformationError::NonFinite { channel, index })
}

#[inline]
fn count_axis<T: Copy + Into<f64>, C: Copy + core::ops::AddAssign>(
    values: &[T],
    grid: &BinGrid<ClampOutOfRange>,
    axis: usize,
    stride: usize,
    counts: &mut [C],
    one: C,
) -> Result<(), InformationError> {
    for (index, &value) in values.iter().enumerate() {
        let bin = checked_bin(grid, value.into(), axis, index)?;
        counts[bin * stride] += one;
    }
    Ok(())
}

/// Shannon entropy of a normalized, nonnegative probability mass function.
///
/// Zero entries contribute zero. The normalization tolerance is 1e-10,
/// with compensated summation; a mass slightly above one within that tolerance
/// is treated as one. Returns entropy in natural-log units (nats).
///
/// # Errors
/// Rejects empty, nonfinite, negative or unnormalized probabilities.
pub fn entropy_from_probabilities(probabilities: &[f64]) -> Result<f64, InformationError> {
    let mut sum = 0.0_f64;
    let mut correction = 0.0_f64;
    for &p in probabilities {
        if !(0.0..=1.0 + 1e-10).contains(&p) {
            return Err(InformationError::InvalidProbabilities);
        }
        add_compensated(&mut sum, &mut correction, p);
    }
    if (sum - 1.0).abs() > 1e-10 {
        return Err(InformationError::InvalidProbabilities);
    }
    Ok(shannon_entropy(probabilities, 1.0))
}

/// Shannon entropy in nats of a histogram with a known total mass.
///
/// Each nonzero count `c` contributes `−(c / mass) ln(c / mass)`. Fractional
/// counts are supported. The caller supplies their sum so a joint histogram
/// and its marginals can share one normalizer. This allocation-free reduction
/// does not recompute the total. Use [`entropy_from_probabilities`] when the
/// normalization of a probability vector needs to be checked.
///
/// Empty or all-zero counts with zero mass yield zero. Negative or nonfinite
/// counts or mass, and positive counts with zero mass, yield `NaN`.
#[must_use]
pub fn shannon_entropy(counts: &[f64], mass: f64) -> f64 {
    if !mass.is_finite() || mass < 0.0 {
        return f64::NAN;
    }
    let mut sum = 0.0;
    let mut correction = 0.0;
    for &count in counts {
        if count == 0.0 {
            continue;
        }
        if count < 0.0 || !count.is_finite() || mass == 0.0 {
            return f64::NAN;
        }
        let probability = (count / mass).min(1.0);
        // A ratio rounded to zero must skip the logarithm.
        if probability > 0.0 {
            let term = -probability * <f64 as eunomia::FloatElement>::ln(probability);
            add_compensated(&mut sum, &mut correction, term);
        }
    }
    sum
}

#[expect(
    clippy::cast_precision_loss,
    reason = "normalize exact integer counts once in binary64"
)]
fn entropy_of_counts(counts: &[usize], total: usize) -> f64 {
    let total = total as f64;
    let mut singletons = 0_usize;
    let mut sum = 0.0;
    let mut correction = 0.0;
    for &count in counts {
        match count {
            0 => {}
            1 => singletons += 1,
            _ => {
                let p = (count as f64 / total).min(1.0);
                let term = -p * <f64 as eunomia::FloatElement>::ln(p);
                add_compensated(&mut sum, &mut correction, term);
            }
        }
    }
    // Each singleton has identical mass. Count its multiplicity exactly
    // and evaluate the shared logarithm once, even for dense joint grids.
    if singletons != 0 {
        let p = 1.0 / total;
        let term = -(singletons as f64 / total) * <f64 as eunomia::FloatElement>::ln(p);
        add_compensated(&mut sum, &mut correction, term);
    }
    sum
}

/// Hard-assignment Shannon entropy of one or more channels in nats.
///
/// # Errors
/// Propagates invalid input and allocation failures from [`hard_histogram`].
pub fn hard_entropy<T: Copy + Into<f64>>(
    channels: &[&[T]],
    bins: usize,
) -> Result<f64, InformationError> {
    let counts = histogram_counts(channels, bins, 1_usize)?;
    Ok(entropy_of_counts(&counts, channels[0].len()))
}

/// Marginal and joint entropies from one bivariate histogram in nats.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PairEntropies {
    /// Entropy of the first channel.
    pub first: f64,
    /// Entropy of the second channel.
    pub second: f64,
    /// Joint entropy of the two channels.
    pub joint: f64,
}

/// Compute consistent marginal and joint entropies with one histogram pass.
///
/// # Errors
/// Propagates invalid input and allocation failures from [`hard_histogram`].
pub fn hard_pair_entropies<T: Copy + Into<f64>>(
    a: &[T],
    b: &[T],
    bins: usize,
) -> Result<PairEntropies, InformationError> {
    let joint = histogram_counts(&[a, b], bins, 1_usize)?;
    let mut first = Vec::new();
    let mut second = Vec::new();
    first
        .try_reserve_exact(bins)
        .map_err(|_| InformationError::AllocationFailed)?;
    second
        .try_reserve_exact(bins)
        .map_err(|_| InformationError::AllocationFailed)?;
    first.resize(bins, 0_usize);
    second.resize(bins, 0_usize);
    // Every partial count is bounded by the original slice length.
    for (row, counts) in joint.chunks_exact(bins).enumerate() {
        first[row] = counts.iter().sum();
        for (col, &count) in counts.iter().enumerate() {
            second[col] += count;
        }
    }
    Ok(PairEntropies {
        first: entropy_of_counts(&first, a.len()),
        second: entropy_of_counts(&second, a.len()),
        joint: entropy_of_counts(&joint, a.len()),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn category_scan_requires_endpoints_and_discards_partial_counts() {
        let constant = [-3.5_f32; 513];
        let point = histogram_counts(&[&constant], 4, 1_usize).expect("point mass");
        assert_eq!(point, [513, 0, 0, 0]);
        assert!(hard_entropy(&[&[f32::INFINITY; 513]], 4).is_err());
        let mut x = [0.0_f32; 512];
        x[511] = 3.0;
        let mut y = [1.0_f32; 512];
        y[0] = 0.0;
        y[511] = 3.0;
        let pair = histogram_counts(&[&x, &y], 4, 1_usize).expect("valid pair");
        assert_eq!((pair[0], pair[1], pair[15]), (1, 510, 1));
        x[511] = 2.0;
        let shifted = histogram_counts(&[&x], 4, 1_usize).expect("reduced range");
        assert_eq!(shifted, [511, 0, 0, 1]);
        x[510] = 0.75;
        let mixed = histogram_counts(&[&x], 4, 1_usize).expect("fractional");
        assert_eq!(mixed, [510, 1, 0, 1]);
        x[511] = f32::NAN;
        assert!(hard_entropy(&[&x], 4).is_err());
    }

    #[test]
    fn category_rebin_matches_general_grid_for_reduced_and_constant_axes() {
        let mut x = [0.0_f32; 512];
        let mut y = [0.0_f32; 512];
        for (i, (left, right)) in x.iter_mut().zip(&mut y).enumerate() {
            *left = f32::from(u16::try_from(i % 3 + 2).expect("label"));
            *right = f32::from(u16::try_from(i % 2 + 3).expect("label"));
        }
        let constant = [3.0_f32; 512];
        for second in [&y, &constant] {
            let pair = histogram_counts(&[&x, second], 8, 1_usize).expect("pair");
            let generic = histogram_counts(&[&x, second, &constant], 8, 1_usize).expect("generic");
            for (count, cells) in pair.iter().zip(generic.chunks_exact(8)) {
                assert_eq!(cells[0], *count);
                assert!(cells[1..].iter().all(|&value| value == 0));
            }
            assert_eq!(pair.iter().sum::<usize>(), x.len());
        }
        let single = histogram_counts(&[&x], 8, 1_usize).expect("single");
        assert_eq!(single, [171, 0, 0, 0, 171, 0, 0, 170]);
    }

    #[test]
    fn in_place_rebin_matches_independent_scatter_for_all_small_ranges() {
        for bins in 2_usize..=9 {
            for xlo in 0..bins {
                for xhi in xlo..bins {
                    for ylo in 0..bins {
                        for yhi in ylo..bins {
                            let rows = category_map(xlo, xhi, bins).expect("rows");
                            let cols = category_map(ylo, yhi, bins).expect("cols");
                            let mut counts = alloc::vec![0_usize; bins * bins];
                            let mut expected = counts.clone();
                            for (row, &mapped_row) in rows.iter().enumerate() {
                                for (col, &mapped_col) in cols.iter().enumerate() {
                                    let source = (xlo + row) * bins + ylo + col;
                                    let weight = source + 1;
                                    counts[source] = weight;
                                    expected[mapped_row * bins + mapped_col] += weight;
                                }
                            }
                            assert_eq!(rebin_categories(&mut counts, bins, 2), Some(()));
                            assert_eq!(counts, expected);
                        }
                    }
                    let map = category_map(xlo, xhi, bins).expect("map");
                    let mut counts = alloc::vec![0_usize; bins];
                    let mut expected = counts.clone();
                    for (i, &dest) in map.iter().enumerate() {
                        counts[xlo + i] = i + 1;
                        expected[dest] += i + 1;
                    }
                    assert_eq!(rebin_categories(&mut counts, bins, 1), Some(()));
                    assert_eq!(counts, expected);
                }
            }
        }
    }

    #[test]
    fn specialized_counts_match_independent_edges_and_generic_layout() {
        let first = [-4.0_f64, -2.0, 0.0, 2.0, 4.0, (-2.0_f64).next_down()];
        let second = [4.0_f64, 2.0, 0.0, -2.0, -4.0, 0.0];
        let constant = [7.0_f64; 6];
        let expected_first = [2_usize, 1, 1, 2];
        let expected_pair = [0_usize, 0, 1, 1, 0, 0, 0, 1, 0, 0, 1, 0, 1, 1, 0, 0];
        assert_eq!(
            histogram_counts(&[&first], 4, 1_usize).expect("single"),
            expected_first
        );
        let pair = histogram_counts(&[&first, &second], 4, 1_usize).expect("pair");
        assert_eq!(pair, expected_pair);
        let generic = histogram_counts(&[&first, &second, &constant], 4, 1_usize).expect("generic");
        for (count, cells) in pair.iter().zip(generic.chunks_exact(4)) {
            assert_eq!(cells, &[*count, 0, 0, 0]);
        }
        let row = histogram_counts(&[&first, &constant], 4, 1_usize).expect("row");
        let col = histogram_counts(&[&constant, &first], 4, 1_usize).expect("column");
        for (bin, &count) in expected_first.iter().enumerate() {
            assert_eq!(row[bin * 4], count);
            assert_eq!(col[bin], count);
        }
        assert_eq!(row.iter().sum::<usize>(), first.len());
        assert_eq!(col.iter().sum::<usize>(), first.len());
    }

    #[test]
    fn singleton_entropy_with_mixed_occupancy_matches_closed_form() {
        let mut counts = alloc::vec![1_usize; 1 << 18];
        counts.extend([0, 1 << 18, 0, 1 << 19]);
        // Total 2^20: singleton mass 1/4, two other masses 1/4 and 1/2.
        let expected = 6.0 * core::f64::consts::LN_2;
        assert!((entropy_of_counts(&counts, 1 << 20) - expected).abs() < 1e-12);
        counts.reverse();
        assert!((entropy_of_counts(&counts, 1 << 20) - expected).abs() < 1e-12);
        assert!(entropy_of_counts(&[0, 1, 0], 1).abs() < f64::EPSILON);
    }

    #[test]
    fn dense_independent_information_at_capacity() {
        const BINS: u16 = 2048;
        let bins = usize::from(BINS);
        let mut a = Vec::with_capacity(bins * bins);
        let mut b = Vec::with_capacity(bins * bins);
        for row in 0..BINS {
            for col in 0..BINS {
                a.push(f64::from(row));
                b.push(f64::from(col));
            }
        }
        let result = hard_pair_entropies(&a, &b, bins).expect("valid dense histogram");
        // 2048 = 2^11; every joint cell contains exactly one observation.
        let expected = 11.0 * core::f64::consts::LN_2;
        assert!((result.first - expected).abs() < 1e-12);
        assert!((result.second - expected).abs() < 1e-12);
        assert!((result.joint - 2.0 * expected).abs() < 1e-12);
        assert!((result.first + result.second - result.joint).abs() < 1e-12);
    }
}
