//! Correlation-based sensitivity screening.

use eunomia::RealField;

use super::estimator::OnlineEstimator;
use super::private::Sealed;
use super::report::SensitivityReport;
use crate::statistics::covariance::scaled_product;
use crate::statistics::mean::translated_mean_step;
use crate::statistics::{CovarianceError, InsufficientSamples, count_as};

/// Online parameter-response correlation screening.
///
/// Stores only marginal centered sums and the parameter-response cross block.
/// Uses the shared checked translated mean and rank-one product arithmetic.
/// Constant-coordinate screening indices retain the historical zero convention;
/// use `crate::statistics::Covariance::pearson` for signed correlation with undefined-variance errors.
#[must_use]
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CorrelationScreening<T, const PARAMETERS: usize, const OUTPUTS: usize = 1> {
    count: u64,
    parameter_origin: [T; PARAMETERS],
    parameter_offset: [T; PARAMETERS],
    response_origin: [T; OUTPUTS],
    response_offset: [T; OUTPUTS],
    parameter_sums: [T; PARAMETERS],
    response_sum: [T; OUTPUTS],
    co_moments: [[T; PARAMETERS]; OUTPUTS],
}

impl<T: RealField, const PARAMETERS: usize, const OUTPUTS: usize> Default
    for CorrelationScreening<T, PARAMETERS, OUTPUTS>
{
    fn default() -> Self {
        Self::new()
    }
}

impl<T: RealField, const PARAMETERS: usize, const OUTPUTS: usize> Sealed
    for CorrelationScreening<T, PARAMETERS, OUTPUTS>
{
}

impl<T: RealField, const PARAMETERS: usize, const OUTPUTS: usize>
    CorrelationScreening<T, PARAMETERS, OUTPUTS>
{
    /// Construct empty.
    pub fn new() -> Self {
        Self {
            count: 0,
            parameter_origin: [T::ZERO; PARAMETERS],
            parameter_offset: [T::ZERO; PARAMETERS],
            response_origin: [T::ZERO; OUTPUTS],
            response_offset: [T::ZERO; OUTPUTS],
            parameter_sums: [T::ZERO; PARAMETERS],
            response_sum: [T::ZERO; OUTPUTS],
            co_moments: [[T::ZERO; PARAMETERS]; OUTPUTS],
        }
    }

    /// Add one parameter vector and its output vector.
    ///
    /// The output dimension is a const generic so one estimator can retain
    /// independent correlation statistics for every model output without
    /// allocating per observation.
    /// # Errors
    /// Rejects empty dimensions, nonfinite observations, count overflow or
    /// unrepresentable centered arithmetic without changing accepted state.
    pub fn update_outputs(
        &mut self,
        parameters: &[T; PARAMETERS],
        responses: &[T; OUTPUTS],
    ) -> Result<(), CovarianceError> {
        OnlineEstimator::accumulate(self, (parameters, responses))
    }

    /// Produce squared Pearson indices.
    ///
    /// # Errors
    ///
    /// Requires two observations.
    pub fn report(self) -> Result<SensitivityReport<T, PARAMETERS, OUTPUTS>, InsufficientSamples> {
        OnlineEstimator::report(self)
    }
}

impl<T: RealField, const PARAMETERS: usize, const OUTPUTS: usize>
    OnlineEstimator<T, PARAMETERS, OUTPUTS> for CorrelationScreening<T, PARAMETERS, OUTPUTS>
{
    type Report = SensitivityReport<T, PARAMETERS, OUTPUTS>;
    type UpdateError = CovarianceError;
    type Observation<'a> = (&'a [T; PARAMETERS], &'a [T; OUTPUTS]);
    const MINIMUM_SAMPLES: u64 = 2;

    fn sample_count(&self) -> u64 {
        self.count
    }

    fn accumulate(
        &mut self,
        (parameters, responses): Self::Observation<'_>,
    ) -> Result<(), Self::UpdateError> {
        if PARAMETERS == 0 || OUTPUTS == 0 {
            return Err(CovarianceError::EmptyDimension);
        }
        for (coordinate, value) in parameters.iter().chain(responses.iter()).enumerate() {
            if !value.is_finite() {
                return Err(CovarianceError::NonFiniteObservation { coordinate });
            }
        }
        let count = self
            .count
            .checked_add(1)
            .ok_or(CovarianceError::CountOverflow)?;
        if self.count == 0 {
            self.parameter_origin = *parameters;
            self.response_origin = *responses;
            self.count = count;
            return Ok(());
        }
        let ratio = T::ONE / count_as::<T>(count);
        let weight = count_as::<T>(self.count) * ratio;
        let mut candidate = *self;
        let parameter_delta = update_axis(
            &mut candidate.parameter_origin,
            &mut candidate.parameter_offset,
            &mut candidate.parameter_sums,
            parameters,
            ratio,
            weight,
        )?;
        let response_delta = update_axis(
            &mut candidate.response_origin,
            &mut candidate.response_offset,
            &mut candidate.response_sum,
            responses,
            ratio,
            weight,
        )?;
        for (row, &right) in candidate.co_moments.iter_mut().zip(response_delta.iter()) {
            for (cross, &left) in row.iter_mut().zip(parameter_delta.iter()) {
                *cross += scaled_product(left, right, weight)?;
                if !cross.is_finite() {
                    return Err(CovarianceError::Unrepresentable);
                }
            }
        }
        candidate.count = count;
        *self = candidate;
        Ok(())
    }

    fn finish(self) -> Self::Report {
        let mut values = [[T::ZERO; PARAMETERS]; OUTPUTS];
        for (value_row, (co_moments, &response_sum)) in values
            .iter_mut()
            .zip(self.co_moments.iter().zip(self.response_sum.iter()))
        {
            for ((value, &co_moment), &parameter_sum) in value_row
                .iter_mut()
                .zip(co_moments.iter())
                .zip(self.parameter_sums.iter())
            {
                if parameter_sum > T::ZERO && response_sum > T::ZERO {
                    *value = squared_correlation(co_moment, parameter_sum, response_sum);
                }
            }
        }
        SensitivityReport::from_correlations(self.count, values)
    }
}

// Rectangular screening needs only the marginal squares and cross block.
// Share the translated mean and scaled rank-one product with covariance,
// rather than materializing unused within-parameter/response covariances.
fn update_axis<T: RealField, const N: usize>(
    origins: &mut [T; N],
    offsets: &mut [T; N],
    sums: &mut [T; N],
    observations: &[T; N],
    ratio: T,
    weight: T,
) -> Result<[T; N], CovarianceError> {
    let mut deltas = [T::ZERO; N];
    for (coordinate, delta) in deltas.iter_mut().enumerate() {
        (*delta, origins[coordinate], offsets[coordinate]) = translated_mean_step(
            origins[coordinate],
            offsets[coordinate],
            observations[coordinate],
            T::ZERO,
            ratio,
        )?;
        sums[coordinate] += scaled_product(*delta, *delta, weight)?;
        if !sums[coordinate].is_finite() {
            return Err(CovarianceError::Unrepresentable);
        }
    }
    Ok(deltas)
}

/// Evaluate `C²/(AB)` for centered sums `A`, `B` and covariance `C` without
/// losing finite moments to intermediate range errors.
///
/// The ordinary quotient is kept when both products are finite and at least
/// `T::EPSILON`. Every `RealField` implementor (binary32 and binary64 and
/// their wrappers) has `EPSILON` above its smallest normal value, so the
/// ordinary path never divides subnormal products. Otherwise
/// [`normalized_correlation`] evaluates the quotient on power-of-two
/// normalized mantissas. Both paths round in `T`: the relative forward error
/// is at most `gamma_3 = 3u/(1-3u)` for unit roundoff `u`, plus half a least
/// subnormal unit when the final index is subnormal.
#[inline]
fn squared_correlation<T: RealField>(covariance: T, left: T, right: T) -> T {
    let numerator = covariance * covariance;
    let denominator = left * right;
    if numerator >= T::EPSILON
        && denominator >= T::EPSILON
        && numerator.is_finite()
        && denominator.is_finite()
    {
        return (numerator / denominator).clamp(T::ZERO, T::ONE);
    }
    normalized_correlation(covariance, left, right, numerator, denominator)
}

/// Evaluate `C²/(AB)` on power-of-two normalized mantissas, for products
/// outside the ordinary range.
fn normalized_correlation<T: RealField>(
    covariance: T,
    left: T,
    right: T,
    numerator: T,
    denominator: T,
) -> T {
    let (Some(covariance_exponent), Some(left_exponent), Some(right_exponent)) = (
        covariance.binary_exponent(),
        left.binary_exponent(),
        right.binary_exponent(),
    ) else {
        // A zero or non-finite sum has no exponent: the plain IEEE quotient,
        // clamped into the unit interval, is the index.
        return (numerator / denominator).clamp(T::ZERO, T::ONE);
    };
    let covariance_mantissa = covariance.scale_binary(-covariance_exponent);
    let left_mantissa = left.scale_binary(-left_exponent);
    let right_mantissa = right.scale_binary(-right_exponent);
    // Each magnitude lies in [1, 2): neither product can underflow or overflow.
    let mantissa = (covariance_mantissa * covariance_mantissa) / (left_mantissa * right_mantissa);
    mantissa
        .scale_binary(2 * covariance_exponent - left_exponent - right_exponent)
        .clamp(T::ZERO, T::ONE)
}

impl<T: RealField, const PARAMETERS: usize> CorrelationScreening<T, PARAMETERS, 1> {
    /// Add a scalar response to the single-output estimator.
    /// # Errors
    /// Returns the same checked errors as [`Self::update_outputs`].
    pub fn update(
        &mut self,
        parameters: &[T; PARAMETERS],
        response: T,
    ) -> Result<(), CovarianceError> {
        self.update_outputs(parameters, &[response])
    }
}

#[cfg(test)]
#[path = "correlation_rounding_tests.rs"]
mod rounding_tests;
