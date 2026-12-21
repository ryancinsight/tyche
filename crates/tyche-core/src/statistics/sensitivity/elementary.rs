//! Morris elementary-effect sensitivity screening.

use core::fmt;

use eunomia::RealField;

use super::estimator::OnlineEstimator;
use super::private::Sealed;
use super::report::MorrisReport;
use crate::statistics::mean::CheckedMean;
use crate::statistics::{CheckedMoments, CovarianceError, InsufficientSamples, SampleVariance};

/// Morris trajectory elementary-effect batch.
///
/// A Morris trajectory walks `PARAMETERS + 1` design points: a shared start
/// point followed by one step per parameter. Each step changes exactly one
/// coordinate by `+delta` or `-delta`, and the response difference divided by
/// that signed step is that parameter's elementary effect. This type
/// validates the trajectory contract and reduces one trajectory to its effect
/// vector. [`Self::from_signed_steps_outputs`] takes each step's signed size;
/// [`Self::from_steps_outputs`] is the special case where every step moves by
/// the same positive `delta`.
#[must_use]
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ElementaryEffects<T, const PARAMETERS: usize, const OUTPUTS: usize = 1> {
    effects: [[T; PARAMETERS]; OUTPUTS],
}

/// Elementary-effect trajectory construction failures.
#[must_use]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ElementaryEffectsError {
    /// A perturbation step named a parameter outside `0..PARAMETERS`.
    OutOfRangeParameter {
        /// Step position within the trajectory.
        step: usize,
        /// Parameter index supplied for that step.
        index: usize,
    },
    /// The same parameter was perturbed more than once in one trajectory.
    DuplicateParameter {
        /// Repeated parameter index.
        parameter: usize,
    },
    /// A step size is zero or nonfinite: the uniform `delta` must be strictly
    /// positive and each signed step must have a strictly positive magnitude.
    NonPositiveStep,
}

impl<T: RealField, const PARAMETERS: usize, const OUTPUTS: usize>
    ElementaryEffects<T, PARAMETERS, OUTPUTS>
{
    /// Reduce a validated trajectory to per-parameter, per-output effects.
    ///
    /// `perturbed[step]` is the parameter index changed at each of the
    /// `PARAMETERS` steps and must name every parameter exactly once;
    /// `start_responses` is the model output vector at the trajectory start,
    /// and `step_responses[step]` is the output vector immediately after the
    /// step that perturbed `perturbed[step]`. Every step moves its parameter
    /// by the same positive `delta`; a trajectory with `-delta` steps uses
    /// [`Self::from_signed_steps_outputs`], since dividing a downward step's
    /// response difference by `+delta` reverses the effect's sign (#215).
    ///
    /// # Errors
    ///
    /// Returns [`ElementaryEffectsError`] when the step size is not strictly
    /// positive, a step names an out-of-range parameter, or a parameter is
    /// perturbed more than once.
    ///
    /// # Examples
    ///
    /// ```
    /// use tyche_core::statistics::ElementaryEffects;
    ///
    /// // y = x0 + x1, start (0, 0), perturb x1 then x0 by delta = 0.25.
    /// let effects = ElementaryEffects::<f64, 2>::from_steps(
    ///     &[1, 0],
    ///     0.0,
    ///     &[0.25, 0.5],
    ///     0.25,
    /// )
    /// .expect("valid trajectory");
    /// assert_eq!(effects.effects(), &[1.0, 1.0]);
    /// ```
    pub fn from_steps_outputs(
        perturbed: &[usize; PARAMETERS],
        start_responses: &[T; OUTPUTS],
        step_responses: &[[T; OUTPUTS]; PARAMETERS],
        delta: T,
    ) -> Result<Self, ElementaryEffectsError> {
        if !delta.is_finite() || delta <= T::ZERO {
            return Err(ElementaryEffectsError::NonPositiveStep);
        }
        Self::from_signed_steps_outputs(
            perturbed,
            start_responses,
            step_responses,
            &[delta; PARAMETERS],
        )
    }

    /// Reduce a trajectory with per-step signed sizes to elementary effects.
    ///
    /// `steps[step]` is the signed change applied to parameter
    /// `perturbed[step]` (`+delta` or `-delta` in the classical design, or any
    /// nonzero finite size), and each effect is the response difference
    /// divided by that signed step. A linear model therefore yields its exact
    /// coefficient whichever direction each step takes. The other arguments
    /// are as in [`Self::from_steps_outputs`].
    ///
    /// # Errors
    ///
    /// Returns [`ElementaryEffectsError::NonPositiveStep`] when a step is zero
    /// or nonfinite (its magnitude is not strictly positive), and the
    /// trajectory errors of [`Self::from_steps_outputs`].
    ///
    /// # Examples
    ///
    /// ```
    /// use tyche_core::statistics::ElementaryEffects;
    ///
    /// // y = 2·x0 - x1, start (0.5, 0.5): x0 steps down, x1 steps up.
    /// let effects = ElementaryEffects::<f64, 2>::from_signed_steps(
    ///     &[0, 1],
    ///     0.5,
    ///     &[0.0, -0.25],
    ///     &[-0.25, 0.25],
    /// )
    /// .expect("valid trajectory");
    /// assert_eq!(effects.effects(), &[2.0, -1.0]);
    /// ```
    pub fn from_signed_steps_outputs(
        perturbed: &[usize; PARAMETERS],
        start_responses: &[T; OUTPUTS],
        step_responses: &[[T; OUTPUTS]; PARAMETERS],
        steps: &[T; PARAMETERS],
    ) -> Result<Self, ElementaryEffectsError> {
        if steps
            .iter()
            .any(|&step| !step.is_finite() || step == T::ZERO)
        {
            return Err(ElementaryEffectsError::NonPositiveStep);
        }
        let mut seen = [false; PARAMETERS];
        let mut effects = [[T::ZERO; PARAMETERS]; OUTPUTS];
        for (step, &parameter) in perturbed.iter().enumerate() {
            if parameter >= PARAMETERS {
                return Err(ElementaryEffectsError::OutOfRangeParameter {
                    step,
                    index: parameter,
                });
            }
            if seen[parameter] {
                return Err(ElementaryEffectsError::DuplicateParameter { parameter });
            }
            seen[parameter] = true;
            for output in 0..OUTPUTS {
                let previous = if step == 0 {
                    start_responses[output]
                } else {
                    step_responses[step - 1][output]
                };
                effects[output][parameter] =
                    (step_responses[step][output] - previous) / steps[step];
            }
        }
        Ok(Self { effects })
    }

    /// Borrow the per-parameter, per-output elementary effects.
    #[must_use]
    pub const fn effects_by_output(&self) -> &[[T; PARAMETERS]; OUTPUTS] {
        &self.effects
    }
}

impl<T: RealField, const PARAMETERS: usize> ElementaryEffects<T, PARAMETERS, 1> {
    /// Reduce a scalar-response trajectory to elementary effects.
    ///
    /// `perturbed[step]` must name every parameter exactly once.
    ///
    /// # Errors
    ///
    /// Returns [`ElementaryEffectsError`] when the trajectory is malformed.
    pub fn from_steps(
        perturbed: &[usize; PARAMETERS],
        start_response: T,
        step_responses: &[T; PARAMETERS],
        delta: T,
    ) -> Result<Self, ElementaryEffectsError> {
        let step_responses = core::array::from_fn(|step| [step_responses[step]]);
        Self::from_steps_outputs(perturbed, &[start_response], &step_responses, delta)
    }

    /// Reduce a scalar-response trajectory with per-step signed sizes.
    ///
    /// The scalar form of [`Self::from_signed_steps_outputs`].
    ///
    /// # Errors
    ///
    /// Returns [`ElementaryEffectsError`] when a step is zero or nonfinite or
    /// the trajectory is malformed.
    pub fn from_signed_steps(
        perturbed: &[usize; PARAMETERS],
        start_response: T,
        step_responses: &[T; PARAMETERS],
        steps: &[T; PARAMETERS],
    ) -> Result<Self, ElementaryEffectsError> {
        let step_responses = core::array::from_fn(|step| [step_responses[step]]);
        Self::from_signed_steps_outputs(perturbed, &[start_response], &step_responses, steps)
    }

    /// Borrow the scalar elementary effects.
    #[must_use]
    pub const fn effects(&self) -> &[T; PARAMETERS] {
        &self.effects[0]
    }
}

impl fmt::Display for ElementaryEffectsError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::OutOfRangeParameter { step, index } => write!(
                formatter,
                "trajectory step {step} perturbed parameter {index}, which is out of range"
            ),
            Self::DuplicateParameter { parameter } => write!(
                formatter,
                "trajectory perturbed parameter {parameter} more than once"
            ),
            Self::NonPositiveStep => formatter.write_str(
                "trajectory step size must be finite with a strictly positive magnitude",
            ),
        }
    }
}

impl core::error::Error for ElementaryEffectsError {}

/// Online Morris elementary-effect screening.
///
/// Feed one elementary-effect vector per trajectory. The report exposes the
/// mean `mu`, the mean absolute `mu_star`, and the standard deviation
/// `sigma` of each parameter's effects: `mu_star` ranks influence, while a
/// large `sigma` marks nonlinear or interaction-driven parameters.
/// `sigma` is the sample standard deviation (denominator `n - 1`).
/// Signed effects reuse checked translated moments; absolute effects reuse the
/// mean-only kernel, without requiring representable raw sums or squares.
#[must_use]
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MorrisScreening<T, const PARAMETERS: usize, const OUTPUTS: usize = 1> {
    count: u64,
    moments: [[CheckedMoments<T>; PARAMETERS]; OUTPUTS],
    absolute_means: [[CheckedMean<T>; PARAMETERS]; OUTPUTS],
}

impl<T: RealField, const PARAMETERS: usize, const OUTPUTS: usize> Default
    for MorrisScreening<T, PARAMETERS, OUTPUTS>
{
    fn default() -> Self {
        Self::new()
    }
}

impl<T: RealField, const PARAMETERS: usize, const OUTPUTS: usize> Sealed
    for MorrisScreening<T, PARAMETERS, OUTPUTS>
{
}

impl<T: RealField, const PARAMETERS: usize, const OUTPUTS: usize>
    MorrisScreening<T, PARAMETERS, OUTPUTS>
{
    /// Construct empty.
    pub fn new() -> Self {
        Self {
            count: 0,
            moments: [[CheckedMoments::new(); PARAMETERS]; OUTPUTS],
            absolute_means: [[CheckedMean::new(); PARAMETERS]; OUTPUTS],
        }
    }

    /// Add one trajectory's elementary effects for every output.
    ///
    /// # Errors
    /// Rejects nonfinite effects, count overflow or unrepresentable moments.
    /// A failed update leaves all outputs and the observation count unchanged.
    pub fn update_outputs(
        &mut self,
        effects: &[[T; PARAMETERS]; OUTPUTS],
    ) -> Result<(), CovarianceError> {
        OnlineEstimator::accumulate(self, effects)
    }

    /// Produce Morris statistics.
    ///
    /// # Errors
    ///
    /// Requires two effects per parameter so `sigma` is defined.
    pub fn report(self) -> Result<MorrisReport<T, PARAMETERS, OUTPUTS>, InsufficientSamples> {
        OnlineEstimator::report(self)
    }
}

impl<T: RealField, const PARAMETERS: usize, const OUTPUTS: usize>
    OnlineEstimator<T, PARAMETERS, OUTPUTS> for MorrisScreening<T, PARAMETERS, OUTPUTS>
{
    type Report = MorrisReport<T, PARAMETERS, OUTPUTS>;
    type UpdateError = CovarianceError;
    type Observation<'a> = &'a [[T; PARAMETERS]; OUTPUTS];
    const MINIMUM_SAMPLES: u64 = 2;

    fn sample_count(&self) -> u64 {
        self.count
    }

    fn accumulate(&mut self, effects: Self::Observation<'_>) -> Result<(), Self::UpdateError> {
        let mut candidate = *self;
        candidate.count = self
            .count
            .checked_add(1)
            .ok_or(CovarianceError::CountOverflow)?;
        for (output, ((moments, absolute_means), effects)) in candidate
            .moments
            .iter_mut()
            .zip(candidate.absolute_means.iter_mut())
            .zip(effects)
            .enumerate()
        {
            for ((moments, absolute_mean), &effect) in moments
                .iter_mut()
                .zip(absolute_means.iter_mut())
                .zip(effects)
            {
                if !effect.is_finite() {
                    return Err(CovarianceError::NonFiniteObservation { coordinate: output });
                }
                moments.update(effect)?;
                absolute_mean.update(effect.abs())?;
            }
        }
        *self = candidate;
        Ok(())
    }

    fn finish(self) -> Self::Report {
        let mut mu = [[T::ZERO; PARAMETERS]; OUTPUTS];
        let mut mu_star = [[T::ZERO; PARAMETERS]; OUTPUTS];
        let mut sigma = [[T::ZERO; PARAMETERS]; OUTPUTS];
        if self.count != 0 {
            for ((((mu_row, mu_star_row), sigma_row), moments), absolute_means) in mu
                .iter_mut()
                .zip(mu_star.iter_mut())
                .zip(sigma.iter_mut())
                .zip(self.moments.iter())
                .zip(self.absolute_means.iter())
            {
                for ((((mu, mu_star), sigma), moments), absolute_mean) in mu_row
                    .iter_mut()
                    .zip(mu_star_row.iter_mut())
                    .zip(sigma_row.iter_mut())
                    .zip(moments.iter())
                    .zip(absolute_means.iter())
                {
                    // Every accepted row updates both accumulators. Only an
                    // empty accumulator can fail these mean queries.
                    *mu = moments.mean().unwrap_or(T::ZERO);
                    *mu_star = absolute_mean.mean().unwrap_or(T::ZERO);
                    // Preserve the zero placeholder for direct, unchecked finish.
                    if self.count >= Self::MINIMUM_SAMPLES {
                        *sigma = moments
                            .standard_deviation::<SampleVariance>()
                            .expect("accepted finite nonnegative sum and at least two effects");
                    }
                }
            }
        }
        MorrisReport::from_moments(self.count, mu, mu_star, sigma)
    }
}

impl<T: RealField, const PARAMETERS: usize> MorrisScreening<T, PARAMETERS, 1> {
    /// Add one scalar-output trajectory's elementary effects.
    ///
    /// # Errors
    /// Rejects invalid effects as described by [`Self::update_outputs`].
    pub fn update(&mut self, effects: &[T; PARAMETERS]) -> Result<(), CovarianceError> {
        self.update_outputs(&[*effects])
    }
}
