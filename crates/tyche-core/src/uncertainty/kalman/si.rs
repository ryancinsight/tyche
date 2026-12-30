//! SI tracking. Only this boundary strips units. Nonmetric tracks use the parent module.
//! Both interfaces share the same factorized Joseph update and validation.
//!
//! A standard deviation is not an observation variance.
//! ```compile_fail,E0308
//! use tyche_core::uncertainty::kalman::si::{AxisCovariance, Length};
//! fn bad(p: AxisCovariance<f64>, sigma: Length<f64>) { let _ = p.observe(sigma); }
//! ```
//! Position and velocity cannot be exchanged.
//! ```compile_fail,E0308
//! use tyche_core::uncertainty::kalman::si::{Motion, Position, Velocity};
//! fn bad(p: Position<f64>, v: Velocity<f64>) {
//!     let _ = Motion::<f64, 1> { position: [v], velocity: [p] };
//! }
//! ```
//! Acceleration and velocity variances differ even though both are squared.
//! ```compile_fail,E0308
//! use tyche_core::uncertainty::kalman::si::*;
//! fn bad(q: AccelerationVariance<f64>, r: Area<f64>, v: VelocityVariance<f64>) {
//!     let _ = Config::<f64>::try_new(v, r, q);
//! }
//! ```

use super::KalmanError;
use crate::uncertainty::kalman as raw;
pub use aequitas::systems::si::quantities::{
    Acceleration, Area, Dimensionless, Length, Position, Time, Velocity,
};
use aequitas::{Quantity, dimension::MultiplyDimension, systems::si::dimensions as dim};
use eunomia::RealField;

/// Discrete acceleration variance, m²/s⁴.
pub type AccelerationVariance<T> =
    Quantity<T, <dim::Acceleration as MultiplyDimension<dim::Acceleration>>::Output>;
/// Velocity variance, m²/s².
pub type VelocityVariance<T> =
    Quantity<T, <dim::Velocity as MultiplyDimension<dim::Velocity>>::Output>;
/// Position–velocity covariance, m²/s.
pub type CrossCovariance<T> =
    Quantity<T, <dim::Length as MultiplyDimension<dim::Velocity>>::Output>;

/// Convert one standard deviation per observation schedule, before entering a batch.
///
/// # Errors
/// Rejects negative or nonfinite sigma and overflow or underflow to zero.
pub fn observation_variance<T: RealField>(sigma: Length<T>) -> Result<Area<T>, KalmanError> {
    let variance: Area<T> = sigma * sigma;
    let s = sigma.into_base();
    let r = variance.into_base();
    if !s.is_finite() || !r.is_finite() {
        return Err(KalmanError::NonFinite);
    }
    if s < T::ZERO || (s > T::ZERO && r == T::ZERO) {
        return Err(KalmanError::InvalidVariance);
    }
    Ok(variance)
}

/// Absolute positions in a common reference frame and their velocities.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Motion<T, const D: usize> {
    /// Absolute coordinates.
    pub position: [Position<T>; D],
    /// Rates of change.
    pub velocity: [Velocity<T>; D],
}

/// Validated initial model.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Config<T>(raw::ConstantVelocityKalmanConfig<T>);

impl<T: RealField> Config<T> {
    /// Build an independent, isotropic prior.
    ///
    /// # Errors
    /// Rejects negative or nonfinite variances.
    pub fn try_new(
        acceleration: AccelerationVariance<T>,
        position: Area<T>,
        velocity: VelocityVariance<T>,
    ) -> Result<Self, KalmanError> {
        raw::ConstantVelocityKalmanConfig::try_new(
            acceleration.into_base(),
            position.into_base(),
            velocity.into_base(),
        )
        .map(Self)
    }
}

/// Symmetric position and velocity covariance, shared across synchronous axes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AxisCovariance<T>(raw::AxisCovariance<T>);

impl<T: RealField> AxisCovariance<T> {
    /// Construct a symmetric block.
    ///
    /// # Errors
    /// Rejects nonfinite or non-positive-semidefinite covariance.
    pub fn new(
        position: Area<T>,
        cross: CrossCovariance<T>,
        velocity: VelocityVariance<T>,
    ) -> Result<Self, KalmanError> {
        let c = cross.into_base();
        raw::AxisCovariance::new([[position.into_base(), c], [c, velocity.into_base()]]).map(Self)
    }

    /// Position variance.
    #[must_use]
    pub fn position(self) -> Area<T> {
        Area::from_base(self.0.rows()[0][0])
    }
    /// Cross covariance.
    #[must_use]
    pub fn cross(self) -> CrossCovariance<T> {
        CrossCovariance::from_base(self.0.rows()[0][1])
    }
    /// Velocity variance.
    #[must_use]
    pub fn velocity(self) -> VelocityVariance<T> {
        VelocityVariance::from_base(self.0.rows()[1][1])
    }

    /// Observe at the prior epoch.
    ///
    /// # Errors
    /// Rejects invalid noise, singular innovations and arithmetic failure.
    pub fn observe(self, variance: Area<T>) -> Result<Correction<T>, KalmanError> {
        self.0.observe(variance.into_base()).map(Correction)
    }

    /// Prepare one transition for all tracks with the same prior and noise.
    ///
    /// # Errors
    /// Requires positive elapsed time, valid variances and a nonsingular update.
    pub fn step(
        self,
        dt: Time<T>,
        acceleration: AccelerationVariance<T>,
        observation: Area<T>,
    ) -> Result<Correction<T>, KalmanError> {
        self.0
            .step(
                dt.into_base(),
                acceleration.into_base(),
                observation.into_base(),
            )
            .map(Correction)
    }
}

/// Reusable gain and posterior. Commit only after the entire batch succeeds.
#[derive(Debug, Clone, Copy)]
pub struct Correction<T>(raw::Correction<T>);

impl<T: RealField> Correction<T> {
    /// Updated covariance.
    #[must_use]
    pub fn posterior(&self) -> AxisCovariance<T> {
        AxisCovariance(self.0.posterior())
    }

    /// Apply to one track without mutating the prior.
    ///
    /// # Errors
    /// Rejects zero dimensions and nonfinite inputs or results.
    #[inline]
    pub fn apply<const D: usize>(
        &self,
        mut prior: Motion<T, D>,
        observation: [Position<T>; D],
    ) -> Result<Motion<T, D>, KalmanError> {
        if D == 0 {
            return Err(KalmanError::InvalidModel);
        }
        for (axis, value) in observation.into_iter().enumerate() {
            let (position, velocity) = self.0.correct_axis(
                prior.position[axis].into_base(),
                prior.velocity[axis].into_base(),
                value.into_base(),
            )?;
            prior.position[axis] = Position::from_base(position);
            prior.velocity[axis] = Velocity::from_base(velocity);
        }
        Ok(prior)
    }
}

/// A single metric track. No clock is stored in the numerical provider.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Filter<T: RealField, const D: usize>(raw::ConstantVelocityKalman<T, D>);

impl<T: RealField, const D: usize> Filter<T, D> {
    /// Initialize a track.
    ///
    /// # Errors
    /// Rejects zero dimensions, invalid state or invalid prior.
    pub fn try_new(initial: Motion<T, D>, config: Config<T>) -> Result<Self, KalmanError> {
        raw::ConstantVelocityKalman::try_new(
            initial.position.map(Quantity::into_base),
            initial.velocity.map(Quantity::into_base),
            config.0,
        )
        .map(Self)
    }

    /// Advance without observing.
    ///
    /// # Errors
    /// Rejects invalid intervals or arithmetic failures.
    pub fn predict(&mut self, dt: Time<T>) -> Result<(), KalmanError> {
        self.0.predict(dt.into_base())
    }

    /// Correct at the current epoch.
    ///
    /// # Errors
    /// Requires positive variance and a finite, nonsingular update.
    pub fn update_position(
        &mut self,
        position: [Position<T>; D],
        variance: Area<T>,
    ) -> Result<(), KalmanError> {
        self.0
            .update_position(position.map(Quantity::into_base), variance.into_base())
    }

    /// Advance and correct atomically. Exact measurements are allowed.
    ///
    /// # Errors
    /// Requires positive elapsed time, finite coordinates and valid innovation.
    pub fn step(
        &mut self,
        dt: Time<T>,
        position: [Position<T>; D],
        variance: Area<T>,
    ) -> Result<(), KalmanError> {
        self.0.step(
            dt.into_base(),
            position.map(Quantity::into_base),
            variance.into_base(),
        )
    }

    /// Current mean.
    #[must_use]
    pub fn motion(&self) -> Motion<T, D> {
        Motion {
            position: self.0.position().map(Position::from_base),
            velocity: self.0.velocity().map(Velocity::from_base),
        }
    }

    /// Common block for each axis.
    #[must_use]
    pub fn covariance(&self) -> AxisCovariance<T> {
        AxisCovariance(self.0.covariance())
    }
}
