//! Constant velocity with independent, identically observed axes.
//!
//! One symmetric block represents I ⊗ P in axis-major order. Sharing a
//! correction across tracks requires identical priors, time steps, variances
//! and observation schedules. Never project a coupled prior onto this model.

#[cfg(feature = "aequitas")]
pub mod si;

use crate::validate_covariance;
use core::fmt;
use eunomia::RealField;
/// Errors returned when constructing or stepping [`ConstantVelocityKalman`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum KalmanError {
    /// An input state, measurement, time step, or parameter is NaN or infinite.
    NonFinite,
    /// The prediction time step `dt` is negative.
    NegativeDt,
    /// A variance or process-noise parameter is negative (or non-positive where required).
    InvalidVariance,
    /// Non-positive or non-finite innovation variance.
    Innovation,
    /// Invalid dimension or non-positive-semidefinite covariance.
    InvalidModel,
    /// The combined predict and correct operation requires positive elapsed time.
    InvalidStep,
}

impl fmt::Display for KalmanError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NonFinite => f.write_str("kalman filter input must be finite"),
            Self::NegativeDt => f.write_str("kalman prediction dt must be non-negative"),
            Self::Innovation => f.write_str("invalid innovation variance"),
            Self::InvalidStep => f.write_str("combined step requires a positive finite interval"),
            Self::InvalidModel => f.write_str("invalid dimension or covariance"),
            Self::InvalidVariance => f.write_str("kalman variance parameter is out of range"),
        }
    }
}

impl core::error::Error for KalmanError {}

/// Noise and initial-uncertainty parameters for [`ConstantVelocityKalman`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ConstantVelocityKalmanConfig<T> {
    /// White-noise acceleration variance `σ_a²` (must be finite and `>= 0`).
    pub q_accel: T,
    /// Initial position variance on each axis (must be finite and `>= 0`).
    pub init_pos_var: T,
    /// Initial velocity variance on each axis (must be finite and `>= 0`).
    pub init_vel_var: T,
}

impl<T: RealField> ConstantVelocityKalmanConfig<T> {
    /// Construct and validate a filter configuration.
    ///
    /// # Errors
    /// Returns [`KalmanError::NonFinite`] or [`KalmanError::InvalidVariance`]
    /// if any parameter is non-finite or negative.
    pub fn try_new(q_accel: T, init_pos_var: T, init_vel_var: T) -> Result<Self, KalmanError> {
        if !q_accel.is_finite() || !init_pos_var.is_finite() || !init_vel_var.is_finite() {
            return Err(KalmanError::NonFinite);
        }
        if q_accel < T::ZERO || init_pos_var < T::ZERO || init_vel_var < T::ZERO {
            return Err(KalmanError::InvalidVariance);
        }
        Ok(Self {
            q_accel,
            init_pos_var,
            init_vel_var,
        })
    }
}

/// One independent track, with D positions and D velocities.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Motion<T, const D: usize> {
    /// Position in each spatial dimension.
    pub position: [T; D],
    /// Velocity in each spatial dimension.
    pub velocity: [T; D],
}

/// Per-axis covariance in position, velocity order.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AxisCovariance<T>([[T; 2]; 2]);

/// A scalar innovation solve reusable for synchronous independent tracks.
#[derive(Debug, Clone, Copy)]
pub struct Correction<T> {
    dt: T,
    gain: [T; 2],
    retained: T,
    posterior: AxisCovariance<T>,
}

/// A single-track filter. For a synchronized batch, prepare one
/// [correction](AxisCovariance::step) and apply it to each [motion](Motion).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ConstantVelocityKalman<T: RealField, const D: usize> {
    /// Current mean.
    motion: Motion<T, D>,
    /// Same covariance for each of the D independent axes.
    covariance: AxisCovariance<T>,
    q_accel: T,
}

fn variance<T: RealField>(value: T) -> Result<(), KalmanError> {
    if value.is_finite() && value >= T::ZERO {
        Ok(())
    } else {
        Err(KalmanError::InvalidVariance)
    }
}

struct Prediction<T> {
    half: T,
    velocity_noise: T,
    prior: [[T; 2]; 2],
}

fn check_transition<T: RealField>(dt: T, acceleration: T) -> Result<(), KalmanError> {
    if !dt.is_finite() || dt <= T::ZERO {
        return Err(KalmanError::InvalidStep);
    }
    variance(acceleration)
}

impl<T: RealField> AxisCovariance<T> {
    fn predict_block(self, dt: T, acceleration: T) -> Result<Prediction<T>, KalmanError> {
        let half = dt / (T::ONE + T::ONE);
        // Γ = dt [dt/2, 1]ᵀ. Factor out dt² before forming ΓΓᵀ.
        let velocity_noise = acceleration * dt * dt;
        let cross = velocity_noise * half;
        let [[pp, pv], [_, vv]] = self.0;
        let position_velocity = pv + dt * vv;
        let off = position_velocity + cross;
        let prior = [
            [pp + dt * pv + position_velocity * dt + cross * half, off],
            [off, vv + velocity_noise],
        ];
        if !prior.as_flattened().iter().all(|v| v.is_finite()) {
            return Err(KalmanError::NonFinite);
        }
        Ok(Prediction {
            half,
            velocity_noise,
            prior,
        })
    }

    /// Construct from an exactly symmetric positive semidefinite block.
    ///
    /// # Errors
    /// Rejects invalid covariances using [Tyche's validator](validate_covariance).
    pub fn new(rows: [[T; 2]; 2]) -> Result<Self, KalmanError> {
        let _ = validate_covariance(&rows).map_err(|_| KalmanError::InvalidModel)?;
        Ok(Self(rows))
    }

    /// Read the position and velocity covariance.
    #[must_use]
    pub fn rows(&self) -> &[[T; 2]; 2] {
        &self.0
    }

    /// Prepare a prediction and a position correction. Both noise inputs
    /// are **variances**. Acceleration is constant over each discrete step.
    ///
    /// # Errors
    /// Rejects invalid time, variances, arithmetic or singular innovations.
    pub fn step(
        self,
        dt: T,
        acceleration: T,
        observation: T,
    ) -> Result<Correction<T>, KalmanError> {
        check_transition(dt, acceleration)?;
        self.prepare(dt, acceleration, observation)
    }

    /// Observe at the current epoch, without a time transition.
    ///
    /// # Errors
    /// Rejects invalid variance, arithmetic or a singular innovation.
    pub fn observe(self, observation: T) -> Result<Correction<T>, KalmanError> {
        self.prepare(T::ZERO, T::ZERO, observation)
    }

    fn prepare(self, dt: T, acceleration: T, observation: T) -> Result<Correction<T>, KalmanError> {
        variance(observation)?;
        let Prediction {
            half,
            velocity_noise,
            prior,
        } = self.predict_block(dt, acceleration)?;
        let innovation = prior[0][0] + observation;
        if !innovation.is_finite() || innovation <= T::ZERO {
            return Err(KalmanError::Innovation);
        }
        // Solve S Kᵀ = H P directly. R/S retains the small complement
        // when the position gain rounds to one.
        let position = prior[0][0] / innovation;
        let velocity = prior[1][0] / innovation;
        let retained = observation / innovation;
        // Joseph form A P⁻ Aᵀ + K R Kᵀ, A = I - K H. Apply A to F
        // and Γ separately to avoid subtracting large Q terms from P⁻.
        // AF has rows [retained, retained*dt] and [-velocity, 1-velocity*dt].
        let [[pos_var, cross], [_, vel_var]] = self.0;
        let u = retained * dt;
        let w = T::ONE - velocity * dt;
        let first = retained * pos_var + u * cross;
        let second = retained * cross + u * vel_var;
        let projected_position = first * retained + second * u;
        let projected_cross = second * w - first * velocity;
        let projected_velocity =
            (w * vel_var - velocity * cross) * w - (w * cross - velocity * pos_var) * velocity;
        let x = retained * half;
        let v = T::ONE - velocity * half;
        let pp = projected_position + velocity_noise * x * x + observation * position * position;
        let pv = projected_cross + velocity_noise * x * v + observation * position * velocity;
        let vv = projected_velocity + velocity_noise * v * v + observation * velocity * velocity;
        let posterior = Self::new([[pp, pv], [pv, vv]])?;
        Ok(Correction {
            dt,
            gain: [position, velocity],
            retained,
            posterior,
        })
    }
}

impl<T: RealField> Correction<T> {
    // Keep both public representations out of the scalar arithmetic. In particular,
    // a metric update need not materialize a second pair of D-element arrays.
    #[inline]
    fn correct_axis(
        &self,
        prior_position: T,
        prior_velocity: T,
        value: T,
    ) -> Result<(T, T), KalmanError> {
        let prediction = prior_position + self.dt * prior_velocity;
        let residual = value - prediction;
        let position = if self.gain[0] > self.retained {
            value - self.retained * residual
        } else {
            prediction + self.gain[0] * residual
        };
        let velocity = prior_velocity + self.gain[1] * residual;
        if !position.is_finite() || !velocity.is_finite() {
            return Err(KalmanError::NonFinite);
        }
        Ok((position, velocity))
    }

    /// Covariance to commit after all tracks have succeeded.
    #[must_use]
    pub fn posterior(&self) -> AxisCovariance<T> {
        self.posterior
    }

    /// Predict and correct one mean, without changing its prior.
    ///
    /// # Errors
    /// Rejects zero dimensions or non-finite inputs or results.
    pub fn apply<const D: usize>(
        &self,
        mut state: Motion<T, D>,
        measurement: [T; D],
    ) -> Result<Motion<T, D>, KalmanError> {
        if D == 0 {
            return Err(KalmanError::InvalidModel);
        }
        for (axis, value) in measurement.into_iter().enumerate() {
            let (position, velocity) =
                self.correct_axis(state.position[axis], state.velocity[axis], value)?;
            state.position[axis] = position;
            state.velocity[axis] = velocity;
        }
        Ok(state)
    }
}

impl<T: RealField, const D: usize> ConstantVelocityKalman<T, D> {
    /// Construct a new filter initialized at `(init_pos, init_vel)`.
    ///
    /// # Errors
    /// Returns [`KalmanError::NonFinite`] if any initial coordinate or config
    /// parameter is non-finite, or [`KalmanError::InvalidVariance`] if any
    /// variance is negative.
    pub fn try_new(
        init_pos: [T; D],
        init_vel: [T; D],
        cfg: ConstantVelocityKalmanConfig<T>,
    ) -> Result<Self, KalmanError> {
        let cfg =
            ConstantVelocityKalmanConfig::try_new(cfg.q_accel, cfg.init_pos_var, cfg.init_vel_var)?;
        if init_pos
            .iter()
            .chain(init_vel.iter())
            .any(|v| !v.is_finite())
        {
            return Err(KalmanError::NonFinite);
        }
        if D == 0 {
            return Err(KalmanError::InvalidModel);
        }
        Ok(Self {
            motion: Motion {
                position: init_pos,
                velocity: init_vel,
            },
            covariance: AxisCovariance::new([
                [cfg.init_pos_var, T::ZERO],
                [T::ZERO, cfg.init_vel_var],
            ])?,
            q_accel: cfg.q_accel,
        })
    }

    /// Advance without measurement. Zero elapsed time leaves the filter unchanged.
    ///
    /// # Errors
    /// Rejects negative or non-finite intervals and arithmetic failures.
    pub fn predict(&mut self, dt: T) -> Result<(), KalmanError> {
        if !dt.is_finite() {
            return Err(KalmanError::NonFinite);
        }
        if dt < T::ZERO {
            return Err(KalmanError::NegativeDt);
        }
        if dt == T::ZERO {
            return Ok(());
        }
        let mut motion = self.motion;
        for (p, v) in motion.position.iter_mut().zip(motion.velocity) {
            *p += dt * v;
            if !p.is_finite() {
                return Err(KalmanError::NonFinite);
            }
        }
        self.covariance =
            AxisCovariance::new(self.covariance.predict_block(dt, self.q_accel)?.prior)?;
        self.motion = motion;
        Ok(())
    }

    /// Correct with a positive isotropic position variance.
    ///
    /// # Errors
    /// Rejects non-finite or nonpositive variance, bad measurements or arithmetic failures.
    pub fn update_position(&mut self, z: [T; D], r_var: T) -> Result<(), KalmanError> {
        if !r_var.is_finite() {
            return Err(KalmanError::NonFinite);
        }
        if r_var <= T::ZERO {
            return Err(KalmanError::InvalidVariance);
        }
        self.commit(self.covariance.observe(r_var)?, z)
    }

    /// Predict over a positive interval and correct atomically. An exact observation
    /// (zero variance) is supported when the innovation is nonsingular.
    ///
    /// # Errors
    /// Rejects invalid model inputs or arithmetic failures, leaving the prior intact.
    pub fn step(&mut self, dt: T, measurement: [T; D], observation: T) -> Result<(), KalmanError> {
        self.commit(
            self.covariance.step(dt, self.q_accel, observation)?,
            measurement,
        )
    }

    fn commit(
        &mut self,
        correction: Correction<T>,
        measurement: [T; D],
    ) -> Result<(), KalmanError> {
        self.motion = correction.apply(self.motion, measurement)?;
        self.covariance = correction.posterior();
        Ok(())
    }

    /// Shared block for any axis of this isotropic filter.
    #[must_use]
    pub const fn covariance(&self) -> AxisCovariance<T> {
        self.covariance
    }

    /// Borrow the current position estimate.
    #[must_use]
    pub const fn position(&self) -> &[T; D] {
        &self.motion.position
    }

    /// Borrow the current velocity estimate.
    #[must_use]
    pub const fn velocity(&self) -> &[T; D] {
        &self.motion.velocity
    }

    /// Per-axis marginal position variances.
    #[must_use]
    pub fn position_variance(&self) -> [T; D] {
        [self.covariance.0[0][0]; D]
    }

    /// Per-axis marginal velocity variances.
    #[must_use]
    pub fn velocity_variance(&self) -> [T; D] {
        [self.covariance.0[1][1]; D]
    }

    /// Return the 2×2 position–velocity covariance for `axis`.
    #[must_use]
    pub fn axis_covariance(&self, axis: usize) -> Option<[[T; 2]; 2]> {
        (axis < D).then_some(self.covariance.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tracks_constant_velocity_3d_f64_and_preserves_psd() {
        let cfg = ConstantVelocityKalmanConfig::try_new(0.01_f64, 1.0, 1.0).ok();
        assert!(cfg.is_some());
        let Some(cfg) = cfg else { return };
        let Ok(mut kf) = ConstantVelocityKalman::<f64, 3>::try_new([0.0, 0.0, 0.0], [0.0; 3], cfg)
        else {
            panic!("valid initial state");
        };
        let dt = 0.1_f64;
        let vel_gt = [1.5_f64, -0.8, 0.4];
        for step in 1..=60 {
            assert!(kf.predict(dt).is_ok());
            let t = f64::from(step) * dt;
            let z = [vel_gt[0] * t, vel_gt[1] * t, vel_gt[2] * t];
            assert!(kf.update_position(z, 0.04).is_ok());
            for axis in 0..3 {
                let c = kf.axis_covariance(axis).unwrap_or([[0.0; 2]; 2]);
                assert!((c[0][1] - c[1][0]).abs() < 1e-15);
                assert!(c[0][0] >= 0.0 && c[1][1] >= 0.0);
                let det = c[0][0] * c[1][1] - c[0][1] * c[1][0];
                assert!(det >= -1e-15);
            }
        }
        let t_end = 6.0_f64;
        for (axis, &v_gt) in vel_gt.iter().enumerate() {
            assert!((kf.position()[axis] - v_gt * t_end).abs() < 0.05);
            assert!((kf.velocity()[axis] - v_gt).abs() < 0.05);
        }
    }

    #[test]
    fn supports_f32_and_dimensions_1_2_3_and_rejects_invalid_inputs() {
        let Ok(cfg32) = ConstantVelocityKalmanConfig::try_new(0.1_f32, 1.0, 1.0) else {
            panic!("valid f32 config");
        };
        let Ok(mut kf1) = ConstantVelocityKalman::<f32, 1>::try_new([0.0], [1.0], cfg32) else {
            panic!("valid 1D");
        };
        assert!(kf1.predict(0.5).is_ok());
        assert!((kf1.position()[0] - 0.5_f32).abs() < 1e-6);
        assert_eq!(kf1.predict(-0.1), Err(KalmanError::NegativeDt));
        assert_eq!(kf1.predict(f32::NAN), Err(KalmanError::NonFinite));
        assert_eq!(
            kf1.update_position([0.5], 0.0),
            Err(KalmanError::InvalidVariance)
        );
        assert_eq!(
            kf1.update_position([f32::INFINITY], 1.0),
            Err(KalmanError::NonFinite)
        );

        let Ok(mut kf2) = ConstantVelocityKalman::<f32, 2>::try_new([1.0, 2.0], [0.0, 0.0], cfg32)
        else {
            panic!("valid 2D");
        };
        assert!(kf2.predict(0.0).is_ok());
        assert!(kf2.update_position([1.0, 2.0], 0.5).is_ok());
        assert!(kf2.position_variance()[0] < 1.0);
        assert!(kf2.velocity_variance()[0] <= 1.0);
        assert!(ConstantVelocityKalmanConfig::try_new(-1.0_f64, 1.0, 1.0).is_err());
    }
}
