//! Stack-allocated, `no_std` constant-velocity linear Gaussian Kalman filter.
//!
//! Each coordinate axis carries an independent 2×2 position–velocity state
//! `[p, v]` and symmetric covariance matrix `[[p_pp, p_pv], [p_vp, p_vv]]`,
//! avoiding `generic_const_exprs` and heap allocation.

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
}

impl fmt::Display for KalmanError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NonFinite => f.write_str("kalman filter input must be finite"),
            Self::NegativeDt => f.write_str("kalman prediction dt must be non-negative"),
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

/// Constant-velocity linear Kalman filter over `D` decoupled spatial axes.
///
/// Uses discrete white-noise-acceleration process noise `Q(dt)` during
/// [`predict`](Self::predict) and the numerically stable Joseph-form
/// covariance update during [`update_position`](Self::update_position).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ConstantVelocityKalman<T: RealField, const D: usize> {
    pos: [T; D],
    vel: [T; D],
    cov: [[[T; 2]; 2]; D],
    q_accel: T,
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
        let axis_cov = [[cfg.init_pos_var, T::ZERO], [T::ZERO, cfg.init_vel_var]];
        Ok(Self {
            pos: init_pos,
            vel: init_vel,
            cov: [axis_cov; D],
            q_accel: cfg.q_accel,
        })
    }

    /// Propagate state and covariance forward by `dt >= 0`.
    ///
    /// Applies `F = [[1, dt], [0, 1]]` and discrete white-noise acceleration
    /// covariance `Q = q_accel * [[dt⁴/4, dt³/2], [dt³/2, dt²]]`.
    ///
    /// # Errors
    /// Returns [`KalmanError::NonFinite`] if `dt` is non-finite or
    /// [`KalmanError::NegativeDt`] if `dt < 0`.
    pub fn predict(&mut self, dt: T) -> Result<(), KalmanError> {
        if !dt.is_finite() {
            return Err(KalmanError::NonFinite);
        }
        if dt < T::ZERO {
            return Err(KalmanError::NegativeDt);
        }
        let dt2 = dt * dt;
        let dt3 = dt2 * dt;
        let dt4 = dt2 * dt2;
        let half = T::from_f64(0.5);
        let quarter = T::from_f64(0.25);
        let q_pos = self.q_accel * dt4 * quarter;
        let q_cross = self.q_accel * dt3 * half;
        let q_vel = self.q_accel * dt2;

        for axis in 0..D {
            self.pos[axis] += self.vel[axis] * dt;
            let p00 = self.cov[axis][0][0];
            let p01 = self.cov[axis][0][1];
            let p10 = self.cov[axis][1][0];
            let p11 = self.cov[axis][1][1];

            let np00 = p00 + dt * (p01 + p10) + dt2 * p11 + q_pos;
            let np01 = p01 + dt * p11 + q_cross;
            let np10 = p10 + dt * p11 + q_cross;
            let sym_off = half * (np01 + np10);
            let np11 = p11 + q_vel;
            self.cov[axis] = [[np00, sym_off], [sym_off, np11]];
        }
        Ok(())
    }

    /// Assimilate a position observation `z` with isotropic variance `r_var > 0`
    /// using the Joseph-form covariance update.
    ///
    /// # Errors
    /// Returns [`KalmanError::NonFinite`] if `r_var` or any element of `z` is
    /// non-finite, or [`KalmanError::InvalidVariance`] if `r_var <= 0`.
    pub fn update_position(&mut self, z: [T; D], r_var: T) -> Result<(), KalmanError> {
        if !r_var.is_finite() || z.iter().any(|v| !v.is_finite()) {
            return Err(KalmanError::NonFinite);
        }
        if r_var <= T::ZERO {
            return Err(KalmanError::InvalidVariance);
        }
        let half = T::from_f64(0.5);
        for (axis, &obs) in z.iter().enumerate() {
            let p00 = self.cov[axis][0][0];
            let p01 = self.cov[axis][0][1];
            let p11 = self.cov[axis][1][1];
            let s = p00 + r_var;
            let k0 = p00 / s;
            let k1 = p01 / s;
            let innov = obs - self.pos[axis];
            self.pos[axis] += k0 * innov;
            self.vel[axis] += k1 * innov;

            // Joseph form: (I - K H) P (I - K H)ᵀ + K R Kᵀ with H = [1, 0].
            let a00 = T::ONE - k0;
            let a10 = -k1;
            // M = (I - K H) P
            let m00 = a00 * p00;
            let m01 = a00 * p01;
            let m10 = a10 * p00 + p01;
            let m11 = a10 * p01 + p11;
            // M (I - K H)ᵀ + K r_var Kᵀ
            let np00 = m00 * a00 + k0 * k0 * r_var;
            let np01 = m00 * a10 + m01 + k0 * k1 * r_var;
            let np10 = m10 * a00 + k1 * k0 * r_var;
            let np11 = m10 * a10 + m11 + k1 * k1 * r_var;
            let sym_off = half * (np01 + np10);
            self.cov[axis] = [[np00.max(T::ZERO), sym_off], [sym_off, np11.max(T::ZERO)]];
        }
        Ok(())
    }

    /// Borrow the current position estimate.
    #[must_use]
    pub const fn position(&self) -> &[T; D] {
        &self.pos
    }

    /// Borrow the current velocity estimate.
    #[must_use]
    pub const fn velocity(&self) -> &[T; D] {
        &self.vel
    }

    /// Per-axis marginal position variances.
    #[must_use]
    pub fn position_variance(&self) -> [T; D] {
        core::array::from_fn(|axis| self.cov[axis][0][0])
    }

    /// Per-axis marginal velocity variances.
    #[must_use]
    pub fn velocity_variance(&self) -> [T; D] {
        core::array::from_fn(|axis| self.cov[axis][1][1])
    }

    /// Return the 2×2 position–velocity covariance for `axis`.
    #[must_use]
    pub fn axis_covariance(&self, axis: usize) -> Option<[[T; 2]; 2]> {
        self.cov.get(axis).copied()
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
