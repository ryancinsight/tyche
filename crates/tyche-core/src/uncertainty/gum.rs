//! First-order measurement uncertainty and marginal coverage (JCGM 100:2008).
//!
//! Supply a Jacobian at the estimate. Column i has units output/input i.
//! Standardizing each input gives signed effects B = J diag(u), so the
//! propagated covariance is B R Bᵀ with a dimensionless correlation R.
//! Each effect is rounded once before contraction. Choose scales where
//! effects and output variances are representable. Use the optional
//! Aequitas interface for compile-time checking of mixed-unit derivatives.
//!
//! A small derivative can hide curvature. Check the linear approximation
//! across the input spread and establish approximate output normality before
//! using a t interval (§6, Annex G). Coverage is approximate, per output,
//! and excludes unmodelled bias. Zero variance cannot justify coverage.

use super::{
    PropagationError, VarianceBudget,
    propagation::{Validated, gram_pairs},
};
use core::fmt;
use eunomia::{NumericElement, RealField};

/// How the component was evaluated, irrespective of its distribution.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Evaluation {
    /// Statistical analysis of observations.
    TypeA,
    /// Other evidence, e.g. a calibration certificate.
    TypeB,
}

/// Reliability of a standard uncertainty. Type B does not imply infinity.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Degrees {
    /// Positive normal binary64 value, including fractional estimates.
    Finite(f64),
    /// The variance is treated as known.
    Infinite,
    /// Insufficient evidence to assign degrees of freedom.
    Unknown,
}

/// One named input. Validation occurs when the model is evaluated.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Source<'a, Q> {
    /// Unique, nonblank case-sensitive identifier.
    pub id: &'a str,
    /// Standard deviation in the input's units, before sensitivity weighting.
    pub standard: Q,
    /// Basis of evaluation.
    pub evaluation: Evaluation,
    /// Reliability of the variance estimate.
    pub degrees: Degrees,
}

/// Explicit statistical assumptions. Every matrix is a correlation matrix
/// in source order, including a unit diagonal even for inactive inputs.
#[derive(Clone, Copy, Debug)]
pub enum Dependence<'a, T, const N: usize> {
    /// Independent inputs and independent variance estimates (G.2b).
    /// A diagonal covariance alone does not establish this.
    Independent,
    /// General dependence. Signed budgets and covariance only.
    Correlated(&'a [[T; N]; N]),
    /// The entire covariance, including the correlations, is known.
    /// Requires infinite degrees on all inputs.
    Known(&'a [[T; N]; N]),
    /// All inputs are means of the same n independent paired observations
    /// of a jointly normal vector. The linear contrast is a scalar sample
    /// mean, so its sample variance has n−1 degrees (G.3). Use the sample
    /// correlations, standard errors and fixed or locally fixed derivatives.
    /// Matching marginal degrees alone cannot establish this model.
    JointSample {
        /// Sample correlations of paired observations.
        correlation: &'a [[T; N]; N],
        /// Number n of complete observations (no pairwise deletion).
        observations: u32,
    },
}

/// A model error or a reason an output cannot be expanded.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum GumError {
    /// Existing covariance or budget diagnostic.
    Propagation(PropagationError),
    /// Blank or repeated source identifier.
    Identifier(usize),
    /// Negative or nonfinite standard uncertainty.
    Standard(usize),
    /// Invalid finite degrees of freedom.
    Degrees(usize),
    /// Invalid coefficient or non-unit diagonal.
    Correlation(usize, usize),
    /// Source metadata or rank contradicts the selected model.
    InconsistentModel,
    /// Dependence of variance estimates has no specified model.
    UnmodelledDependence,
    /// An active independent input lacks degrees of freedom.
    UnknownDegrees(usize),
    /// The first-order variance vanishes.
    ZeroVariance,
    /// A coverage probability must lie strictly between zero and one.
    Probability,
    /// A statistic or interval cannot be represented reliably at this scale.
    Range,
}

impl From<PropagationError> for GumError {
    fn from(value: PropagationError) -> Self {
        Self::Propagation(value)
    }
}
impl fmt::Display for GumError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Propagation(e) => e.fmt(f),
            Self::Identifier(i) => write!(f, "blank or duplicate source ID at {i}"),
            Self::Standard(i) => write!(f, "invalid standard uncertainty at {i}"),
            Self::Degrees(i) => write!(f, "invalid degrees of freedom at {i}"),
            Self::Correlation(i, j) => write!(f, "invalid correlation at ({i}, {j})"),
            Self::InconsistentModel => f.write_str("inconsistent covariance model"),
            Self::UnmodelledDependence => f.write_str("variance dependence unspecified"),
            Self::UnknownDegrees(i) => write!(f, "unknown degrees of freedom at {i}"),
            Self::ZeroVariance => f.write_str("zero first-order variance"),
            Self::Probability => f.write_str("coverage probability outside (0, 1)"),
            Self::Range => f.write_str("measurement statistic outside reliable range"),
        }
    }
}
impl core::error::Error for GumError {}

/// One marginal result. A refusal to expand preserves the standard uncertainty.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Combined<Q> {
    standard: Q,
    degrees: Result<Degrees, GumError>,
}
impl<Q: Copy> Combined<Q> {
    /// Combined standard uncertainty in output units.
    #[must_use]
    pub fn standard(&self) -> Q {
        self.standard
    }
    /// Effective degrees for this output.
    ///
    /// # Errors
    /// Unspecified dependence, active unknown degrees, zero variance or range loss.
    pub fn degrees(&self) -> Result<Degrees, GumError> {
        self.degrees
    }
}

/// Joint first-order covariance and individual standard uncertainties.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Report<T, const M: usize> {
    /// Entry (a,b) has units of output a times output b.
    pub covariance: [[T; M]; M],
    /// Statistics in Jacobian row order.
    pub outputs: [Combined<T>; M],
}

/// A validated, immutable view for repeated calibrations. It borrows the
/// names, uncertainties and correlation matrix. Changing any of them
/// requires creating a new view. No allocation or global state.
#[derive(Debug, Clone, Copy)]
pub struct Prepared<'a, 'r, T, const N: usize> {
    sources: &'a [Source<'a, T>; N],
    correlation: Option<Validated<'r, T, N>>,
    rule: Rule,
}

#[derive(Debug, Clone, Copy)]
enum Rule {
    Independent,
    General,
    Known,
    Paired(u32),
}

impl<'a, 'r, T: RealField, const N: usize> Prepared<'a, 'r, T, N> {
    /// Check names, uncertainty metadata, dependence, PSD and rank once.
    ///
    /// # Errors
    /// Rejects empty or inconsistent models and invalid covariance.
    pub fn new(
        sources: &'a [Source<'a, T>; N],
        model: Dependence<'r, T, N>,
    ) -> Result<Self, GumError> {
        if N == 0 {
            return Err(PropagationError::EmptyDimension.into());
        }
        for (i, s) in sources.iter().enumerate() {
            if s.id.trim().is_empty() || sources[..i].iter().any(|prior| prior.id == s.id) {
                return Err(GumError::Identifier(i));
            }
            if !s.standard.is_finite() || s.standard < T::ZERO {
                return Err(GumError::Standard(i));
            }
            if let Degrees::Finite(nu) = s.degrees
                && !(nu > 0.0 && nu.is_normal())
            {
                return Err(GumError::Degrees(i));
            }
        }
        let (r, rule) = match model {
            Dependence::Independent => {
                return Ok(Self {
                    sources,
                    correlation: None,
                    rule: Rule::Independent,
                });
            }
            Dependence::Correlated(r) => (r, Rule::General),
            Dependence::Known(r) => {
                if sources.iter().any(|s| s.degrees != Degrees::Infinite) {
                    return Err(GumError::InconsistentModel);
                }
                (r, Rule::Known)
            }
            Dependence::JointSample {
                correlation,
                observations,
            } => {
                if observations < 2
                    || sources.iter().any(|s| {
                        s.evaluation != Evaluation::TypeA
                            || s.degrees != Degrees::Finite(f64::from(observations - 1))
                    })
                {
                    return Err(GumError::InconsistentModel);
                }
                (correlation, Rule::Paired(observations))
            }
        };
        for (i, row) in r.iter().enumerate() {
            for (j, &x) in row.iter().enumerate() {
                if !x.is_finite() || x.abs() > T::ONE || (i == j && x != T::ONE) {
                    return Err(GumError::Correlation(i, j));
                }
            }
        }
        let (matrix, rank) = Validated::new(r)?;
        if let Rule::Paired(observations) = rule
            && let Ok(n) = usize::try_from(observations)
            && rank.rank() >= n
        {
            return Err(GumError::InconsistentModel);
        }
        Ok(Self {
            sources,
            correlation: Some(matrix),
            rule,
        })
    }
}

fn effects<T: RealField, const N: usize>(
    sources: &[Source<'_, T>; N],
    row: &[T; N],
) -> Result<[T; N], GumError> {
    let mut b = [T::ZERO; N];
    for ((slot, s), &g) in b.iter_mut().zip(sources).zip(row) {
        if !g.is_finite() {
            return Err(PropagationError::NonFinite.into());
        }
        *slot = g * s.standard;
        if !slot.is_finite() || (*slot == T::ZERO && g != T::ZERO && s.standard != T::ZERO) {
            return Err(GumError::Range);
        }
    }
    Ok(b)
}

// G.2b in normalized form avoids fourth powers of dimensional quantities.
fn effective<T: RealField, const N: usize>(
    sources: &[Source<'_, T>; N],
    model: Rule,
    b: &[T; N],
    u: T,
) -> Result<Degrees, GumError> {
    if u == T::ZERO {
        return Err(GumError::ZeroVariance);
    }
    match model {
        Rule::General => return Err(GumError::UnmodelledDependence),
        Rule::Paired(observations) => {
            return Ok(Degrees::Finite(f64::from(observations - 1)));
        }
        Rule::Known => return Ok(Degrees::Infinite),
        Rule::Independent => {}
    }
    let mut finite = false;
    let mut denominator = 0.0;
    for (i, (&effect, s)) in b.iter().zip(sources).enumerate() {
        if effect == T::ZERO {
            continue;
        }
        match s.degrees {
            Degrees::Unknown => return Err(GumError::UnknownDegrees(i)),
            Degrees::Infinite => {}
            Degrees::Finite(nu) => {
                finite = true;
                let ratio = effect.to_f64() / u.to_f64();
                let weight = ratio * ratio;
                denominator += (weight / nu) * weight;
            }
        }
    }
    if !finite {
        return Ok(Degrees::Infinite);
    }
    let nu = 1.0 / denominator;
    if !nu.is_normal() {
        return Err(GumError::Range);
    }
    Ok(Degrees::Finite(nu))
}

// Slight indefiniteness within the covariance tolerance does not warrant
// clamping. A zero from cancellation is possible for a singular correlation.
fn check_variance<T: RealField, const N: usize>(
    v: T,
    b: &[T; N],
    model: Rule,
) -> Result<(), GumError> {
    if v < T::ZERO
        || (v > T::ZERO && v < T::ZERO.next_up() / T::EPSILON)
        || (v == T::ZERO && matches!(model, Rule::Independent) && b.iter().any(|&x| x != T::ZERO))
    {
        return Err(GumError::Range);
    }
    Ok(())
}

/// Propagate a named model. Independent rows use the existing Gram kernel
/// directly (no identity matrix). Other models use the [dense provider](super::propagate_covariance).
/// No heap allocation. Beyond provider scratch, B occupies M×N scalars.
/// ID uniqueness takes at most N(N−1)/2 borrowed string comparisons.
///
/// # Errors
/// Invalid sources, assumptions, shapes, correlations, covariance or scales.
/// Coverage-specific errors are deferred per output to [`Combined::degrees`].
pub fn propagate<T: RealField, const N: usize, const M: usize>(
    sources: &[Source<'_, T>; N],
    jacobian: &[[T; N]; M],
    model: Dependence<'_, T, N>,
) -> Result<Report<T, M>, GumError> {
    Prepared::new(sources, model)?.propagate(jacobian)
}

impl<T: RealField, const N: usize> Prepared<'_, '_, T, N> {
    /// Stream one marginal result per Jacobian row in input order.
    /// Each call to the iterator evaluates just that row. An invalid row
    /// returns its own error and subsequent rows remain available. Empty
    /// input yields an empty iterator. No cross-output covariance is
    /// computed. Use [`Self::propagate`] when those terms are required.
    ///
    /// The row kernel specializes on the scalar and input count. Its
    /// scratch is independent of the row count, including on exact fallback.
    pub fn marginals<'m>(
        &'m self,
        rows: &'m [[T; N]],
    ) -> impl ExactSizeIterator<Item = Result<Combined<T>, GumError>> + 'm {
        rows.iter().map(|row| {
            let report = self.propagate(core::array::from_ref(row))?;
            Ok(report.outputs[0])
        })
    }

    /// Reuse the validated model for new sensitivities.
    ///
    /// # Errors
    /// As [`propagate`] for an invalid Jacobian or unrepresentable result.
    pub fn propagate<const M: usize>(
        &self,
        jacobian: &[[T; N]; M],
    ) -> Result<Report<T, M>, GumError> {
        let sources = self.sources;
        let model = self.rule;
        if M == 0 {
            return Err(PropagationError::EmptyDimension.into());
        }
        let mut b = [[T::ZERO; N]; M];
        for (slot, row) in b.iter_mut().zip(jacobian) {
            *slot = effects(sources, row)?;
        }
        let covariance = match self.correlation {
            None => {
                let mut c = [[T::ZERO; M]; M];
                gram_pairs(b.as_flattened(), b.as_flattened(), c.as_flattened_mut(), N)?;
                c
            }
            Some(matrix) => matrix.propagate(&b)?,
        };
        for i in 0..M {
            check_variance(covariance[i][i], &b[i], model)?;
        }
        let outputs = core::array::from_fn(|i| {
            let standard = NumericElement::sqrt(covariance[i][i]);
            Combined {
                standard,
                degrees: effective(sources, model, &b[i], standard),
            }
        });
        Ok(Report {
            covariance,
            outputs,
        })
    }
}

/// Signed attribution bound to the original, borrowed source ordering.
#[derive(Debug, Clone, PartialEq)]
#[must_use]
pub struct NamedBudget<'a, T, const N: usize> {
    sources: &'a [Source<'a, T>; N],
    variance: VarianceBudget<T, N>,
}

impl<T: RealField, const N: usize> NamedBudget<'_, T, N> {
    /// Named signed shares in source order, each in squared output units.
    pub fn shares(&self) -> impl ExactSizeIterator<Item = (&Source<'_, T>, T)> {
        self.sources
            .iter()
            .zip(self.variance.shares().iter().copied())
    }

    /// All signed terms, direct contributions and the total variance.
    pub const fn variance(&self) -> &VarianceBudget<T, N> {
        &self.variance
    }
}

/// Signed attribution for a single Jacobian row, computed only on request.
/// Negative shares are valid and never enter Equation G.2b.
///
/// # Errors
/// As [`propagate`] and [the dense budget](super::variance_budget), including individual term overflow.
pub fn budget<'a, T: RealField, const N: usize>(
    sources: &'a [Source<'a, T>; N],
    gradient: &[T; N],
    model: Dependence<'_, T, N>,
) -> Result<NamedBudget<'a, T, N>, GumError> {
    Prepared::new(sources, model)?.budget(gradient)
}

impl<'a, T: RealField, const N: usize> Prepared<'a, '_, T, N> {
    /// Full signed term matrix. For row totals alone use [`Self::shares`].
    ///
    /// # Errors
    /// As [`budget`] for an invalid row, variance or individual term.
    pub fn budget(&self, gradient: &[T; N]) -> Result<NamedBudget<'a, T, N>, GumError> {
        let b = effects(self.sources, gradient)?;
        let variance = match self.correlation {
            None => VarianceBudget::independent(&b)?,
            Some(matrix) => matrix.budget(&b)?,
        };
        check_variance(variance.total(), &b, self.rule)?;
        Ok(NamedBudget {
            sources: self.sources,
            variance,
        })
    }

    /// Signed shares in source order, with O(N) storage even for a dense
    /// correlation. This computes only attribution, without evaluating
    /// total variance or coverage. Use [`Self::propagate`] for the total.
    ///
    /// # Errors
    /// Invalid gradient or an unrepresentable effect or share.
    pub fn shares(&self, gradient: &[T; N]) -> Result<[T; N], GumError> {
        let b = effects(self.sources, gradient)?;
        if let Some(matrix) = self.correlation {
            return Ok(matrix.shares(&b)?);
        }
        let shares = b.map(|x| x * x);
        if shares.iter().any(|x| !x.is_finite()) {
            return Err(PropagationError::Overflow.into());
        }
        Ok(shares)
    }
}

mod coverage;
pub use coverage::{Coverage, FactorCache, Interval};
#[cfg(feature = "aequitas")]
pub mod si;
