//! Joint Monte Carlo propagation of correlated Gaussian inputs; the
//! contract is documented on [`propagate_monte_carlo`].

use core::{fmt, marker::PhantomData, num::NonZeroU64};

use eunomia::{NumericElement, RealField};

use crate::sampling::{SampleScalar, Seed, StandardNormal, StreamAlgorithm};
use crate::statistics::{CheckedMoments, Covariance, CovarianceError, SampleVariance};

/// Fewest batches after which an adaptive policy may stop: its standard
/// errors then have at least nine degrees of freedom.
pub const MIN_ADAPTIVE_BATCHES: u64 = 10;

/// Failure of a Monte Carlo propagation.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum MonteCarloError {
    /// An input, source or output dimension is zero.
    EmptyDimension,
    /// An input mean, factor or first-order covariance entry is NaN or
    /// infinite.
    NonFinite,
    /// The policy is invalid: fewer than two draws per batch or two batches
    /// (fewer than [`MIN_ADAPTIVE_BATCHES`] for an adaptive policy), a draw
    /// count beyond `u64`, or a tolerance that is not finite and positive.
    InvalidPolicy,
    /// The model returned a NaN or infinite output, at draw `sample`, or at
    /// the input mean when `sample` is `None`.
    NonFiniteOutput {
        /// Zero-based draw, or `None` for the evaluation at the mean.
        sample: Option<u64>,
    },
    /// A draw of the inputs is NaN or infinite at draw `sample` (a factor or
    /// mean near the scalar's range).
    NonFiniteInput {
        /// Zero-based draw.
        sample: u64,
    },
    /// A sampled moment or standard error cannot be represented in the
    /// scalar: it overflows, or an output's spread is so small that its
    /// centered products round to zero (for example a spread around `1e-20`
    /// or smaller in `f32`). Rescale such outputs before propagating them.
    Unrepresentable,
}

impl fmt::Display for MonteCarloError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::EmptyDimension => formatter.write_str("empty Monte Carlo dimension"),
            Self::NonFinite => formatter.write_str("nonfinite mean, factor or covariance"),
            Self::InvalidPolicy => formatter.write_str("invalid Monte Carlo policy"),
            Self::NonFiniteOutput {
                sample: Some(sample),
            } => {
                write!(formatter, "nonfinite model output at draw {sample}")
            }
            Self::NonFiniteOutput { sample: None } => {
                formatter.write_str("nonfinite model output at the input mean")
            }
            Self::NonFiniteInput { sample } => {
                write!(formatter, "nonfinite input draw {sample}")
            }
            Self::Unrepresentable => formatter.write_str("Monte Carlo moment not representable"),
        }
    }
}

impl core::error::Error for MonteCarloError {}

/// Correlated Gaussian inputs `x = μ + L z` with `z ~ N(0, I)`.
///
/// `factor[k][s]` is the loading of input `k` on independent unit-variance
/// source `s`, so the input covariance is `C = L Lᵀ`. `L` may be rectangular
/// or rank-deficient; any factorization of `C` (Cholesky, pivoted Cholesky,
/// eigen or a physical source model) gives the same distribution, though not
/// the same draws.
#[derive(Debug, Clone, Copy, PartialEq)]
#[must_use]
pub struct CorrelatedGaussian<T, const INPUTS: usize, const SOURCES: usize> {
    mean: [T; INPUTS],
    factor: [[T; SOURCES]; INPUTS],
}

impl<T: RealField, const INPUTS: usize, const SOURCES: usize>
    CorrelatedGaussian<T, INPUTS, SOURCES>
{
    /// Inputs with mean `mean` and covariance `factor factorᵀ`.
    ///
    /// # Errors
    /// [`MonteCarloError::EmptyDimension`] and [`MonteCarloError::NonFinite`].
    pub fn new(mean: [T; INPUTS], factor: [[T; SOURCES]; INPUTS]) -> Result<Self, MonteCarloError> {
        if INPUTS == 0 || SOURCES == 0 {
            return Err(MonteCarloError::EmptyDimension);
        }
        if mean
            .iter()
            .chain(factor.as_flattened())
            .any(|value| !value.is_finite())
        {
            return Err(MonteCarloError::NonFinite);
        }
        Ok(Self { mean, factor })
    }

    /// Input means.
    #[must_use]
    pub const fn mean(&self) -> &[T; INPUTS] {
        &self.mean
    }

    /// Covariance factor, `factor[input][source]`.
    #[must_use]
    pub const fn factor(&self) -> &[[T; SOURCES]; INPUTS] {
        &self.factor
    }

    /// Draw `sample` of the inputs into `inputs`.
    ///
    /// Source `s` takes component `s % 2` of
    /// [`StandardNormal::pair_at`]`(seed, sample, s / 2)`, so an even source
    /// equals [`StandardNormal::at`]`(seed, sample, s / 2)`. Each input is
    /// `μ_k + Σ_s L_ks z_s`, summed in source order.
    pub fn draw<A: StreamAlgorithm>(&self, seed: Seed, sample: u64, inputs: &mut [T; INPUTS])
    where
        T: SampleScalar,
    {
        let mut sources = [T::ZERO; SOURCES];
        for (pair, chunk) in (0_u64..).zip(sources.chunks_mut(2)) {
            if let [first, second] = chunk {
                [*first, *second] = StandardNormal::<T, A>::pair_at(seed, sample, pair);
            } else {
                // An odd last source needs only the cosine variate.
                chunk[0] = StandardNormal::<T, A>::at(seed, sample, pair);
            }
        }
        for ((input, &mean), loadings) in inputs.iter_mut().zip(&self.mean).zip(&self.factor) {
            *input = loadings
                .iter()
                .zip(&sources)
                .fold(mean, |sum, (&loading, &source)| sum + loading * source);
        }
    }
}

/// How many draws a Monte Carlo propagation takes, and from which stream.
///
/// Draws come in batches of `batch_size`; a fixed policy runs exactly
/// `batches` of them and an adaptive one stops early once the tolerance is
/// met. `A` is the counter stream (for example
/// [`SplitMix64`](crate::sampling::SplitMix64)), part of the replay contract.
#[derive(Debug, Clone, Copy, PartialEq)]
#[must_use]
pub struct MonteCarloPolicy<T, A> {
    seed: Seed,
    batch_size: NonZeroU64,
    batches: u64,
    tolerance: Option<T>,
    _stream: PhantomData<A>,
}

impl<T: RealField, A: StreamAlgorithm> MonteCarloPolicy<T, A> {
    /// Exactly `batches` batches of `batch_size` draws.
    ///
    /// # Errors
    /// [`MonteCarloError::InvalidPolicy`] for fewer than two draws per batch
    /// or two batches, or more than `u64::MAX` draws.
    pub fn fixed(
        seed: Seed,
        batch_size: NonZeroU64,
        batches: u64,
    ) -> Result<Self, MonteCarloError> {
        Self::checked(seed, batch_size, batches, None)
    }

    /// Batches of `batch_size` draws until, for every output, twice the
    /// standard error of the mean and of the standard uncertainty is at most
    /// `tolerance`, after [`MIN_ADAPTIVE_BATCHES`] batches at least and
    /// `max_batches` at most.
    ///
    /// JCGM 101 §7.9.2 sets `tolerance` from the number of significant
    /// digits wanted in the standard uncertainty: write `u = c × 10^l` with
    /// `c` an integer of that many digits, then `δ = ½ × 10^l`. For two
    /// digits of `u ≈ 1.4`, `c = 14`, `l = -1` and `δ = 0.05`. JCGM 101
    /// §7.9.4 also checks the coverage interval's endpoints; this policy
    /// covers the mean and standard uncertainty, which is all the report
    /// holds.
    ///
    /// # Errors
    /// [`MonteCarloError::InvalidPolicy`] as for [`Self::fixed`], for
    /// `max_batches` below [`MIN_ADAPTIVE_BATCHES`] (such a policy could
    /// never stop on its tolerance), or for a tolerance that is not finite
    /// and positive.
    pub fn adaptive(
        seed: Seed,
        batch_size: NonZeroU64,
        max_batches: u64,
        tolerance: T,
    ) -> Result<Self, MonteCarloError> {
        if !(tolerance.is_finite() && tolerance > T::ZERO) || max_batches < MIN_ADAPTIVE_BATCHES {
            return Err(MonteCarloError::InvalidPolicy);
        }
        Self::checked(seed, batch_size, max_batches, Some(tolerance))
    }

    fn checked(
        seed: Seed,
        batch_size: NonZeroU64,
        batches: u64,
        tolerance: Option<T>,
    ) -> Result<Self, MonteCarloError> {
        if batch_size.get() < 2 || batches < 2 || batch_size.get().checked_mul(batches).is_none() {
            return Err(MonteCarloError::InvalidPolicy);
        }
        Ok(Self {
            seed,
            batch_size,
            batches,
            tolerance,
            _stream: PhantomData,
        })
    }

    /// Stream seed.
    pub const fn seed(&self) -> Seed {
        self.seed
    }

    /// Draws per batch.
    #[must_use]
    pub const fn batch_size(&self) -> NonZeroU64 {
        self.batch_size
    }

    /// Batches run by a fixed policy, or the most an adaptive one runs.
    #[must_use]
    pub const fn batches(&self) -> u64 {
        self.batches
    }

    /// Numerical tolerance of an adaptive policy.
    #[must_use]
    pub const fn tolerance(&self) -> Option<T> {
        self.tolerance
    }
}

/// Why a Monte Carlo propagation stopped.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum MonteCarloStop {
    /// Every batch of the policy ran, and an adaptive policy's tolerance
    /// was not met.
    BatchBudget,
    /// An adaptive policy met its tolerance, at the last batch at the
    /// latest.
    ToleranceMet,
}

/// Sampled output moments of a Monte Carlo propagation.
#[derive(Debug, Clone, Copy, PartialEq)]
#[must_use]
pub struct MonteCarloReport<T, const OUTPUTS: usize> {
    samples: u64,
    batches: u64,
    stop: MonteCarloStop,
    at_mean: [T; OUTPUTS],
    mean: [T; OUTPUTS],
    covariance: [[T; OUTPUTS]; OUTPUTS],
    mean_standard_error: [T; OUTPUTS],
    uncertainty_standard_error: [T; OUTPUTS],
}

impl<T: RealField, const OUTPUTS: usize> MonteCarloReport<T, OUTPUTS> {
    /// Model draws taken.
    #[must_use]
    pub const fn samples(&self) -> u64 {
        self.samples
    }

    /// Batches run.
    #[must_use]
    pub const fn batches(&self) -> u64 {
        self.batches
    }

    /// Why the run stopped.
    #[must_use]
    pub const fn stop(&self) -> MonteCarloStop {
        self.stop
    }

    /// The model at the input mean, `f(μ)`: the first-order estimate.
    #[must_use]
    pub const fn at_mean(&self) -> &[T; OUTPUTS] {
        &self.at_mean
    }

    /// Sampled output mean over every draw.
    #[must_use]
    pub const fn mean(&self) -> &[T; OUTPUTS] {
        &self.mean
    }

    /// Sampled output covariance over every draw (denominator `N − 1`).
    #[must_use]
    pub const fn covariance(&self) -> &[[T; OUTPUTS]; OUTPUTS] {
        &self.covariance
    }

    /// Sampled standard uncertainty of each output, the root of the
    /// covariance diagonal.
    #[must_use]
    pub fn standard_uncertainty(&self) -> [T; OUTPUTS] {
        core::array::from_fn(|output| {
            NumericElement::sqrt(self.covariance[output][output].max(T::ZERO))
        })
    }

    /// Monte Carlo standard error of each sampled mean, from the batch means.
    #[must_use]
    pub const fn mean_standard_error(&self) -> &[T; OUTPUTS] {
        &self.mean_standard_error
    }

    /// Monte Carlo standard error of each sampled standard uncertainty, from
    /// the batch standard uncertainties.
    #[must_use]
    pub const fn uncertainty_standard_error(&self) -> &[T; OUTPUTS] {
        &self.uncertainty_standard_error
    }

    /// The sampled mean and standard uncertainty beside the first-order ones.
    ///
    /// `first_order` is the linearized output covariance `J C Jᵀ` (for
    /// example from [`propagate_factor_covariance`](super::propagate_factor_covariance)
    /// with the same factor); only its diagonal is used. A slightly negative
    /// propagated variance, which rounding of an indefinite `C` can give,
    /// counts as zero.
    ///
    /// # Errors
    /// [`MonteCarloError::NonFinite`] for a NaN or infinite diagonal entry.
    pub fn compare_first_order(
        &self,
        first_order: &[[T; OUTPUTS]; OUTPUTS],
    ) -> Result<[FirstOrderComparison<T>; OUTPUTS], MonteCarloError> {
        if (0..OUTPUTS).any(|output| !first_order[output][output].is_finite()) {
            return Err(MonteCarloError::NonFinite);
        }
        let sampled = self.standard_uncertainty();
        Ok(core::array::from_fn(|output| FirstOrderComparison {
            sampled_mean: self.mean[output],
            first_order_mean: self.at_mean[output],
            mean_standard_error: self.mean_standard_error[output],
            sampled_uncertainty: sampled[output],
            first_order_uncertainty: NumericElement::sqrt(first_order[output][output].max(T::ZERO)),
            uncertainty_standard_error: self.uncertainty_standard_error[output],
        }))
    }
}

/// One output's sampled and first-order estimates, with the sampled ones'
/// Monte Carlo standard errors.
#[derive(Debug, Clone, Copy, PartialEq)]
#[must_use]
pub struct FirstOrderComparison<T> {
    sampled_mean: T,
    first_order_mean: T,
    mean_standard_error: T,
    sampled_uncertainty: T,
    first_order_uncertainty: T,
    uncertainty_standard_error: T,
}

impl<T: RealField> FirstOrderComparison<T> {
    /// Sampled mean.
    #[must_use]
    pub const fn sampled_mean(&self) -> T {
        self.sampled_mean
    }

    /// First-order mean, `f(μ)`.
    #[must_use]
    pub const fn first_order_mean(&self) -> T {
        self.first_order_mean
    }

    /// Monte Carlo standard error of the sampled mean.
    #[must_use]
    pub const fn mean_standard_error(&self) -> T {
        self.mean_standard_error
    }

    /// Sampled standard uncertainty.
    #[must_use]
    pub const fn sampled_uncertainty(&self) -> T {
        self.sampled_uncertainty
    }

    /// First-order standard uncertainty, `√(J C Jᵀ)_ii`.
    #[must_use]
    pub const fn first_order_uncertainty(&self) -> T {
        self.first_order_uncertainty
    }

    /// Monte Carlo standard error of the sampled standard uncertainty.
    #[must_use]
    pub const fn uncertainty_standard_error(&self) -> T {
        self.uncertainty_standard_error
    }

    /// `|sampled − first-order| / standard error` for the mean. Infinite
    /// when the error is zero and the means differ; zero when they agree.
    ///
    /// Sampling noise alone keeps this near a standard normal's magnitude,
    /// so a score well above about 3 means the linearization misses the
    /// model's curvature over the input spread.
    #[must_use]
    pub fn mean_score(&self) -> T {
        score(
            self.sampled_mean,
            self.first_order_mean,
            self.mean_standard_error,
        )
    }

    /// `|sampled − first-order| / standard error` for the standard
    /// uncertainty, read as for [`Self::mean_score`].
    #[must_use]
    pub fn uncertainty_score(&self) -> T {
        score(
            self.sampled_uncertainty,
            self.first_order_uncertainty,
            self.uncertainty_standard_error,
        )
    }
}

fn score<T: RealField>(sampled: T, first_order: T, error: T) -> T {
    let difference = (sampled - first_order).abs();
    if difference == T::ZERO {
        T::ZERO
    } else if error == T::ZERO {
        T::infinity()
    } else {
        difference / error
    }
}

/// Monte Carlo propagation of correlated Gaussian inputs through `model`.
///
/// Inputs `x = μ + L z` are drawn from a
/// [`CorrelatedGaussian`], where `z` are independent standard normals and the
/// caller supplies the factor `L` (`C = L Lᵀ`, the same convention as
/// [`propagate_factor_covariance`](super::propagate_factor_covariance)); each
/// draw runs through the model, and the report holds the sampled output mean and
/// covariance with their Monte Carlo standard errors, in the manner of
/// JCGM 101:2008 and JCGM 102:2011.
///
/// - **Replay.** Draw `k` uses the counter-addressed stream
///   `StandardNormal::pair_at(seed, k, s / 2)` for source `s`, so a run is a
///   pure function of the seed, the stream version and the policy: no global
///   or mutable generator state, and the same inputs for sample `k` however
///   the run is batched. Moments are accumulated in a fixed order, so equal
///   policies give bit-identical reports.
/// - **Standard errors.** The draws are split into `h` equal batches (JCGM
///   101 §7.9). Each batch gives a mean and a standard uncertainty per
///   output; the standard deviation of those `h` values over `√h` is the
///   standard error of the overall mean and of the overall standard
///   uncertainty. This needs no distributional assumption about the output.
///   The draws are pseudorandom, never a deterministic (quasi-Monte Carlo)
///   point set, so the batches are independent and these errors are valid.
/// - **Stopping.** A fixed policy runs every batch. An adaptive policy stops
///   after the first batch at which, for every output, twice both standard
///   errors is at most the numerical tolerance `δ` (JCGM 101 §7.9.4), and
///   otherwise when the batch budget runs out. The report says which.
///   JCGM 101 checks from the second batch on; this waits for
///   [`MIN_ADAPTIVE_BATCHES`], because a standard error from a handful of
///   batches has so few degrees of freedom that it often understates the
///   true error by half and stops the run early. The standard errors are
///   still estimates, so the tolerance is met in the statistical sense
///   JCGM 101 describes, not guaranteed.
/// - **Nonlinearity.** The report keeps the model's value at the input mean.
///   [`MonteCarloReport::compare_first_order`] sets the sampled mean and
///   standard uncertainty beside the first-order ones (`f(μ)` and the
///   diagonal of `J C Jᵀ`) and scores each difference in standard errors, so
///   a linearization that misses curvature shows up: for `y = x²` with
///   `x ~ N(0, 1)` the first order gives mean 0 and variance 0 where the
///   truth is 1 and 2.
///
/// Moments use the translated Welford and Chan recurrences of
/// [`Covariance`]: `O(m²)` work per draw for `m` outputs plus `O(n s)` for the
/// draw itself, `n` inputs and `s` sources. Everything lives on the stack:
/// the input, one draw, two covariance accumulators and the batch
/// statistics, `O(n s + m²)` scalars. Nothing allocates, so long runs use constant memory.
///
/// `model` is called once at the input mean and once per draw, in draw
/// order.
///
/// ```
/// use core::num::NonZeroU64;
/// use tyche_core::sampling::{Seed, SplitMix64};
/// use tyche_core::uncertainty::{CorrelatedGaussian, MonteCarloPolicy, propagate_monte_carlo};
///
/// // x ~ N(0, 1) and y = x², whose mean is 1.
/// let input = CorrelatedGaussian::new([0.0_f64], [[1.0]])?;
/// let batch = NonZeroU64::new(1_000).expect("positive");
/// let policy = MonteCarloPolicy::<f64, SplitMix64>::fixed(Seed::new(1), batch, 20)?;
/// let report = propagate_monte_carlo(&input, &policy, |&[x]| [x * x])?;
/// assert!((report.mean()[0] - 1.0).abs() <= 4.0 * report.mean_standard_error()[0]);
/// # Ok::<(), tyche_core::uncertainty::MonteCarloError>(())
/// ```
///
/// # Errors
/// [`MonteCarloError::EmptyDimension`] when there are no outputs,
/// [`MonteCarloError::NonFiniteOutput`] when the model returns a NaN or
/// infinite value, [`MonteCarloError::NonFiniteInput`] when a draw of the
/// inputs does, and [`MonteCarloError::Unrepresentable`] when a moment
/// cannot be represented in the scalar. No partial report is returned.
pub fn propagate_monte_carlo<
    T: SampleScalar,
    A: StreamAlgorithm,
    const INPUTS: usize,
    const SOURCES: usize,
    const OUTPUTS: usize,
>(
    input: &CorrelatedGaussian<T, INPUTS, SOURCES>,
    policy: &MonteCarloPolicy<T, A>,
    mut model: impl FnMut(&[T; INPUTS]) -> [T; OUTPUTS],
) -> Result<MonteCarloReport<T, OUTPUTS>, MonteCarloError> {
    if OUTPUTS == 0 {
        return Err(MonteCarloError::EmptyDimension);
    }
    let at_mean = model(&input.mean);
    if at_mean.iter().any(|value| !value.is_finite()) {
        return Err(MonteCarloError::NonFiniteOutput { sample: None });
    }
    let mut tally = BatchTally::<T, OUTPUTS>::new();
    let mut draw = [T::ZERO; INPUTS];
    let mut sample = 0_u64;
    while tally.batches < policy.batches {
        let mut batch = Covariance::<T, OUTPUTS>::new();
        for _ in 0..policy.batch_size.get() {
            input.draw::<A>(policy.seed, sample, &mut draw);
            if draw.iter().any(|value| !value.is_finite()) {
                return Err(MonteCarloError::NonFiniteInput { sample });
            }
            batch
                .update(&model(&draw))
                .map_err(|error| output_error(error, sample))?;
            sample += 1;
        }
        if tally.record(batch, policy.tolerance)? {
            return tally.report(sample, MonteCarloStop::ToleranceMet, at_mean);
        }
    }
    tally.report(sample, MonteCarloStop::BatchBudget, at_mean)
}

// The per-batch bookkeeping, generic only over the scalar and the output
// width, so it is compiled once per `(T, OUTPUTS)` rather than once per
// model, stream and input shape.
struct BatchTally<T, const OUTPUTS: usize> {
    batches: u64,
    total: Covariance<T, OUTPUTS>,
    means: [CheckedMoments<T>; OUTPUTS],
    uncertainties: [CheckedMoments<T>; OUTPUTS],
}

impl<T: RealField, const OUTPUTS: usize> BatchTally<T, OUTPUTS> {
    fn new() -> Self {
        Self {
            batches: 0,
            total: Covariance::new(),
            means: [CheckedMoments::new(); OUTPUTS],
            uncertainties: [CheckedMoments::new(); OUTPUTS],
        }
    }

    // Fold one batch in; return whether an adaptive tolerance is now met.
    fn record(
        &mut self,
        batch: Covariance<T, OUTPUTS>,
        tolerance: Option<T>,
    ) -> Result<bool, MonteCarloError> {
        let mean = batch.mean().map_err(moment_error)?;
        let covariance = batch.covariance::<SampleVariance>().map_err(moment_error)?;
        for output in 0..OUTPUTS {
            self.means[output]
                .update(mean[output])
                .map_err(moment_error)?;
            self.uncertainties[output]
                .update(NumericElement::sqrt(
                    covariance[output][output].max(T::ZERO),
                ))
                .map_err(moment_error)?;
        }
        self.total.merge(batch).map_err(moment_error)?;
        self.batches += 1;
        let Some(tolerance) = tolerance else {
            return Ok(false);
        };
        if self.batches < MIN_ADAPTIVE_BATCHES {
            return Ok(false);
        }
        let (means, uncertainties) = self.errors()?;
        let two = T::from_f64(2.0);
        Ok(means
            .iter()
            .chain(&uncertainties)
            .all(|&error| two * error <= tolerance))
    }

    fn errors(&self) -> Result<([T; OUTPUTS], [T; OUTPUTS]), MonteCarloError> {
        let mut errors = ([T::ZERO; OUTPUTS], [T::ZERO; OUTPUTS]);
        for output in 0..OUTPUTS {
            errors.0[output] = self.means[output]
                .iid_mean_standard_error()
                .map_err(moment_error)?;
            errors.1[output] = self.uncertainties[output]
                .iid_mean_standard_error()
                .map_err(moment_error)?;
        }
        Ok(errors)
    }

    fn report(
        &self,
        samples: u64,
        stop: MonteCarloStop,
        at_mean: [T; OUTPUTS],
    ) -> Result<MonteCarloReport<T, OUTPUTS>, MonteCarloError> {
        let (mean_standard_error, uncertainty_standard_error) = self.errors()?;
        Ok(MonteCarloReport {
            samples,
            batches: self.batches,
            stop,
            at_mean,
            mean: self.total.mean().map_err(moment_error)?,
            covariance: self
                .total
                .covariance::<SampleVariance>()
                .map_err(moment_error)?,
            mean_standard_error,
            uncertainty_standard_error,
        })
    }
}

fn output_error(error: CovarianceError, sample: u64) -> MonteCarloError {
    match error {
        CovarianceError::NonFiniteObservation { .. } => MonteCarloError::NonFiniteOutput {
            sample: Some(sample),
        },
        _ => MonteCarloError::Unrepresentable,
    }
}

fn moment_error(_: CovarianceError) -> MonteCarloError {
    MonteCarloError::Unrepresentable
}
