//! Bagging over the provider's deterministic bootstrap resamples.

use alloc::vec::Vec;
use core::{fmt, marker::PhantomData, num::NonZeroU32};

use eunomia::RealField;

use super::TrainableModel;
use crate::sampling::{Bootstrap, Seed, StreamAlgorithm};
use crate::statistics::{CovarianceError, mean::CheckedMean};

/// A bagging design: member `r` fits the resample at replicate `r` of the
/// wrapped [`Bootstrap`].
///
/// The draw schedule is the provider's and replays under `A::VERSION`; bagging
/// adds no random stream.
#[must_use]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Bagging<A> {
    bootstrap: Bootstrap<A>,
    members: NonZeroU32,
}

impl<A: StreamAlgorithm> Bagging<A> {
    /// Construct a design of `members` fits over `bootstrap` resamples.
    pub const fn new(bootstrap: Bootstrap<A>, members: NonZeroU32) -> Self {
        Self { bootstrap, members }
    }

    /// Fit one model per resample and retain every trained state.
    ///
    /// # Errors
    ///
    /// Returns [`BaggingError::PopulationLength`] when `observations` does not
    /// match the bootstrap population, [`BaggingError::ResampleAllocation`]
    /// or [`BaggingError::MemberAllocation`] when the resample buffer or the
    /// member storage cannot be allocated (checked before any member fits),
    /// else the first member's failure.
    ///
    /// # Panics
    ///
    /// Only if the `fill_into` length invariant breaks: the resample buffer is
    /// resized to exactly [`Bootstrap::resample_size`] before every fill.
    pub fn fit<'model, M, T>(
        self,
        model: &'model M,
        seed: Seed,
        observations: &[M::Observation],
    ) -> Result<BaggedModel<'model, M, T>, BaggingError<M::Error>>
    where
        M: TrainableModel<T>,
    {
        let expected = self.bootstrap.population_size();
        if observations.len() != expected {
            return Err(BaggingError::PopulationLength {
                expected,
                actual: observations.len(),
            });
        }
        let resample_size = self.bootstrap.resample_size();
        let mut resample = Vec::new();
        resample
            .try_reserve_exact(resample_size)
            .map_err(|_| BaggingError::ResampleAllocation { resample_size })?;
        resample.resize(resample_size, 0);
        let members = self.members.get();
        let mut fitted = Vec::new();
        let reserved =
            usize::try_from(members).is_ok_and(|count| fitted.try_reserve_exact(count).is_ok());
        if !reserved {
            return Err(BaggingError::MemberAllocation { members });
        }
        for replicate in 0..members {
            self.bootstrap
                .fill_into(seed, u64::from(replicate), &mut resample)
                .expect("invariant: the buffer length equals the resample size");
            fitted.push(
                model
                    .fit(observations, &resample)
                    .map_err(BaggingError::Model)?,
            );
        }
        Ok(BaggedModel {
            model,
            fitted,
            scalar: PhantomData,
        })
    }
}

/// Retained member states that predict by their mean, without refitting.
#[must_use]
pub struct BaggedModel<'model, M: TrainableModel<T>, T> {
    model: &'model M,
    fitted: Vec<M::Fitted>,
    scalar: PhantomData<fn() -> T>,
}

impl<M: TrainableModel<T>, T> BaggedModel<'_, M, T> {
    /// Trained state of each member in replicate order.
    #[must_use]
    pub fn fitted_members(&self) -> &[M::Fitted] {
        &self.fitted
    }

    /// Lazily predict from each retained member in replicate order.
    ///
    /// Creating the iterator does not call the model, refit, allocate or
    /// aggregate. Consuming items calls the model's prediction method, whose
    /// own work and allocation policy are outside this iterator's contract.
    /// Each yielded item preserves the corresponding model's prediction error;
    /// the caller chooses whether to stop on an error or continue.
    ///
    /// # Example
    ///
    /// A sum model fitted to three draws from four observations. With stream
    /// version 2 and seed 17, the three resamples have index triples
    /// (0, 2, 2), (1, 1, 3), (3, 3, 0), respectively. Their sums are 18, 24
    /// and 34. A prediction at input 2 doubles each retained sum.
    ///
    /// ```
    /// use core::{convert::Infallible, num::NonZeroU32};
    /// use tyche_core::{Bagging, Bootstrap, Seed, SplitMix64, TrainableModel};
    ///
    /// struct SumModel;
    /// impl TrainableModel<f64> for SumModel {
    ///     type Observation = f64;
    ///     type Input = f64;
    ///     type Fitted = f64;
    ///     type Error = Infallible;
    ///
    ///     fn fit(&self, data: &[f64], indices: &[usize]) -> Result<f64, Infallible> {
    ///         Ok(indices.iter().map(|&i| data[i]).sum())
    ///     }
    ///
    ///     fn predict(&self, fitted: &f64, input: &f64) -> Result<f64, Infallible> {
    ///         Ok(fitted * input)
    ///     }
    /// }
    ///
    /// let design = Bootstrap::<SplitMix64>::new(4, 3).unwrap();
    /// let model = SumModel;
    /// let bag = Bagging::new(design, NonZeroU32::new(3).unwrap())
    ///     .fit(&model, Seed::new(17), &[2.0, 4.0, 8.0, 16.0])
    ///     .unwrap();
    /// let input = 2.0;
    /// let mut predictions = bag.member_predictions(&input);
    /// assert_eq!(predictions.len(), 3);
    /// assert_eq!(predictions.next(), Some(Ok(36.0)));
    /// assert_eq!(predictions.next(), Some(Ok(48.0)));
    /// assert_eq!(predictions.next(), Some(Ok(68.0)));
    /// assert_eq!(predictions.next(), None);
    /// ```
    pub fn member_predictions<'a>(
        &'a self,
        input: &'a M::Input,
    ) -> impl ExactSizeIterator<Item = Result<T, M::Error>> + 'a
    where
        T: 'a,
    {
        self.fitted
            .iter()
            .map(move |fitted| self.model.predict(fitted, input))
    }
}

impl<M: TrainableModel<T>, T: RealField> BaggedModel<'_, M, T> {
    /// Mean of the members' predictions in replicate order.
    ///
    /// # Errors
    ///
    /// Returns the first member's prediction failure or checked mean arithmetic
    /// failure in replicate order. A finite mean does not require a representable
    /// centered sum of squares. Opposite extreme values may still exceed the
    /// range of the translated mean recurrence.
    pub fn predict(&self, input: &M::Input) -> Result<T, BaggingPredictionError<M::Error>> {
        let mut mean = CheckedMean::new();
        for prediction in self.member_predictions(input) {
            let value = prediction.map_err(BaggingPredictionError::Model)?;
            mean.update(value)
                .map_err(BaggingPredictionError::Aggregation)?;
        }
        mean.mean().map_err(BaggingPredictionError::Aggregation)
    }
}

/// Failure of a bagged prediction, distinct from fit failure.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum BaggingPredictionError<E> {
    /// A retained member's prediction failed.
    Model(E),
    /// The checked mean rejected nonfinite or unrepresentable arithmetic.
    Aggregation(CovarianceError),
}

impl<E> fmt::Display for BaggingPredictionError<E> {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Model(_) => formatter.write_str("bagging member prediction failed"),
            Self::Aggregation(error) => fmt::Display::fmt(error, formatter),
        }
    }
}

impl<E: core::error::Error + 'static> core::error::Error for BaggingPredictionError<E> {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Model(source) => Some(source),
            Self::Aggregation(source) => Some(source),
        }
    }
}

/// A bagging fit failure.
#[must_use]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum BaggingError<E> {
    /// The observations do not match the bootstrap population.
    PopulationLength {
        /// Population size the bootstrap draws from.
        expected: usize,
        /// Supplied observation count.
        actual: usize,
    },
    /// The resample buffer of `resample_size` indices cannot be allocated.
    ResampleAllocation {
        /// Index count of the requested resample.
        resample_size: usize,
    },
    /// The storage for `members` trained states cannot be allocated.
    MemberAllocation {
        /// Member count of the design.
        members: u32,
    },
    /// A member's fit failed.
    Model(E),
}

impl<E> fmt::Display for BaggingError<E> {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::PopulationLength { expected, actual } => write!(
                formatter,
                "bagging received {actual} observations for a population of {expected}"
            ),
            Self::ResampleAllocation { resample_size } => write!(
                formatter,
                "bagging cannot allocate a resample of {resample_size} indices"
            ),
            Self::MemberAllocation { members } => write!(
                formatter,
                "bagging cannot allocate storage for {members} trained states"
            ),
            Self::Model(_) => formatter.write_str("bagging member fit failed"),
        }
    }
}

impl<E: core::error::Error + 'static> core::error::Error for BaggingError<E> {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::PopulationLength { .. }
            | Self::ResampleAllocation { .. }
            | Self::MemberAllocation { .. } => None,
            Self::Model(source) => Some(source),
        }
    }
}
