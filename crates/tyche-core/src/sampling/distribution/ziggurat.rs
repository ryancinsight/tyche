//! Marsaglia & Tsang, JSS 5(8), 2000. Each of the 256 strips has
//! the same area. Strip zero combines a rectangle and the exact tail.
//! The generated edges are static even in `no_std` builds (4,112 bytes total).

use super::{
    SampleStream, StandardNormal,
    edges::{EXPONENTIAL, NORMAL},
};
use crate::sampling::counter::{ExpZig, NormalZig};
use crate::{Counter, Exponential, SampleScalar, Seed, StreamAlgorithm, StreamDomain};
use core::marker::PhantomData;
use eunomia::FloatElement;

/// Local retry coordinate, never shared across outputs or exposed as a draw.
pub(super) struct Words<D, A> {
    seed: Seed,
    sample: u64,
    draw: u64,
    retry: u64,
    policy: PhantomData<(D, A)>,
}

impl<D: StreamDomain, A: StreamAlgorithm> Words<D, A> {
    pub(super) fn new(seed: Seed, sample: u64, draw: u64) -> Self {
        Self {
            seed,
            sample,
            draw,
            retry: 0,
            policy: PhantomData,
        }
    }

    fn next(&mut self) -> u64 {
        let word = Counter::<D, A>::retry_word(self.seed, self.sample, self.draw, self.retry);
        self.retry = self.retry.wrapping_add(1);
        word
    }

    pub(super) fn open(&mut self) -> f64 {
        f64::open_unit_from_word(self.next())
    }

    pub(super) fn normal(&mut self) -> f64 {
        self.strip::<true>(&NORMAL)
    }

    #[inline]
    fn strip<const SYMMETRIC: bool>(&mut self, edges: &[f64; 257]) -> f64 {
        loop {
            let word = self.next();
            // Disjoint bits for the strip (0..8), sign (8), and fraction (11..64).
            let i = usize::from(word.to_le_bytes()[0]);
            let x = f64::unit_from_word(word) * edges[i];
            let magnitude = if x < edges[i + 1] {
                x
            } else if i == 0 {
                self.tail::<SYMMETRIC>(edges[1])
            } else if self.accept::<SYMMETRIC>(edges[i], edges[i + 1], x) {
                x
            } else {
                continue;
            };
            let sign = if SYMMETRIC { (word & 256) << 55 } else { 0 };
            return f64::from_bits(magnitude.to_bits() | sign);
        }
    }

    #[cold]
    fn accept<const SYMMETRIC: bool>(&mut self, right: f64, left: f64, x: f64) -> bool {
        let density =
            |t: f64| <f64 as FloatElement>::exp(if SYMMETRIC { -0.5 * t * t } else { -t });
        let low = density(right);
        low + self.open() * (density(left) - low) < density(x)
    }

    #[cold]
    fn tail<const SYMMETRIC: bool>(&mut self, r: f64) -> f64 {
        // The exponential is memoryless. For a normal tail, propose an
        // exponential excess at rate r, accepting with probability exp(-x²/2).
        // Repeat *inside* the tail, preserving its mass and the chosen sign.
        if !SYMMETRIC {
            return r - <f64 as FloatElement>::ln(self.open());
        }
        loop {
            let x = -<f64 as FloatElement>::ln(self.open()) / r;
            if -2.0 * <f64 as FloatElement>::ln(self.open()) >= x * x {
                return r + x;
            }
        }
    }
}

impl<T: SampleScalar, A: StreamAlgorithm> StandardNormal<T, A> {
    /// Explicit Ziggurat sampler, with a distinct domain from Box–Muller.
    /// Evaluate in binary64 and round once to the requested output type.
    #[must_use]
    pub fn ziggurat_at(seed: Seed, sample: u64, draw: u64) -> T {
        T::from_f64(Words::<NormalZig, A>::new(seed, sample, draw).normal())
    }

    /// Stream [`Self::ziggurat_at`] over samples at fixed draw.
    pub fn ziggurat_stream(seed: Seed, first: u64, draw: u64) -> SampleStream<impl Fn(u64) -> T> {
        SampleStream::new(first, move |i| Self::ziggurat_at(seed, i, draw))
    }
}

impl<T: SampleScalar> Exponential<T> {
    /// Explicit Ziggurat sampler, with a distinct domain from inversion.
    #[must_use]
    pub fn ziggurat_at<A: StreamAlgorithm>(&self, seed: Seed, sample: u64, draw: u64) -> T {
        let x = Words::<ExpZig, A>::new(seed, sample, draw).strip::<false>(&EXPONENTIAL);
        T::from_f64(x / self.rate().to_f64())
    }

    /// Stream [`Self::ziggurat_at`] over samples at fixed draw.
    pub fn ziggurat_stream<A: StreamAlgorithm>(
        &self,
        seed: Seed,
        first: u64,
        draw: u64,
    ) -> SampleStream<impl Fn(u64) -> T> {
        SampleStream::new(first, move |i| self.ziggurat_at::<A>(seed, i, draw))
    }
}
