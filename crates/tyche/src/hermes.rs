//! Shared, explicitly selected Hermes transforms over the v2 counter schedule.

use core::marker::PhantomData;
use eunomia::NumericElement;
use hermes_simd::{Unaligned, dispatch_view};
use tyche_core::{
    Counter, Exponential, Seed, StandardNormal, StreamAlgorithm, StreamExhausted, UserDomain,
};

// Replay aliases for core's private standard-normal and exponential domains.
// These are intentionally the SAME addresses, not new sources of randomness.
// The integration tests compare against public per-address samplers by bits.
type Radius = UserDomain<{ u64::from_le_bytes(*b"normradi") }>;
type Angle = UserDomain<{ u64::from_le_bytes(*b"normangl") }>;
type Inversion = UserDomain<{ u64::from_le_bytes(*b"invEXP03") }>;

const BLOCK: usize = 128;

fn check(first: u64, len: usize) -> Result<(), StreamExhausted> {
    if let Some(last) = len.checked_sub(1) {
        let delta = u64::try_from(last).map_err(|_| StreamExhausted)?;
        first.checked_add(delta).ok_or(StreamExhausted)?;
    }
    Ok(())
}

/// Optional, stateless Hermes sampler for `f32` and `f64`.
///
/// Pass the first sample index and a fixed draw. Each pair consumes one
/// index. Split a buffer by advancing the index by the number of items
/// already written. All scratch storage is fixed-size and local to the call.
/// This preserves Box–Muller and exponential inversion, including rounding.
/// The explicitly selected Ziggurat sequences remain independent.
///
/// Enable `hermes` in the Git facade to use the shared logarithm and
/// sine/cosine kernels. Scratch arrays hold at most 640 scalars for
/// normals or 256 doubles for exponential inversion.
///
/// ```
/// use tyche::{HermesSampler, Seed, SplitMix64, StandardNormal};
/// let mut pairs = [[0.0; 2]; 257];
/// let seed = Seed::new(42);
/// HermesSampler::<f64, SplitMix64>::fill_pairs(seed, 7, 11, &mut pairs)?;
/// assert_eq!(pairs[0][0].to_bits(),
///     StandardNormal::<f64, SplitMix64>::at(seed, 7, 11).to_bits());
/// # Ok::<(), tyche::StreamExhausted>(())
/// ```
pub struct HermesSampler<T, A>(PhantomData<(T, A)>);

macro_rules! sampler {
    ($t:ident) => {
        impl<A: StreamAlgorithm> HermesSampler<$t, A> {
            /// Fill complete pairs in the order of [`StandardNormal::pair_at`].
            ///
            /// # Errors
            /// A range crossing the last u64 address returns [`StreamExhausted`]
            /// before modifying the destination.
            pub fn fill_pairs(
                seed: Seed,
                first: u64,
                draw: u64,
                out: &mut [[$t; 2]],
            ) -> Result<(), StreamExhausted> {
                Self::normal(seed, first, draw, out, |pair| pair)
            }

            /// Fill the scalar [`StandardNormal::at`] sequence.
            ///
            /// # Errors
            /// A range crossing the last u64 address returns [`StreamExhausted`]
            /// before modifying the destination.
            pub fn fill_normal(
                seed: Seed,
                first: u64,
                draw: u64,
                out: &mut [$t],
            ) -> Result<(), StreamExhausted> {
                Self::normal(seed, first, draw, out, |pair| pair[0])
            }

            #[inline]
            fn normal<U>(
                seed: Seed,
                first: u64,
                draw: u64,
                out: &mut [U],
                project: impl Fn([$t; 2]) -> U,
            ) -> Result<(), StreamExhausted> {
                check(first, out.len())?;
                let mut radii = [0.; BLOCK];
                let mut angles = [0.; BLOCK];
                let mut logs = [0.; BLOCK];
                let mut sine = [0.; BLOCK];
                let mut cosine = [0.; BLOCK];
                for (block, dst) in out.chunks_mut(BLOCK).enumerate() {
                    let start = first + (block * BLOCK) as u64;
                    let n = dst.len();
                    if n < 16 {
                        for (i, v) in dst.iter_mut().enumerate() {
                            *v = project(StandardNormal::<$t, A>::pair_at(
                                seed,
                                start + i as u64,
                                draw,
                            ));
                        }
                        continue;
                    }
                    for i in 0..n {
                        let index = start + i as u64;
                        radii[i] = Counter::<Radius, A>::open_unit::<$t>(seed, index, draw);
                        angles[i] = core::$t::consts::TAU
                            * Counter::<Angle, A>::unit::<$t>(seed, index, draw);
                    }
                    dispatch_view::<$t, Unaligned>(&radii[..n])
                        .expect("unaligned scalar fallback")
                        .ln_into(&mut logs[..n])
                        .expect("same block");
                    dispatch_view::<$t, Unaligned>(&angles[..n])
                        .expect("unaligned scalar fallback")
                        .sin_cos_into(&mut sine[..n], &mut cosine[..n])
                        .expect("same block");
                    for (i, v) in dst.iter_mut().enumerate() {
                        let radius = NumericElement::sqrt(-2. * logs[i]);
                        *v = project([radius * cosine[i], radius * sine[i]]);
                    }
                }
                Ok(())
            }

            /// Fill the inversion sequence of [`Exponential::sample_at`].
            /// Inversion uses binary64 even when storing binary32 samples.
            ///
            /// # Errors
            /// A range crossing the last u64 address returns [`StreamExhausted`]
            /// before modifying the destination.
            pub fn fill_exponential(
                law: &Exponential<$t>,
                seed: Seed,
                first: u64,
                draw: u64,
                out: &mut [$t],
            ) -> Result<(), StreamExhausted> {
                check(first, out.len())?;
                let rate = f64::from(law.rate());
                let mut uniform = [0_f64; BLOCK];
                let mut logs = [0_f64; BLOCK];
                for (block, dst) in out.chunks_mut(BLOCK).enumerate() {
                    let start = first + (block * BLOCK) as u64;
                    let n = dst.len();
                    if n < 16 {
                        for (i, v) in dst.iter_mut().enumerate() {
                            *v = law.sample_at::<A>(seed, start + i as u64, draw);
                        }
                        continue;
                    }
                    for (i, x) in uniform[..n].iter_mut().enumerate() {
                        *x = Counter::<Inversion, A>::open_unit(seed, start + i as u64, draw);
                    }
                    dispatch_view::<f64, Unaligned>(&uniform[..n])
                        .expect("unaligned scalar fallback")
                        .ln_into(&mut logs[..n])
                        .expect("same block");
                    for (v, x) in dst.iter_mut().zip(logs.iter()) {
                        *v = <$t as eunomia::FloatElement>::from_f64(-x / rate);
                    }
                }
                Ok(())
            }
        }
    };
}
sampler!(f32);
sampler!(f64);
