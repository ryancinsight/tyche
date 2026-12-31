//! Hierarchical integration harness for the Tyche core uncertainty contracts.
//!
//! The leaf modules retain their original contract assertions untouched;
//! one Cargo target replaces the previous flat target-per-file topology
//! (9 binaries linking the provider per build). Nextest still isolates per
//! test, and the committed timeout/serial-group profile applies unchanged:
//! test-name filters match the trailing test name with or without the
//! harness module prefix.
//!
//! The harness installs the stack's shared `mnemosyne::counting`
//! allocator, so each leaf's allocation window counts allocations made
//! by the calling thread only.

use mnemosyne::counting::CountingAllocator;
use std::alloc::System;

#[global_allocator]
static ALLOCATOR: CountingAllocator<System> = CountingAllocator::new(System);

mod bagging;
mod bca_reference;
mod bootstrap;
mod bulk_sampling;
mod checked_mean_reference;
mod checked_moments_reference;
mod conformal_laws;
mod correlation_range;
mod covariance_reference;
mod discrete_sampling;
mod distribution_fixtures;
mod distribution_reference;
mod gum_reference;
#[cfg(feature = "hermes")]
mod hermes;
mod layout_allocation;
mod monte_carlo_reference;
mod morris_checked_reference;
mod order_reference;
mod permutation_laws;
mod propagation_reference;
mod quantile_reference;
mod reliability_reference;
mod resampling_reference;
mod sampling_laws;
mod shape_reference;
mod sobol_checked_reference;
mod sobol_design;
mod sobol_range;
mod statistics_laws;
mod statistics_reference;
mod stream_vectors;
mod study_contract;
