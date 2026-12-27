//! Random-access sampling and contiguous wide row generation.

use super::{
    SobolScramble,
    direction::{DIRECTIONS, LOW, MAX_DIMENSIONS, NEXT, SMALL},
    policy,
};

const UNIT_SCALE: f64 = 1.0 / 4_294_967_296.0;

#[inline]
pub(super) fn sample<const PARAMETERS: usize, S: SobolScramble>(
    point_index: u32,
    scramble: &S,
    output: &mut [f64],
) {
    if PARAMETERS > SMALL.len() {
        wide(point_index, PARAMETERS, scramble, output);
        return;
    }
    debug_assert_eq!(output.len(), PARAMETERS);
    let gray_code = point_index ^ (point_index >> 1);
    let [first, second, _, _] = gray_code.to_le_bytes();
    let low = &LOW[usize::from(first)];
    let next = &NEXT[usize::from(second)];
    let upper = gray_code & !0xffff;
    let high = if upper == 0 {
        [0; 3]
    } else {
        high_directions(upper)
    };
    for (dimension, coordinate) in output[..PARAMETERS].iter_mut().enumerate() {
        let raw = low[dimension] ^ next[dimension] ^ high[dimension];
        let word = raw ^ policy::shift(scramble, dimension);
        *coordinate = f64::from(policy::finish(scramble, dimension, word)) * UNIT_SCALE;
    }
}

// Keep the full-period fallback shared across policies and widths. Short
// prefixes need only two lookups, regardless of their Gray population.
#[inline(never)]
fn high_directions(mut active_bits: u32) -> [u32; 3] {
    let mut numerators = [0; 3];
    while active_bits != 0 {
        let bit = usize::try_from(active_bits.trailing_zeros())
            .expect("invariant: a u32 bit position fits in usize");
        for (dimension, numerator) in numerators.iter_mut().enumerate() {
            *numerator ^= SMALL[dimension][bit];
        }
        active_bits &= active_bits - 1;
    }

    numerators
}

#[inline]
fn emit<S: SobolScramble>(scramble: &S, state: &[u32], output: &mut [f64]) {
    for (dimension, (coordinate, &word)) in output.iter_mut().zip(state).enumerate() {
        *coordinate = f64::from(policy::finish(scramble, dimension, word)) * UNIT_SCALE;
    }
}

// Start directly at any index. Only one direction changes per subsequent
// row. The scratch is independent of the row count and never contains floats.
#[inline(never)]
pub(super) fn wide<S: SobolScramble>(start: u32, width: usize, scramble: &S, output: &mut [f64]) {
    if width <= 64 {
        fill(start, &mut [0; 64][..width], scramble, output);
    } else {
        fill(start, &mut [0; MAX_DIMENSIONS][..width], scramble, output);
    }
}

#[inline]
fn toggle(state: &mut [u32], bits: u32) {
    let bit = usize::try_from(bits.trailing_zeros()).expect("u32 bit index");
    for (word, direction) in state.iter_mut().zip(&DIRECTIONS[bit]) {
        *word ^= direction;
    }
}

#[inline]
pub(super) fn fill<S: SobolScramble>(
    start: u32,
    state: &mut [u32],
    scramble: &S,
    output: &mut [f64],
) {
    for (dimension, word) in state.iter_mut().enumerate() {
        *word = policy::shift(scramble, dimension);
    }
    let mut gray = start ^ (start >> 1);
    while gray != 0 {
        toggle(state, gray);
        gray &= gray - 1;
    }

    let mut index = start;
    for row in output.chunks_exact_mut(state.len()) {
        if index != start {
            toggle(state, index);
        }
        emit(scramble, state, row);
        // A validated range can wrap only after the final row.
        index = index.wrapping_add(1);
    }
}
