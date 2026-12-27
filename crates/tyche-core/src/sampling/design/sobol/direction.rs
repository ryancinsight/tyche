//! Canonical direction-number table for the supported dimensions.

pub(super) const MAX_DIMENSIONS: usize = 1_024;
const BITS: usize = 32;

// Keep the original small kernels independent of the wide lookup table.
pub(super) const SMALL: [[u32; BITS]; 3] = [
    first_dimension(),
    from_parameters(0, [1]),
    from_parameters(1, [1, 3]),
];

// Consecutive dimensions share a Gray bit. Transpose once at compile time
// so wide samples read contiguous words. The linker can discard this static
// for fixed-width consumers of only the first three coordinates.
pub(super) static DIRECTIONS: [[u32; MAX_DIMENSIONS]; BITS] = transpose(&include!("joe_kuo.in"));

const fn transpose(columns: &[[u32; BITS]; MAX_DIMENSIONS]) -> [[u32; MAX_DIMENSIONS]; BITS] {
    let mut table = [[0; MAX_DIMENSIONS]; BITS];
    let mut dimension = 0;
    while dimension < MAX_DIMENSIONS {
        let mut bit = 0;
        while bit < BITS {
            let word = columns[dimension][bit];
            let diagonal = 1_u32 << (31 - bit);
            assert!(word & diagonal != 0 && word & (diagonal - 1) == 0);
            table[bit][dimension] = word;
            bit += 1;
        }
        dimension += 1;
    }
    table
}

const fn first_dimension() -> [u32; BITS] {
    let mut directions = [0; BITS];
    let mut bit = 0;
    while bit < BITS {
        directions[bit] = 1_u32 << (31 - bit);
        bit += 1;
    }
    directions
}

const fn from_parameters<const DEGREE: usize>(
    coefficient_bits: u32,
    initial: [u32; DEGREE],
) -> [u32; BITS] {
    let mut directions = [0; BITS];
    let mut bit = 0;
    while bit < DEGREE {
        directions[bit] = initial[bit] << (31 - bit);
        bit += 1;
    }

    while bit < BITS {
        let mut direction = directions[bit - DEGREE] ^ (directions[bit - DEGREE] >> DEGREE);
        let mut term = 1;
        while term < DEGREE {
            let coefficient = (coefficient_bits >> (DEGREE - 1 - term)) & 1;
            if coefficient == 1 {
                direction ^= directions[bit - term];
            }
            term += 1;
        }
        directions[bit] = direction;
        bit += 1;
    }
    directions
}
