//! Emit little-endian binary64 rows for `scripts/sobol_reference.py`.

use std::io::{self, Write};
use std::num::NonZeroU32;
use tyche_core::{RuntimeSobol, SobolDimensions, SobolRange, Unscrambled};

fn main() -> io::Result<()> {
    let mut out = io::BufWriter::new(io::stdout().lock());
    let width = SobolDimensions::new(1_024).expect("table width");
    let count = NonZeroU32::new(256).expect("positive block");
    let mut rows = vec![0.0; 256 * width.get()];
    for start in (0..16_384).step_by(256) {
        let span = SobolRange::new(start, count).expect("bounded block");
        RuntimeSobol::new(width, span, Unscrambled)
            .sample_unit_rows_into(&mut rows)
            .expect("complete block");
        for value in &rows {
            out.write_all(&value.to_le_bytes())?;
        }
    }
    out.flush()
}
