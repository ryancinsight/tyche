"""Compare sobol_vectors output to SciPy. Add --all-pairs for a full CD scan."""

import argparse

import numpy as np
from scipy.linalg.blas import dsyrk
from scipy.stats import qmc


def all_pairs(x):
    """Centered discrepancy via Gram matrices. Only store a block of point pairs."""
    n, width = x.shape
    a = np.abs(x - .5)
    h = 1 + .5 * a * (1 - a)
    linear = (13 / 12)**2 - (2 / n) * (h.T @ h)
    gram = np.zeros((width, width), order="F")
    # For each point pair form its kernel in every dimension, then accumulate
    # cross-products for each axis pair. Mirror off-diagonal points exactly once.
    for i in range(0, n, 16):
        j = i + 16
        g = 1 + .5 * (a[i:j, None] + a[None, :j] - abs(x[i:j, None] - x[None, :j]))
        rows, cols = np.triu_indices(16, 1)
        g[rows, i + cols] = 0
        g[np.arange(16), i + np.arange(16)] /= np.sqrt(2)
        gram = dsyrk(2 / n**2, g.reshape(-1, width).T, beta=1, c=gram, overwrite_c=1)
    return np.triu(linear + gram, 1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rows", help="little-endian binary64 file from sobol_vectors")
    parser.add_argument("--all-pairs", action="store_true")
    args = parser.parse_args()
    actual = np.fromfile(args.rows, dtype="<f8").reshape(16384, 1024)
    expected = qmc.Sobol(1024, scramble=False, bits=32).random_base2(14)
    np.testing.assert_array_equal(actual.view("<u8"), expected.view("<u8"))
    print(f"{actual.size} coordinates matched bitwise")
    x = actual[:4096]
    if args.all_pairs:
        cd = all_pairs(x)
        i, j = np.unravel_index(cd.argmax(), cd.shape)
        assert (i + 1, j + 1) == (198, 938)
        assert cd[i, j] < .001793
        np.testing.assert_allclose(cd[i, j], qmc.discrepancy(x[:, [i, j]]), atol=1e-12, rtol=0)
        print("all 523776 pairs scanned, maximum", cd[i, j])
    for left, right, bound in [(198, 938, .001793), (22, 1024, 2.75e-7),
                               (1023, 1024, 6e-7), (1, 2, 7.64e-8)]:
        cd = qmc.discrepancy(x[:, [left - 1, right - 1]])
        print(left, right, cd)
        assert cd < bound


if __name__ == "__main__":
    main()
