"""Exact rational dense-covariance witnesses, independent of factor projection."""

from fractions import Fraction
from itertools import permutations, product
from struct import pack, unpack


def contract(jacobian, covariance):
    """Direct four-index contraction of the supplied dense covariance."""
    n = len(covariance)
    return [
        [
            sum(
                Fraction(left[k]) * covariance[k][l] * right[l]
                for k, l in product(range(n), repeat=2)
            )
            for right in jacobian
        ]
        for left in jacobian
    ]


def main():
    covariance = [[4, 1], [1, 9]]
    factor = [[1, 1, 1, 1, 0, 0], [1, 0, 0, 0, 2, 2]]
    assert [[sum(a * b for a, b in zip(x, y)) for y in factor] for x in factor] == covariance
    assert contract([[1, 2], [3, -1]], covariance) == [[44, -1], [-1, 39]]
    for rho, expected in ((1, 0), (0, 8), (-1, 16)):
        assert contract([[1, -1]], [[4, 4 * rho], [4 * rho, 4]]) == [[expected]]
    for precision, code in ((24, "f"), (53, "d")):
        large = 2**precision
        rounded = lambda value: unpack(code, pack(code, value))[0]
        failures = 0
        for gradient in permutations((large, 1, -large)):
            assert contract([gradient], [[1] * 3 for _ in range(3)]) == [[1]]
            total = 0.0
            absorbed = False
            for term in gradient:
                result = rounded(total + term)
                absorbed |= (result == total and term != 0) or (result == term and total != 0)
                total = result
            if total != 1:
                failures += 1
                assert absorbed
        assert failures == 2
        print(f"binary precision {precision}: {failures}/6 naive permutations lose variance")
    # An exactly nonzero covariance below the binary64 representable range.
    tiny = Fraction(1, 2**1074)
    assert tiny * tiny > 0 and float(tiny * tiny) == 0.0
    # Future dense validation control: pairwise correlations in [-1, 1]
    # and nonnegative diagonal are not sufficient for PSD in dimension 3.
    rho = Fraction(-7, 8)
    assert 1 + 2 * rho**3 - 3 * rho**2 == Fraction(-675, 256)
    print("Exact dense reference, signed correlation and range witnesses passed.")


if __name__ == "__main__":
    main()
