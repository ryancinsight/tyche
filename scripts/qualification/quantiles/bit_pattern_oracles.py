#!/usr/bin/env python3
"""Exact IEEE-754 fixture generation for quantile API qualification.

Inputs are first rounded to their actual f32/f64 representations. Results are
then computed from those representations using Fraction arithmetic and a
direct round-to-nearest, ties-to-even conversion. The f32 conversion never
passes through binary64, avoiding double rounding.
"""
from __future__ import annotations

import csv
import json
import math
import random
import struct
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
SPECS = {32: (23, 8, 127), 64: (52, 11, 1023)}


def to_bits_exact(value: Fraction, width: int) -> int:
    """Round a finite Fraction directly to binary32/binary64, ties to even."""
    fracbits, expbits, bias = SPECS[width]
    sign = (1 << (width - 1)) if value < 0 else 0
    q = abs(value)
    if not q:
        return sign
    n, d = q.numerator, q.denominator
    exponent = n.bit_length() - d.bit_length()
    if (n < (d << exponent)) if exponent >= 0 else ((n << -exponent) < d):
        exponent -= 1
    emin, emax = 1 - bias, bias
    spacing_power = max(exponent, emin) - fracbits
    if spacing_power >= 0:
        scaled_n, scaled_d = n, d << spacing_power
    else:
        scaled_n, scaled_d = n << -spacing_power, d
    significand, remainder = divmod(scaled_n, scaled_d)
    twice = remainder * 2
    if twice > scaled_d or (twice == scaled_d and significand % 2):
        significand += 1
    if significand == 0:
        return sign
    if significand < (1 << fracbits):
        return sign | significand
    exponent = max(exponent, emin)
    if significand == (1 << (fracbits + 1)):
        significand >>= 1
        exponent += 1
    if exponent > emax:
        return sign | (((1 << expbits) - 1) << fracbits)
    return sign | ((exponent + bias) << fracbits) | (significand - (1 << fracbits))


def from_bits(bits: int, width: int) -> float:
    return struct.unpack(">f" if width == 32 else ">d", bits.to_bytes(width // 8, "big"))[0]


def from_bits_fraction(bits: int, width: int) -> Fraction:
    return Fraction(from_bits(bits, width))


def hex_bits(bits: int, width: int) -> str:
    return f"{bits:0{width // 4}x}"


def expected(sample_bits: list[int], width: int, p: Fraction):
    # No signed-zero tie cases are emitted: selection explicitly permits those
    # ties to reorder. Numeric ordering otherwise uniquely specifies rank.
    y = sorted(sample_bits, key=lambda b: from_bits(b, width))
    n = len(y)
    product = n * p
    rank1 = max(0, -(-product.numerator // product.denominator) - 1)
    rank_floor = min(n - 1, product.numerator // product.denominator)
    h = (n - 1) * p
    j = h.numerator // h.denominator
    g = h - j
    if not g:
        linear_bits = y[j]
    else:
        value = (1-g) * from_bits_fraction(y[j], width) + g * from_bits_fraction(y[j+1], width)
        linear_bits = to_bits_exact(value, width)
    return y[rank1], y[rank_floor], linear_bits


def expected_float(sample_bits: list[int], width: int, probability: float):
    y = sorted(sample_bits, key=lambda b: from_bits(b, width))
    h = probability * (len(y) - 1)  # the API's explicitly rounded f64 rank
    j = min(len(y)-1, int(h))
    g = Fraction(h - j) if j != len(y)-1 else Fraction(0)
    if not g:
        return y[j], y[j]
    a, b = from_bits_fraction(y[j], width), from_bits_fraction(y[j+1], width)
    exact = to_bits_exact((1-g)*a + g*b, width)
    # Separate diagnostic for narrowing a binary64 weight before interpolation.
    native_g = from_bits_fraction(to_bits_exact(g, width), width)
    narrowed = to_bits_exact((1-native_g)*a + native_g*b, width)
    return exact, narrowed


def self_check():
    # Independent Python binary64 division; ordinary f32 cases also cross-check
    # hardware conversion, while an explicit tie case exposes double rounding.
    rng = random.Random(22117)
    for _ in range(10000):
        value = Fraction(rng.randrange(-(1 << 70), 1 << 70), rng.randrange(1, 1 << 64))
        expected64 = int.from_bytes(struct.pack(">d", float(value)), "big")
        assert to_bits_exact(value, 64) == expected64
        expected32 = int.from_bytes(struct.pack(">f", float(value)), "big")
        assert to_bits_exact(value, 32) == expected32
    midpoint = Fraction(1) + Fraction(1, 1 << 24)
    above = midpoint + Fraction(1, 1 << 80)
    # Python float() rounds above to exactly midpoint; f32 must round above up.
    assert to_bits_exact(above, 32) == 0x3f800001
    assert int.from_bytes(struct.pack(">f", float(above)), "big") == 0x3f800000
    for width in [32, 64]:
        fracbits, _, _ = SPECS[width]
        for bits in [1, 2, 3, (1 << fracbits)-1, 1 << fracbits, (1 << fracbits)+1]:
            value = from_bits_fraction(bits, width)
            assert to_bits_exact(value, width) == bits
            assert to_bits_exact(-value, width) == bits | (1 << (width-1))


def main():
    self_check()
    rational_input = json.loads((HERE / "exact_rational_fixtures.json").read_text())
    rational_rows = []
    float_rows = []
    maximum_denominator = (1 << 64)-1
    ps = [Fraction(0), Fraction(1,4), Fraction(1,2), Fraction(3,4), Fraction(1),
          Fraction(1,maximum_denominator), Fraction(maximum_denominator-1,maximum_denominator),
          Fraction(maximum_denominator//2,maximum_denominator),
          Fraction(maximum_denominator//2+1,maximum_denominator), Fraction(1,3), Fraction(2,3)]
    for width in [32, 64]:
        for i, item in enumerate(rational_input):
            bits = [to_bits_exact(Fraction(x), width) for x in item["samples"]]
            p = Fraction(item["p"])
            q1, qfloor, q7 = expected(bits, width, p)
            rational_rows.append([f"rational_{i}", width, ",".join(hex_bits(b,width) for b in bits),
                                  p.numerator, p.denominator, hex_bits(q1,width), hex_bits(qfloor,width), hex_bits(q7,width)])
        fracbits, expbits, _ = SPECS[width]
        maxbits = (((1 << expbits)-2) << fracbits) | ((1 << fracbits)-1)
        signbit = 1 << (width-1)
        maxvalue = from_bits_fraction(maxbits, width)
        minnormalbits = 1 << fracbits
        extreme_cases = {
            "opposite_max": [maxbits | signbit, maxbits],
            "positive_max": [to_bits_exact(maxvalue/2,width), maxbits],
            "negative_max": [maxbits | signbit, to_bits_exact(-maxvalue/2,width)],
            "same_max": [maxbits,maxbits],
            "zero_to_max": [0,maxbits],
            "subnormal_1_3": [1,3],
            "subnormal_1_2": [1,2],
            "subnormal_2_3": [2,3],
            "subnormal_0_1": [0,1],
            "subnormal_0_3": [0,3],
            "negative_subnormal_3_0": [signbit|3,0],
            "subnormal_0_4": [0,4],
            "negative_subnormal_3_1": [signbit|3,signbit|1],
            "negative_subnormal_2_1": [signbit|2,signbit|1],
            "opposite_subnormal": [signbit|3,3],
            "minsub_to_minnormal": [1,minnormalbits],
            "minnormal_boundary_span": [minnormalbits-1,minnormalbits+1],
            "minnormal_boundary_adjacent": [minnormalbits-1,minnormalbits],
            "opposite_minnormal": [signbit|minnormalbits,minnormalbits],
            "small_to_large": [1,maxbits],
        }
        for name, bits in extreme_cases.items():
            for p in ps:
                q1, qfloor, q7 = expected(bits,width,p)
                rational_rows.append([name,width,",".join(hex_bits(b,width) for b in bits),p.numerator,p.denominator,
                                      hex_bits(q1,width),hex_bits(qfloor,width),hex_bits(q7,width)])
            floating_ps = [0.0, math.ulp(0.0), math.ldexp(1.0,-150), math.ldexp(1.0,-80),
                           .25, math.nextafter(.5,0), .5, math.nextafter(.5,1), .75,
                           math.nextafter(1.0,0), 1.0, 1/3, math.nextafter(1/6,1), math.nextafter(5/6,0)]
            for p in floating_ps:
                exact,narrowed=expected_float(bits,width,p)
                pbits=int.from_bytes(struct.pack(">d",p),"big")
                float_rows.append([name,width,",".join(hex_bits(b,width) for b in bits),hex_bits(pbits,64),
                                   hex_bits(exact,width),hex_bits(narrowed,width)])
        # tyche #224: opposite-sign endpoints whose exact type-7 result is a
        # representable value near zero; a rounded endpoint sum erases it.
        if width == 64:
            near_zero_cases = {
                "opposite_near_zero_1": [0xC008000000000003, 0x3FF0000000000001],
                "opposite_near_zero_2": [0xC008000000000003, 0x3FF0000000000003],
                "opposite_near_zero_3": [0xC008000000000000, 0x3FF0000000000001],
            }
            for name, bits in near_zero_cases.items():
                for p in [Fraction(1, 4), Fraction(3, 4), Fraction(3, 8), Fraction(5, 8)]:
                    q1, qfloor, q7 = expected(bits, width, p)
                    rational_rows.append([name, width, ",".join(hex_bits(b, width) for b in bits),
                                          p.numerator, p.denominator, hex_bits(q1, width),
                                          hex_bits(qfloor, width), hex_bits(q7, width)])
        # Counterexamples for double rounding after subnormal normalization.
        # Dyadic denominators extend past u64, so u64-only coefficient routing
        # cannot qualify the complete binary64-weight contract.
        for exponent in [1, 2, 3, 8, 16, min(fracbits - 1, 24), fracbits - 1]:
            units = (1 << exponent) + 1
            p = math.nextafter(float(Fraction(1, 2 * units)), math.inf)
            bits = [0, units]
            exact, narrowed = expected_float(bits, width, p)
            assert exact == 1
            pbits = int.from_bytes(struct.pack(">d", p), "big")
            float_rows.append([f"subnormal_double_round_{exponent}", width,
                               ",".join(hex_bits(b, width) for b in bits),
                               hex_bits(pbits, 64), hex_bits(exact, width),
                               hex_bits(narrowed, width)])
    with (HERE/"rational_bit_fixtures.tsv").open("w",newline="") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(["case","width","samples_bits","p_numerator","p_denominator","type1_bits","floor_n_bits","type7_exact_bits"])
        w.writerows(rational_rows)
    with (HERE/"floating_bit_fixtures.tsv").open("w",newline="") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(["case","width","samples_bits","probability_f64_bits","type7_exact_bits","type7_narrowed_weight_bits"])
        w.writerows(float_rows)
    summary={"exact_rounding_self_checks":20000,"explicit_f32_double_rounding_case":"passed",
             "rational_bit_rows":len(rational_rows),"floating_bit_rows":len(float_rows),
             "nonfinite_expected_values":0,
             "contract":"Inputs rounded first to indicated width; expected interpolation is correctly rounded exact mathematics on those inputs. Production docs currently permit native weight rounding, so exact parity is an investigative target, not an asserted guarantee.",
             "signed_zero_note":"No mixed-sign zero tie samples; production selection explicitly leaves tie ordering unspecified. Negative underflow results retain sign in the oracle."}
    (HERE/"bit_fixture_summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary,indent=2))


if __name__=="__main__":
    main()
