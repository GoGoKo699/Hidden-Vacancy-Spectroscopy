#!/usr/bin/env python3
"""Certify the 61-image threshold with exactly one uniformly hidden vacancy.

Use Python 3.10+ alongside check_hidden_vacancies.py. Each trial draws a
fresh missing site uniformly. The decoder does not receive that site.
All other settings match the fixed quarter-turn binary experiment.
Integer pairs represent a + b*sqrt(3). Float values only check the
independent Born calculation and display the certified error probabilities.
"""
from itertools import combinations
from math import sqrt

from check_hidden_vacancies import (
    MASKS, QUARTER_TURN, R, SITES, TOL, born, profile, submasks, twins,
)

DEN = 1024
# Masks count from site 1 in the least significant bit. Positive favors A.
SCORE = (0, 1, -1, 0, -1, 0, 2, -2, 1, -2, 0, 2, 0, 2, -2, 0)


def exact_images(sign):
    """Return image masses with denominator DEN, summing over four holes.

    Pair i,j share a column and k is alone. With x=+1 bright, -1 dark,
    the common phase removes the odd spin moments. At the quarter turn,
    E[x_i x_j] = 3/8. Each cross-column moment equals sign*side*sqrt(3)/8,
    with side +1 for a lone atom on the right and -1 on the left.
    The probability for a specified load and result includes the load
    weight 1/4 and the three-bit Fourier normalization 1/8.
    """
    out = [(0, 0)] * len(MASKS)
    for triple in combinations(SITES, 3):
        loaded = sum(1 << t for t in triple)
        i, j = next((u, v) for u, v in combinations(triple, 2)
                    if R[u][0] == R[v][0])
        k = next(t for t in triple if t not in (i, j))
        side = 2*R[k][0] - 1
        for y in submasks(loaded):
            xi, xj, xk = (1 if y & (1 << t) else -1 for t in (i, j, k))
            a, b = out[y]
            out[y] = (a + 32 + 12*xi*xj, b + 4*sign*side*xk*(xi+xj))
    return out


def check_images(sign, table):
    """Cross-check all 16 exact masses against a direct quantum calculation."""
    direct = [0.] * len(MASKS)
    for mask in MASKS:
        if mask.bit_count() == 3:
            for y, prob in born(twins(sign), profile(QUARTER_TURN),
                                (0.,)*len(SITES), mask):
                direct[y] += prob/4
    for (a, b), prob in zip(table, direct):
        assert abs((a+b*sqrt(3))/DEN - prob) < TOL
    assert sum(a for a, b in table) == DEN and sum(b for a, b in table) == 0


def class_masses():
    """Verify that the signed class is sufficient for the likelihood ratio."""
    A, B = exact_images(1), exact_images(-1)
    check_images(1, A)
    check_images(-1, B)
    assert B == [(a, -b) for a, b in A]
    steps = {}
    for t, (a, b) in zip(SCORE, A):
        # Every pattern at score t has the same b/a, including both
        # double and triple patterns in the class with |t|=2.
        u, v = steps.get(t, (0, 0))
        assert a*v == b*u
        steps[t] = u+a, v+b
    assert steps == {0: (336, 0), 1: (168, 16), -1: (168, -16),
                     2: (176, 32), -2: (176, -32)}
    return steps


def advance(dist, steps):
    """One exact convolution. Coordinates count signed class excesses."""
    result = {}
    for (i, j), (a, b) in dist.items():
        for t, (u, v) in steps.items():
            di = t if abs(t) == 1 else 0
            dj = t//2 if abs(t) == 2 else 0
            key = (i + di, j + dj)
            x, y = result.get(key, (0, 0))
            result[key] = x + a*u + 3*b*v, y + a*v + b*u
    return result


def certificate():
    if not __debug__:
        raise RuntimeError("Run without optimization so all assertions are checked.")
    steps = class_masses()
    dist = {(0, 0): (1, 0)}
    for n in range(1, 62):
        dist = advance(dist, steps)
        if n < 60:
            continue
        den = DEN**n
        assert sum(a for a, b in dist.values()) == den
        assert all(dist[-i, -j] == (a, -b) for (i, j), (a, b) in dist.items())

        # B reverses the signs. Each sequence with these excesses has the
        # same likelihood ratio, so the count law gives the full Bayes error.
        if n == 60:
            gain = sum(abs(b) for a, b in dist.values())
            assert 300*gain**2 < (9*den)**2
            print("60 images, minimum error: %.10f (> 5%%)" %
                  ((1-sqrt(3)*(gain/den))/2))
        else:
            # Choose A if the cumulative score i+2j is positive. A fair
            # decision on zero gives equal errors by reflection symmetry.
            gain = sum(b if i+2*j > 0 else -b if i+2*j < 0 else 0
                       for (i, j), (a, b) in dist.items())
            assert gain > 0 and 300*gain**2 > (9*den)**2
            print("61 images, score error:   %.10f (< 5%%)" %
                  ((1-sqrt(3)*(gain/den))/2))
    print("95% threshold for one uniform hidden vacancy at this setting: 61 images.")


if __name__ == "__main__":
    certificate()
