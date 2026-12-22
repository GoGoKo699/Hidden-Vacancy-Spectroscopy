#!/usr/bin/env python3
"""Four-site reconstruction from final binary image probabilities, Python 3.10+.

Pass one population law per setting in profiles() order. Each law is a vector
of 16 probabilities indexed by sum(y[i] * 2**i), with site 1 in the low bit.
No loading masks, survival rates or local phase data enter recover(). This is
an exact-data inverse evaluated in floating point. Its tolerances are numerical
guards. They may reject exact data near a vanishing harmonic (including
phase differences near pi) or a degenerate triangle. No sampling errors
or confidence intervals are modeled.
"""
from cmath import exp
from itertools import combinations
from math import atan, fsum, isfinite, pi, prod, sqrt

from check_hidden_vacancies import (
    FREQ, MASKS, PAIRS, SITES, camera, edge, moment, phase_error, profile,
    subset, twins,
)

ALL = 15
DIAGONALS = ((0, 1), (2, 3))
ZERO = 1e-12   # reject small denominators and ill-conditioned comparisons
TOL = 1e-9     # absolute tolerance on reconstructed probabilities and radians


def profiles(count):
    """Return known offsets in radians, excluding the random common phase."""
    if count == 9:
        return [profile(g) for g in FREQ]
    if count == 19:
        return [tuple(2*pi*m*u/19 for u in (0, 1, 3, 8)) for m in range(19)]
    raise ValueError("Expected nine or nineteen image laws")


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def recover(laws):
    """Return 16 load masses, 4 survival rates and 12 relative phases.

    delta[j,i,k] is theta_ij - theta_kj in radians, i < k, zero-based.
    These comparisons connect all six bonds up to a common additive phase.
    """
    count = len(laws)
    angles = profiles(count)
    for row in laws:
        require(len(row) == 16 and all(isfinite(x) and x >= 0 for x in row)
                and abs(fsum(row)-1) < ZERO, "Invalid image law")

    def harmonic(mask, i=0, k=0):
        return sum(moment(row, subset(mask))*exp(1j*(a[i]-a[k]))
                   for row, a in zip(laws, angles))/count

    # With nine settings the observed four-site average includes an extra
    # exchange term. A clean diagonal determines the true constant instead.
    dc = [harmonic(m).real for m in MASKS]
    triple = {}
    for j in SITES:
        peers = ALL ^ (1 << j)
        require(dc[peers] > ZERO, "Missing three-site moment")
        for i, k in combinations(subset(peers), 2):
            triple[j, i, k] = harmonic(peers, i, k)/dc[peers]
    if count == 9:
        H = harmonic(ALL, 0, 1)
        require(abs(H) > ZERO, "Missing full-load diagonal")
        inv_dc = (triple[2, 0, 1]/H).real
        require(inv_dc > ZERO, "Invalid four-site constant")
        dc[ALL] = 1/inv_dc
    require(dc[ALL] > ZERO, "Missing four-site moment")

    w = {}
    for i, k in PAIRS:
        j, ell = [v for v in SITES if v not in (i, k)]
        if count == 19 or (i, k) in DIAGONALS:
            H = harmonic(ALL, i, k)
            require(abs(H) > ZERO, "Vanishing four-site harmonic")
            inv = dc[ALL]/H
        else:
            # Solve Re(z*inv) = Re(t*inv) = 1 for the complex inverse.
            z, t = triple[j, i, k], triple[ell, i, k]
            det = (z*t.conjugate()).imag
            require(abs(det) > ZERO, "Collinear triples. Try 19 profiles.")
            inv = 1j*(z-t).conjugate()/det
        for pivot in (j, ell):
            ratio = triple[pivot, i, k]*inv
            require(abs(ratio.real-1) < TOL, "Inconsistent real part")
            w[pivot, i, k] = -ratio.imag

    survival, delta = [], {}
    for j in SITES:
        peers = ALL ^ (1 << j)
        i, k, ell = subset(peers)
        x, y, z = w[j, i, k], w[j, k, ell], w[j, i, ell]
        require(abs(z-x-y) > ZERO, "Degenerate tangent triangle")
        q2 = x*y*z/(z-x-y)
        require(0 < q2 < 1, "Invalid conditional vacancy probability")
        q = sqrt(q2)  # vacancy at j given that all other sites loaded
        s = 2*dc[ALL]/(dc[peers]*(1-q))
        require(0 < s <= 1+TOL, "Invalid survival probability")
        survival.append(s)
        for u, v in combinations(subset(peers), 2):
            delta[j, u, v] = 2*atan(w[j, u, v]/q)

    # Remove late thinning, then invert the sums over supersets in place.
    masses = [dc[m]*prod(2/survival[i] for i in subset(m)) for m in MASKS]
    for i in SITES:
        bit = 1 << i
        for m in MASKS:
            if not (m & bit):
                masses[m] -= masses[m | bit]
    require(min(masses) >= -TOL and abs(fsum(masses)-1) < TOL,
            "Invalid recovered mask law")
    return masses, survival, delta


def simulate(count, theta, masses, survival, phases):
    """Mix the independent Born simulator over exact loads and local fields."""
    rows = []
    for angles in profiles(count):
        row = [0.]*16
        for mask, weight in enumerate(masses):
            if weight:
                fixed = tuple((mask >> i) & 1 for i in SITES)
                for alpha in phases:
                    P = camera(theta, fixed, survival, angles, alpha)
                    for y in MASKS:
                        row[y] += weight*P[y]/len(phases)
        rows.append(row)
    return rows


def check(name, theta, masses, survival, phases, reject=None):
    reject = reject or {}
    for count in (9, 19):
        rows = simulate(count, theta, masses, survival, phases)
        try:
            law, rates, delta = recover(rows)
        except ValueError as exc:
            if count not in reject or str(exc) != reject[count]:
                raise
            print(f"{name}, {count} profiles, expected rejection ({exc})")
            continue
        assert count not in reject and len(delta) == 12
        errors = (max(abs(law[m]-masses[m]) for m in MASKS),
                  max(abs(rates[i]-survival[i]) for i in SITES),
                  max(phase_error(d, edge(theta, i, j)-edge(theta, k, j))
                      for (j, i, k), d in delta.items()))
        assert max(errors) < TOL
        print(f"{name}, {count} profiles, max errors (mask, survival, radians)",
              *(f"{err:.3g}" for err in errors))


def main():
    if not __debug__:
        raise RuntimeError("Run without optimization so all assertions are checked.")
    phases = [(0.,)*4, (.12, -.5, .6, .7), (-.41, .2, -.3, .39)]
    # Residues of all balanced exchanges, including zero, on the cyclic scan.
    labels = (0, 1, 3, 8)
    pair = {(labels[i]-labels[k]) % 19 for i in SITES for k in SITES if i != k}
    four = {(2*(labels[i]+labels[k])-sum(labels)) % 19 for i, k in PAIRS}
    assert {0} | pair | four == set(range(19))
    weights = (1, 5, 4, 3, 9, 5, 1, 8, 2, 1, 6, 7, 3, 4, 11, 15)
    correlated = [v/sum(weights) for v in weights]
    assert weights[0]*weights[3] != weights[1]*weights[2]
    check("Correlated", (.2, .61, 1.6, 1.03, .7, .22), correlated,
          (.82, .75, .94, .91), phases)
    independent = [3**m.bit_count()/256 for m in MASKS]
    for sign in (1, -1):
        check(f"Independent {sign:+d}", twins(sign), independent, (1.,)*4, phases)
    # Additive bond phases make both normalized triples identical on each
    # repeated baseline under equal independent loading.
    local = (0., .25, .63, 1.24)
    check("Collinear", tuple(local[i]+local[k] for i, k in PAIRS),
          independent, (1.,)*4, phases, reject={9: "Collinear triples. Try 19 profiles."})
    # With exactly three atoms, the four-bright harmonic is absent.
    uniform_three = [.25 if m.bit_count() == 3 else 0. for m in MASKS]
    check("One uniform vacancy", twins(1), uniform_three, (1.,)*4,
          [(0.,)*4], reject={9: "Missing full-load diagonal",
                             19: "Missing four-site moment"})
    print("All reconstruction checks passed.")


if __name__ == "__main__":
    main()
