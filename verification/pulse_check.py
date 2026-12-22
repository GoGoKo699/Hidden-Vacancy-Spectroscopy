#!/usr/bin/env python3
"""Numerically check the eight-segment pulse schedule. Standard library only.

The pulse parameters use the two-level closure equation. Propagation instead
exponentiates the physical single-excitation Hamiltonian by a Taylor series.
No loaded-site information enters the drive schedule. This is a floating-point
check of the ideal blockade model, not an interval proof or a device benchmark.
"""
from cmath import exp
from itertools import combinations, product
from math import atan2, cos, pi, sin, sqrt

SITES = range(4)
# Zero-based indices. The horizontal edges are 13 and 24 in the text.
EDGES = ((0, 2, 1), (1, 3, 1), (1, 2, -1), (0, 3, -1))
A, B = pi / 3, pi / 2


def pulse(d):
    length = 2 * pi / sqrt(2 + d*d)
    r = sqrt(1 + d*d)
    x = r * length / 2
    beta = atan2(d * sin(x) / r, -cos(x))
    return d * length + 4*beta - A, length, pi + 2*beta


def parameters():
    lo, hi = 0.1, 0.2
    if not pulse(lo)[0] < 0 < pulse(hi)[0]:
        raise ArithmeticError("The phase root is not bracketed")
    for _ in range(55):
        mid = (lo + hi) / 2
        if pulse(mid)[0] < 0:
            lo = mid
        else:
            hi = mid
    residual, length, phase = pulse(mid)
    if abs(residual) > 1e-13:
        raise ArithmeticError("Phase root failed")
    return mid, length, phase


def segment(state, active, d, phi, length):
    # Entry zero is the input string. Each other entry excites one active
    # atom to r, retaining which atom, with no doubly excited state.
    # The inactive sites are idle. In exact arithmetic there is no residual
    # excitation on them after any completed pair of segments.
    c = exp(1j*phi) / 2
    out, term = state.copy(), state
    for order in range(1, 57):
        h = [0j] * 5
        for j in active:
            h[0] += c.conjugate() * term[j+1]
            h[j+1] = c * term[0] + d * term[j+1]
        term = [(-1j * length / order) * v for v in h]
        out = [x + y for x, y in zip(out, term)]
    return out


def main():
    d, length, xi = parameters()
    print(f"D={d:.15f}  length={length:.15f}  xi={xi:.15f}")
    leak = phase_error = twirl_error = 0.
    count = 0
    for sign in (1, -1):
        for mask in range(16):
            loaded = [j for j in SITES if mask >> j & 1]
            sectors = [[] for _ in range(5)]
            for bits in product((0, 1), repeat=len(loaded)):
                n = dict(zip(loaded, bits))
                state = [1+0j, 0j, 0j, 0j, 0j]
                for i, j, orientation in EDGES:
                    s = sign * orientation
                    active = [u for u in (i, j) if n.get(u) == 1]
                    for phi in (0., s * xi):
                        state = segment(state, active, s * d, phi, length)
                    leak = max(leak, sqrt(sum(abs(v)**2 for v in state[1:])))
                # Independently evaluate the six positive pair phases.
                angles = (B, B+sign*A, B-sign*A, B-sign*A, B+sign*A, B)
                theta = dict(zip(combinations(SITES, 2), angles))
                total = sum(theta[i, j]*n[i]*n[j] for i, j in combinations(loaded, 2))
                k = sum(bits)
                offset = B * k*(k-1)/2
                phase_error = max(phase_error, abs(state[0]*exp(1j*offset) - exp(1j*total)))
                sectors[k].append((state[0], exp(1j*total)))
                count += 1
            # Twirling keeps only equal-weight coherences. Compare them
            # before the common normalization factor 2**(-len(loaded)).
            for sector in sectors:
                for (u, v), (x, y) in product(sector, repeat=2):
                    twirl_error = max(twirl_error, abs(u*x.conjugate() - v*y.conjugate()))
    print(f"Checked {count} inputs across 16 masks and two maps.")
    print(f"Maximum excitation norm at pair boundaries: {leak:.3g}")
    print(f"Maximum return amplitude error after restoring offset: {phase_error:.3g}")
    print(f"Maximum unnormalized coherence error after twirling: {twirl_error:.3g}")
    if count != 2*3**4 or max(leak, phase_error, twirl_error) > 1e-11:
        raise ArithmeticError("Pulse verification failed")


if __name__ == "__main__":
    main()
