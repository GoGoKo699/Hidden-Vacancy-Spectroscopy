#!/usr/bin/env python3
"""Hidden-vacancy spectroscopy. Reproduce the four-site calculations with Python 3.10+.

Standard library only. Exact enumeration up to floating-point roundoff. The
simulator sums Born probabilities within each excitation sector before
averaging over independent loading and post-interaction erasure. The
estimator sees only the gradient and the distribution of final bit strings.
Indices in this file are 0-based. Strings are printed from site 1 to site 4.
"""
from itertools import combinations, product
from math import pi, sqrt, sin, atan, prod, log, ceil
from cmath import exp, phase
from functools import lru_cache

N = 4
SITES = tuple(range(N))
R = ((0, 0), (1, 1), (1, 0), (0, 1))
PAIRS = tuple(combinations(SITES, 2))
MASKS = tuple(range(1 << N))
FREQ = tuple((2*pi*x/3, 2*pi*y/3) for x, y in product(range(3), repeat=2))
QUARTER_TURN = (pi/2, 0.0)
TOL = 2.e-11


def subset(mask):
    return [i for i in SITES if mask >> i & 1]


def submasks(mask):
    return [m for m in MASKS if (m & mask) == m]


def array(v):
    return (v,)*N if isinstance(v, (float, int)) else tuple(v)


def profile(g):
    return tuple(x*g[0] + y*g[1] for x, y in R)


def twins(sign, a=pi/3, b=pi/2):
    # 12 and 34 are diagonals, 13 and 24 horizontal, 14 and 23 vertical.
    return tuple(b + sign*a*u for u in (0, 1, -1, -1, 1, 0))


def edge(theta, i, j):
    return theta[PAIRS.index(tuple(sorted((i, j))))]


@lru_cache(None)
def amplitudes(theta, angles, alpha):
    def value(m):
        sites = subset(m)
        E = sum(alpha[i] - angles[i] for i in sites)
        E += sum(edge(theta, i, j) for i, j in combinations(sites, 2))
        return exp(1j*E)
    return tuple(value(m) for m in MASKS)


@lru_cache(None)
def born(theta, angles, alpha, loaded):
    # chi is uniform. Only cross terms with equal excitation numbers survive.
    basis = submasks(loaded)
    amps = amplitudes(theta, angles, alpha)
    out = []
    for bright in basis:
        sectors = [0j]*(N+1)
        for m in basis:
            neg = ((loaded ^ bright) & m).bit_count()
            sectors[m.bit_count()] += (-1)**neg * amps[m]
        prob = sum(abs(z)**2 for z in sectors) / 4**loaded.bit_count()
        out.append((bright, prob))
    assert abs(sum(y for x, y in out)-1) < TOL
    return tuple(out)


def camera(theta, p, survival, angles, alpha=(0.,)*N, marked=False):
    p, survival = array(p), array(survival)
    out = [0.]*(256 if marked else 16)
    for loaded in MASKS:
        pr = prod(p[i] if loaded >> i & 1 else 1-p[i] for i in SITES)
        if not pr:
            continue
        for bright, prob in born(theta, angles, alpha, loaded):
            for y in submasks(bright):
                thin = prod(survival[i] if y >> i & 1 else 1-survival[i]
                            for i in subset(bright))
                idx = (loaded << 4) + y if marked else y
                out[idx] += pr*prob*thin
    assert abs(sum(out)-1) < TOL
    return out


def moment(P, sites):
    mask = sum(1 << i for i in sites)
    return sum(prob for y, prob in enumerate(P) if y & mask == mask)


def tv(P, Q):
    return sum(abs(a-b) for a, b in zip(P, Q))/2


def phase_error(x, y):
    return abs(phase(exp(1j*(x-y))))


def decode(frames):
    # All Fourier averages use the same nine gradients. No masks or parameters.
    def avg(fn):
        return sum(fn(angles, P) for angles, P in frames)/len(frames)
    B = [avg(lambda ang, P: moment(P, [j])) for j in SITES]
    w, loading, survival, delta = {}, [], [], {}
    for j in SITES:
        i, k, ell = rest = [t for t in SITES if t != j]
        for u, v in combinations(rest, 2):
            def harm(indices):
                return avg(lambda ang, P: exp(1j*(ang[u]-ang[v]))*moment(P, indices))
            D = harm([u, v])
            T = harm([u, v, j])
            if abs(T) < 1.e-12:
                raise ValueError("Degenerate triple, cannot self-calibrate")
            ratio = B[j]*D/T
            assert abs(ratio.real-1) < TOL
            w[j, u, v] = -ratio.imag
        x, y, z = w[j, i, k], w[j, k, ell], w[j, i, ell]
        if abs(z-x-y) < 1.e-12:
            raise ValueError("Degenerate triangle, cannot self-calibrate")
        q = sqrt(x*y*z/(z-x-y))
        loading.append(1-q)
        survival.append(2*B[j]/(1-q))
        for u, v in combinations(rest, 2):
            delta[j, u, v] = 2*atan(w[j, u, v]/q)
    return loading, survival, delta


def inversion_test(theta, p, s, nuisance):
    # Mixture of fixed local phases implements occupation-independent dephasing.
    frames = []
    for g in FREQ:
        angles = profile(g)
        laws = [camera(theta, p, s, angles, alpha) for alpha in nuisance]
        frames.append((angles, [sum(row)/len(laws) for row in zip(*laws)]))
    early, late, delta = decode(frames)
    d_err = max(phase_error(val, edge(theta, i, j)-edge(theta, k, j))
                for (j, i, k), val in delta.items())
    assert max(abs(x-y) for x, y in zip(array(p), early)) < TOL
    assert max(abs(x-y) for x, y in zip(array(s), late)) < TOL
    assert d_err < TOL
    print("Recovered loading   ", [round(x, 8) for x in early])
    print("Recovered survival  ", [round(x, 8) for x in late])
    print("Max error over 12 phase differences (rad): %.3g" % d_err)


def comparison(p, s, a=pi/3, g=QUARTER_TURN, marked=False):
    return tuple(camera(twins(sign, a), p, s, profile(g), marked=marked)
                 for sign in (1, -1))


def main():
    if not __debug__:
        raise RuntimeError("Run without optimization so all assertions are checked.")
    angles = (.131, .727, -.219, -1.609)
    assert tv(*(camera(twins(t), 1., 1., angles) for t in (1, -1))) < TOL
    for a, p, s, g in product((.01, .29, pi/3), (.13, .6, .75, .97, 1.),
                               (.42, 1.), FREQ+(QUARTER_TURN,)):
        P, Q = comparison(p, s, a, g)
        for size in (1, 2, 4):
            for sites in combinations(SITES, size):
                assert abs(moment(P, sites)-moment(Q, sites)) < TOL
        if p == 1:
            assert tv(P, Q) < TOL
        if g == QUARTER_TURN:
            predicted = 3/8 * abs(sin(a)+sin(2*a))*s**3 * p**3 * (1-p)
            assert abs(tv(P, Q)-predicted) < TOL
    print("All full-array, one-site, pair and TV tests passed.")
    print("Fixed gradient (pi/2,0), phases (30,90,150) degrees")
    print("p         s         bright/site     TV")
    for p, s in ((1., 1.), (1., .75), (.75, 1.), (.9, 5/6), (.65, .8), (.6, 1.)):
        P, Q = comparison(p, s)
        print("%8.5f  %8.5f  %8.5f        %.9f" % (p, s, p*s/2, tv(P, Q)))
    P, Q = comparison(.75, 1.)
    print("y1 y2 y3 y4       A             B")
    for idx, (u, v) in enumerate(zip(P, Q)):
        print(" ".join(str(idx >> i & 1) for i in SITES), "    %.9f   %.9f" % (u, v))
    coeff = sum(sqrt(u*v) for u, v in zip(P, Q))
    shots = ceil(log(.1)/log(coeff))
    print("Bhattacharyya coefficient: %.12f" % coeff)
    print("Sufficient frames for <=5%% equal-prior binary error: %d" % shots)
    print("P(bright on 1,2,3) =", [round(moment(x, [0, 1, 2]), 9) for x in (P, Q)])
    nuisance = [(0.,)*4, (.12, -.5, .6, .7), (-.41, .2, -.3, .39)]
    inversion_test(twins(1), .65, .8, nuisance)
    inversion_test(twins(-1), (.61,.68,.71,.52), (.84,.75,.94,.91), nuisance)
    inversion_test((.4,.2,1.2,.78,.93,.57), (.75,.61,.55,.84),
                   (.89,.84,.73,.67), nuisance)
    print("KL for a=0.05, ideal camera, gradient (pi/2,0)")
    for q in (.05, .025, .0125, .00625):
        def kl(marked):
            P, Q = comparison(1-q, 1., .05, marked=marked)
            return sum(u*log(u/v) for u, v in zip(P, Q) if u)
        print("q=%.5f   hidden=%.6g   marked=%.6g" % (q, kl(False), kl(True)))
    certificate()
    print("All checks passed.")


# ---- Fixed-gradient certificate. Exact integer arithmetic below. ----
def exact_twins(sign):
    """At p=3/4, s=1, return exact P(y) as (a+b sqrt(3))/2^19."""
    # One table unit is pi/6. Values below represent twice the cosine.
    cos2 = [(2,0), (0,1), (1,0), (0,0), (-1,0), (0,-1),
            (-2,0), (0,-1), (-1,0), (0,0), (1,0), (0,1)]
    theta = tuple(3+2*sign*u for u in (0, 1, -1, -1, 1, 0))
    E = [sum(edge(theta, i, j) for i, j in combinations(subset(m), 2))
         - 3*sum(R[i][0] for i in subset(m)) for m in MASKS]
    out = [[0, 0] for _ in MASKS]
    for loaded in MASKS:
        n = loaded.bit_count()
        # Loading weight 3^n/4^4, projection 4^-n, half cosine units.
        scale = 3**n * 2**(10-2*n)
        basis = submasks(loaded)
        for y in basis:
            for x in basis:
                for z in basis:
                    if x.bit_count() != z.bit_count():
                        continue
                    mult = scale*(-1)**(((x ^ z) & (loaded ^ y)).bit_count())
                    a, b = cos2[(E[x]-E[z]) % 12]
                    out[y][0] += a*mult
                    out[y][1] += b*mult
    return out


def certificate():
    from fractions import Fraction as F
    from math import isqrt
    # Classes and directions. A favors positive scores. Ties get a fair coin.
    score_type = (0, 1, -1, 0, -1, 0, 2, -3, 1, -2, 0, 3, 0, 3, -3, 0)
    den, unit = 2**19, 10**16
    A, B = exact_twins(1), exact_twins(-1)
    assert sum(a for a, b in A) == den and sum(b for a, b in A) == 0
    assert B == [[a, -b] for a, b in A]
    u = [0, 41808, 45360, 18576]
    v = [0, 1728, 3456, 1728]
    mult = [0, 2, 1, 2]
    for (a, b), t in zip(A, score_type):
        if t:
            assert (a, b) == (u[abs(t)], v[abs(t)]*(1 if t > 0 else -1))
        else:
            assert b == 0
    ties = sum(a for a, b in A if b == 0)
    assert ties == 192032

    def ceildiv(x, d):
        return -(-x//d)

    # Upper bound on both errors by symmetry. Every mass is rounded up.
    root = isqrt(3*unit**2)
    steps = [(0, ceildiv(ties*unit, den))]
    for t, w in enumerate([5, 9, 11], 1):
        for sign in (1, -1):
            r = root+(sign > 0)
            mass = ceildiv(mult[t]*(u[t]*unit+sign*v[t]*r), den)
            steps.append((w*sign, mass))
    dist = [unit]
    for _ in range(323):
        tmp = [0]*(len(dist)+22)
        for w, b in steps:
            for i, x in enumerate(dist):
                tmp[i+11+w] += x*b
        dist = [ceildiv(x, unit) for x in tmp]
    mid = len(dist)//2
    upper = F(2*sum(dist[:mid])+dist[mid], 2*unit)
    assert upper < F(1, 20)
    print("323-frame error upper bound, score 5/9/11: %.10f" % upper)

    # Minimum error = (1/2) sum sqrt(PQ) exp(-abs(log(P/Q))/2) for product laws.
    # Under normalized sqrt(PQ), log(P/Q)-cW has zero mean by sign symmetry.
    n, c = 322, F(34951312, 10**10)
    m0 = ties*unit//den
    weights = []
    variance_num = F(0)
    for t, w in enumerate([41, 76, 93], 1):
        # Directed mass for W=+w or W=-w, unnormalized, rounded down.
        mass = isqrt(unit**2 * mult[t]**2 * (u[t]**2-3*v[t]**2))//den
        weights.append((w, mass))
        # log ratio = 2 atanh(v sqrt(3)/u), via positive series with tail.
        lo = F(v[t]*root, u[t]*unit)
        hi = F(v[t]*(root+1), u[t]*unit)
        def part(z):
            return sum(2*z**j/j for j in range(1, 22, 2))
        L = part(lo)
        H = part(hi) + 2*hi**23/(23*(1-hi**2))
        err = max(abs(L-c*w), abs(H-c*w))
        variance_num += F(2*(mass+1), unit)*err**2
    lower_mass = F(m0+2*sum(z for w, z in weights), unit)
    upper_mass = lower_mass + F(7, unit)
    assert variance_num/lower_mass < F(1, 10000)**2
    assert upper_mass**n < F(26, 100) and n < 18**2

    # Keep just the nonnegative half by symmetry. Round each entry down.
    (i, a), (j, b), (k, d) = weights
    dist = [unit]
    for _ in range(n):
        ext = dist + [0]*(2*k)
        dist = [(m0*ext[t] + a*(ext[abs(t-i)]+ext[t+i])
                 + b*(ext[abs(t-j)]+ext[t+j])
                 + d*(ext[abs(t-k)]+ext[t+k]))//unit
                for t in range(len(dist)+k)]
    # exp(-c/2) >= 1-x+x^2/2-x^3/6, x=c/2. Accumulate by Horner's rule.
    x = c/2
    decay = int(unit*(1-x+x*x/2-x**3/6))
    total = 0
    for t in range(len(dist)-1, -1, -1):
        total = (2 if t else 1)*dist[t] + decay*total//unit
    # 1/2-Lipschitz bound for exp(-|x|/2), followed by Cauchy-Schwarz.
    correction = F(26, 100)*18*F(1, 10000)/4
    lower = F(total, 2*unit) - correction
    assert lower > F(1, 20)
    print("322-frame lower bound, any decision rule:  %.10f" % lower)
    print("95% binary accuracy threshold at this fixed setting: 323 frames.")


if __name__ == "__main__":
    main()
