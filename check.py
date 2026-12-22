"""Numerical checks for "The modularity of preferential attachment graphs".

Python 3, standard library only. Usage: python check.py [seed]
The program stops with an error if a check fails. The conditional probabilities in Lemma 11 are compared in exact
arithmetic; all other checks use floating point numbers. They test the formulas and prove nothing.
"""
import math
import random
import sys
from fractions import Fraction

LN2 = math.log(2)


# ---------------------------------------------------------------- random graphs
def targets(n, h, delta, rng, model="affine"):
    """Targets (mini-vertices, 1-based) of the N = hn edges. delta=None means uniform attachment."""
    N = n * h
    tg = [0] * (N + 1)
    for t in range(1, N + 1):
        if model == "affine":
            if delta is None:
                tg[t] = rng.randint(1, t)
            elif rng.random() * ((2 + delta) * t - 1) < (1 + delta) * t:
                tg[t] = rng.randint(1, t)
            else:
                tg[t] = tg[rng.randint(1, t - 1)]
        elif model == "tilde":             # the first loop counts once, no other loops
            if t == 1:
                tg[t] = 1
            else:                          # half-edges: 1, then (source, target) of steps 2..t-1
                r = rng.randint(1, 2 * t - 3)
                tg[t] = r if r <= t - 1 else tg[r - t + 2]
        else:                              # "batch": degrees before the vertex arrives
            m = (t - 1) // h * h
            if m == 0:
                tg[t] = 1
            else:
                r = rng.randint(1, 2 * m)
                tg[t] = r if r <= m else tg[r - m]
    return tg


def check_identity(rng):
    """Lemma 11 (the condition of Definition 10, exact) and Lemma 12 (the identity, with the stated constants)."""
    worst = 0.0
    cases = [("affine", d) for d in (Fraction(-9, 10), Fraction(-1, 2), Fraction(0), Fraction(1, 2), Fraction(4), None)]
    cases += [("tilde", Fraction(0)), ("batch", Fraction(0))]
    for model, delta in cases:
        beta = Fraction(0) if delta is None else 1 / (2 + delta)
        for _ in range(12):
            n, h = rng.choice([5, 20, 60]), rng.choice([1, 2, 5])
            N = n * h
            K = {"affine": 1, "tilde": 2, "batch": h}[model]
            tg = targets(n, h, None if delta is None else float(delta), rng, model)
            if rng.random() < 0.5:
                S = [int(rng.random() < 0.4) for _ in range(n)]
            else:
                cut = rng.randint(1, n)
                S = [int(v < cut) for v in range(n)]
            A = B = e = Vm = 0
            M = Z = 0.0
            for t in range(1, N + 1):
                a, b = S[(t - 1) // h], S[(tg[t] - 1) // h]
                if (t - 1) % h == 0:
                    Vm, m = A + B, t - 1
                p = ((1 - beta) * A + beta * B) / t
                q = (beta * A + (1 - beta) * B) / t
                if model == "affine":
                    P = Fraction(A + a, t) if delta is None else ((1 + delta) * (A + a) + B) / ((2 + delta) * t - 1)
                elif model == "tilde":
                    P = Fraction(a) if t == 1 else Fraction(A + B - S[0], 2 * t - 3)
                else:
                    P = Fraction(S[0]) if m == 0 else Fraction(Vm, 2 * m)
                assert abs(P - p) <= Fraction(K, t), (model, delta, t)
                M += float((a - q) * (b - P))
                e += a * b
                A += a
                B += b
                if t < N:
                    Z += ((A - B) / t) ** 2
            Z = (A - B) ** 2 / (2 * N) + float(1 - beta) * Z
            D = e - (A + B) ** 2 / (4 * N)
            R = abs(D - M - (0.5 - float(beta)) * Z)
            bound = ((1 if beta == Fraction(1, 2) else 2) + K) * (1 + math.log(N))
            assert R <= bound, (model, delta, R, bound)
            worst = max(worst, R / bound)
    print("identity: 96 random cases, largest |R| / bound = %.3f" % worst)


# ---------------------------------------------------------------- the functions c and g
def c_Q(y, lam):
    """c(y) and Q from a quadratic equation in exp(c)."""
    if y > 0.5:
        c, Q = c_Q(1 - y, lam)
        return -c, Q
    a, b, c0 = (1 - y) * math.exp(lam * y), 2 * y - 1, -y * math.exp(lam * (1 - y))
    if y == 0:
        return 0.0, 1.0
    E = (-b + math.sqrt(b * b - 4 * a * c0)) / (2 * a)
    return math.log(E), 1 - y + y * math.exp(lam * (1 - y)) / E


def g(y, lam):
    c, Q = c_Q(y, lam)
    return math.log(Q) - lam * y * (1 - y) - c * (1 - 2 * y)


def check_g():
    """Lemma 13 and the one-step identity in Lemma 14."""
    d1 = d2 = d3 = 0.0
    for lam in (0.1, 0.5, 1, 2, 4, 6):
        for i in range(1, 100):
            y = i / 100
            c, Q = c_Q(y, lam)
            s = 1e-5
            d1 = max(d1, abs((g(y + s, lam) - g(y - s, lam)) / (2 * s) - 2 * c))
            for a in (0, 1):
                L = [lam * (a - y) * (b - y) - c * (a + b - 2 * y) - g(y, lam) for b in (0, 1)]
                d2 = max(d2, abs(y * math.exp(L[1]) + (1 - y) * math.exp(L[0]) - 1))
        top = max(g(i / 200, lam) for i in range(201))
        d3 = max(d3, abs(top - math.log(math.cosh(lam / 4))))
    print("g' = 2c: error %.1e; one step = 1: error %.1e; max g: error %.1e" % (d1, d2, d3))
    assert d1 < 1e-5 and d2 < 1e-12 and d3 < 1e-12


def I(r):
    return ((1 + r) * math.log(1 + r) + ((1 - r) * math.log(1 - r) if r < 1 else 0)) / 2


def r_of(h):
    lo, hi = 0.0, 1.0
    for _ in range(80):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if I(mid) < LN2 / h else (lo, mid)
    return hi


def check_negative():
    """The one-step inequality in the proof of Theorem 6, at lambda = 4 artanh(r_h) and large h, on a grid."""
    for delta, h in ((-0.2, 10), (-0.5, 30), (-0.7, 100)):
        lam, gam, worst = 4 * math.atanh(r_of(h)), -delta / (2 * (2 + delta)), -9.0

        def phi(y):
            c, _ = c_Q(y, lam)
            return gam * ((math.exp(lam * (1 - y) - c) - 1) / (1 - y) if y < 0.5 else (math.exp(lam * y + c) - 1) / y)

        for i in range(31):
            for j in range(31):
                y, z = (i + j) / 60, (i - j) / 30
                if i == j or not 0.001 < y < 0.999:
                    continue
                p, (c, Q), f = y - gam * z, c_Q(y, lam), phi(y)
                fp = (phi(y + 1e-5) - phi(y - 1e-5)) / 2e-5
                for a in (0, 1):
                    E = 0.0
                    for b in (0, 1):
                        L = lam * (a - y) * (b - y) - c * (a + b - 2 * y) - g(y, lam)
                        E += (p if b else 1 - p) * math.exp(L - f * z * z / 2 + f * z * (a - b) + fp * z * z * (a + b - 2 * y) / 4)
                    worst = max(worst, (E - 1) / (z * z))
        print("delta = %.1f, h = %d: largest (E - 1)/z^2 = %.4f" % (delta, h, worst))
        assert worst < 0


# ---------------------------------------------------------------- tables
def mean_max(h, k):
    """Mean of the largest of k multinomial counts, h balls."""
    def mul(x, y):
        z = [0.0] * min(h + 1, len(x) + len(y) - 1)
        for i, u in enumerate(x):
            for j, v in enumerate(y):
                if i + j <= h:
                    z[i + j] += u * v
        return z
    s = 0.0
    for m in range(h):
        base, r, e = [1 / math.factorial(j) / k ** j for j in range(m + 1)], [1.0], k
        while e:
            if e & 1:
                r = mul(r, base)
            e >>= 1
            if e:
                base = mul(base, base)
        s += 1 - (r[h] if len(r) > h else 0.0) * math.factorial(h)
    return s


def check_tables():
    up = {2: 7800, 3: 6521, 4: 5710, 5: 5140, 6: 4712, 7: 4376, 8: 4102, 10: 3680, 20: 2618, 50: 1662}
    down = {2: 5000, 3: 3333, 4: 2893, 5: 2623, 6: 2381, 7: 2173, 8: 1999, 10: 1778, 20: 1228, 50: 762}
    parts = {4: 6, 5: 7, 6: 8, 7: 9, 8: 9, 10: 7, 20: 6, 50: 6}
    for h in up:
        r = r_of(h)
        assert math.ceil(r * 1e4) == up[h], (h, r)
        assert r < math.sqrt(2 * LN2 / h)
        if h <= 3:
            vals = [mean_max(h, k) / h - 1 / k for k in (10, 100, 1000)]
            assert vals == sorted(vals) and 0 < 1 / h - vals[-1] < 1e-3, vals
            assert down[h] == math.floor(1e4 / h)
            print("h = %2d: r_h = %.5f, l_h -> 1/h" % (h, r))
        else:
            v, k = max((mean_max(h, k) / h - 1 / k, k) for k in range(2, 11 if h == 50 else 31))
            assert math.floor(v * 1e4) == down[h] and k == parts[h], (h, v, k)
            print("h = %2d: r_h = %.5f, l_h >= %.5f (k = %d)" % (h, r, v, k))
    m = []
    for k in range(2, 9):                  # mean of the maximum of k standard normal variables
        s, x, d = 0.0, -9.0, 0.002
        while x < 9:
            s += x * k * (0.5 * (1 + math.erf(x / 2 ** 0.5))) ** (k - 1) * math.exp(-x * x / 2) / math.sqrt(2 * math.pi) * d
            x += d
        m.append(s / k ** 0.5)
    assert max(m) == m[3] and 0.5200 < m[3] < 0.5201 and 0.3989 < m[0] < 0.3990
    print("m_k / sqrt(k), k = 2..8: " + " ".join("%.4f" % x for x in m))


def nu(c, beta):
    return c + c / 2 * math.log(1 / c) if beta == 0 else (c ** (1 - beta) - (1 - 2 * beta) * c) / (2 * beta)


def interval_score(cuts, beta):
    """Score of the partition of [0,1] into the intervals with the given end points."""
    pts, s = [0.0] + cuts + [1.0], 0.0
    for a, c in zip(pts, pts[1:]):
        if a == 0:
            inner, vol = c, nu(c, beta)
        else:
            inner = c - a - (a * math.log(c / a) if beta == 0 else a ** (1 - beta) * (c ** beta - a ** beta) / beta)
            vol = nu(c, beta) - nu(a, beta)
        s += inner - vol * vol
    return s


def check_age(rng):
    table = {0.5: (191, 372), 1: (201, 588), 2: (213, 830), 4: (223, 1047), 8: (231, 1204), None: (241, 1417)}
    for delta, (c0, v0) in table.items():
        beta = 0 if delta is None else 1 / (2 + delta)
        v, c = max((2 * (c - nu(c, beta) ** 2), c) for c in (i / 5000 for i in range(1, 5000)))
        print("delta = %s: best c = %.4f, 2(c - nu(c)^2) = %.5f" % (delta, c, v))
        assert abs(c - c0 / 1000) < 0.0011 and math.floor(v * 1e4) == v0
        assert v <= (0.5 - beta) * 2 * (1.5 - beta)
        assert abs(interval_score([c], beta) - v) < 1e-12
    three = interval_score([0.155, 0.331], 0)
    print("uniform attachment, cuts 0.155 and 0.331: %.5f" % three)
    assert 0.1445 <= three < 0.1446
    for delta in (-0.5, 0.0, 0.5, 4.0, None):
        beta, n, h = 0 if delta is None else 1 / (2 + delta), 3000, 20
        N, tg = n * h, targets(n, h, delta, rng)
        e, vol, cut = 0, N // 4, N // 4
        for t in range(1, N + 1):
            if tg[t] <= cut:
                vol += 1
                e += t <= cut
        sim, lim = 2 * (e / N - (vol / (2 * N)) ** 2), 2 * (0.25 - nu(0.25, beta) ** 2)
        print("oldest quarter, delta = %s: simulated %.4f, limit %.4f" % (delta, sim, lim))
        assert abs(sim - lim) < 0.02


if __name__ == "__main__":
    rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
    check_identity(rng)
    check_g()
    check_negative()
    check_tables()
    check_age(rng)
    print("all checks passed")
