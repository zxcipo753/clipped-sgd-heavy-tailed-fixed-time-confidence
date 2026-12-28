#!/usr/bin/env python3
"""Finite checks for fixed-time confidence exponents in clipped SGD.

Run with Python 3.9 or later and assertions enabled. The exact checks use
rational arithmetic. Large block parameters are tested in logarithmic form.
The auxiliary comparisons are regression tests, separate from the theorem.
"""
import math
from fractions import Fraction as F
from itertools import product


def clip(x, r):
    return min(r, max(-r, x))


def huber(x, s):
    return x * x / 2 if abs(x) <= s else abs(x) * s - s * s / 2


def exponents():
    count = 0
    for q in map(F, [2, "21/10", "5/2", 3, 4, 5, 8, 17, 101, 1001]):
        p = q / (q - 1)
        beta, alpha = 2 / (2 * q + 1), 1 / q
        assert (q - 1) * (2 - p) == q - 2 and q * (p - 1) == p
        assert 1 / q - beta * (F(3, 2) - 1 / p) - beta / (2 * p) == 0
        last = q
        for d in range(1, 33):
            A = (q - 1) / (2 * (1 - pow(q, -d)))
            levels = [(1 - pow(q, j - d)) / (2 * (1 - pow(q, -d))) for j in range(d + 1)]
            assert levels[0] == F(1, 2) and levels[-1] == 0
            assert all(q * x - y == A for x, y in zip(levels, levels[1:]))
            assert (q - 1) / 2 < A < last
            assert 1 + 2 * A == q + (q - 1) / (pow(q, d) - 1)
            assert 1 / q - 1 / (1 + 2 * A) == (q - 1) / (q * (pow(q, d + 1) - 1))
            last = A
            if d == 1:
                assert A == q / 2
            if q == 2 and d == 2:
                assert alpha / (1 + 2 * A) == F(3, 14)
            z = (1 + 2 * A) / (2 * q + 1)
            assert 1 - z == beta * (q - A)
            for i in range(1, 11):
                r = beta + (alpha - beta) * F(i, 10)
                f = (2 * q + 1) * r - 2
                assert 0 < q * f <= 1 and (1 - q * f) * beta + q * f * alpha == r
                assert r - z * f / (1 + 2 * A) == beta
                for m in (1, q, q + 1):
                    assert q * f / (q * m) == f / m
                c = F(99, 100) * f / (1 + 2 * A)
                u = (beta + r - z * c) / 2
                assert u - r + z * c < 0 and 1 - u * (q + F(1, 2)) < 0
                assert 1 - z - (q - A) * u < 0
                count += 1
    print("Exact exponent cases", count)


def dimension_witnesses():
    """Choose a finite dimension for powers strictly below the uniform one."""
    cases = 0
    for q in map(F, (2, "21/10", "5/2", 3, 6, 101)):
        for fraction in (F(1, 100), F(1, 2), F(1)):
            f = fraction / q
            for digits in (1, 3, 6, 12, 24):
                c = (1 - F(1, pow(10, digits))) * f / q
                threshold = 1 + (q - 1) * c / (f - q * c)
                d = 1
                while pow(q, d) <= threshold:
                    d += 1
                lower = f / (q + (q - 1) / (pow(q, d) - 1))
                assert lower > c
                assert f / q - lower == f * (q - 1) / (q * (pow(q, d + 1) - 1))
                assert d > 1 or lower == f / (q + 1)
                if d > 1:
                    assert f / (q + (q - 1) / (pow(q, d - 1) - 1)) <= c
                cases += 1
    print("Finite dimension witnesses", cases)


def packing_coupling():
    """Enumerate first hits and zero-fed outputs on a disjoint finite grid.

    A query names the single ball it probes. A successful coin at that
    ball gives a nonzero reply. After a hit the example follows the hit.
    """
    cases = 0
    for m in (2, 3, 5, 9):
        for horizon in (1, 2, 4, 6):
            for p_hit in (F(1, 8), F(1, 2)):
                informative = silent_success = mass = F(0)
                for seed in range(m):
                    # Neither the center nor the coins enter this path.
                    zero_path = [(seed + t * t) % m for t in range(horizon)]
                    zero_output = (seed + horizon) % m
                    for center in range(m):
                        for coins in product((0, 1), repeat=horizon):
                            ones = sum(coins)
                            weight = (
                                pow(p_hit, ones) * pow(1 - p_hit, horizon - ones) / (m * m)
                            )
                            first = None
                            for t, coin in enumerate(coins):
                                query = zero_path[t] if first is None else first
                                if coin and query == center:
                                    first = query
                            output = zero_output if first is None else first
                            hits = sum(
                                coin and x == center for x, coin in zip(zero_path, coins)
                            )
                            assert (first is not None) == (hits > 0)
                            informative += weight * (first is not None)
                            silent_success += weight * (first is None and output == center)
                            mass += weight
                            cases += 1
                assert mass == 1
                assert informative <= horizon * p_hit / m
                assert silent_success <= F(1, m)
    print("Seed, center and coin paths for the packing bound", cases)


def far_tree():
    # q=3, p=3/2, two dimensions, K=4096. All probabilities rational.
    b, K = F(1, pow(2, 24)), 4096
    m = 8 * b
    D, E = F(1, 4096), F(1, 512)
    s, t = b / D, b / E
    P, Q, U = [K * pow(x, 3) for x in (m, s, t)]
    assert D * D == b and pow(E, 8) == pow(b, 3) and Q * E == U
    assert 2 * P + Q + U < 1 and 4 * (2 + 2 + 1) < math.isqrt(K)
    probs = [P / 2, P / 2, Q, P, U, 1 - 2 * P - Q - U]

    # One transverse derivative, a far positive type, and translated positive type.
    def law(x, y, u):
        l = clip(x - 1, m) if u is None else min(t, max(-m, x - u - m))
        r = clip(y, s)
        vs = [(min(l, 0) / P, sgn * m / P) for sgn in (1, -1)]
        vs += [
            (0, r / Q),
            (max(l, 0) / P if u is None else 0, 0),
            (max(l, 0) / U if u is not None else 0, 0),
            (0, 0),
        ]
        assert sum(a * v[0] for a, v in zip(probs, vs)) == l
        assert sum(a * v[1] for a, v in zip(probs, vs)) == r
        return vs

    # A history-dependent scalar, including resets and an overshoot.
    def move(x, y, g, i):
        gx, gy = g
        if gx < 0:
            c = [D, F(1, 8), F(3, 4), F(1, 4)][i] / abs(gx)
        elif gx > 0:
            c = abs(x) / gx
        elif gy:
            c = abs(y / gy)
        else:
            c = 0
        return x - c * gx, y - c * gy

    weights = [F(2), F(3, 2), F(5, 4), F(1)]
    states = [(F(0), F(0), F(0), False, F(1))]
    bad = ent = ex = residual = displacement = F(0)
    for i, w in enumerate(weights):
        new = []
        e = out = F(0)
        for x, y, M, old, pr in states:
            for j, (prob, g) in enumerate(zip(probs, law(x, y, None))):
                xn, yn = move(x, y, g, i)
                Mn = min(F(1, 2), max(M, xn))
                L = Mn - M
                B = huber(yn, s) > b * w
                mass = pr * prob
                v0, v1 = 4 * D * w, 4 * E * w
                if L:
                    assert j < 2 and L <= abs(yn - y)
                if L > v0:
                    assert old or B
                assert L <= v0 * (j < 2) + v1 * (L > v0) + max(0, L - v1)
                if L > v1:
                    # The extreme target gives the smallest right loss.
                    for u in (M, (M + Mn - v1) / 2, Mn - v1):
                        assert x <= u and law(x, y, u)[j] == g
                        assert xn > u + m and huber(xn - u - m, t) > b * w
                    residual += mass * (L - v1)
                displacement += mass * L
                e += mass * (B and not old)
                out += mass * (old and not B)
                new.append((xn, yn, Mn, B, mass))
        now = sum(z[4] for z in new if z[3])
        assert now - bad == e - out and out <= bad * (P + Q)
        ent += 4 * E * w * e
        ex += 4 * E * w * out
        states, bad = new, now
    assert sum(z[-1] for z in states) == 1 and residual > 0
    assert displacement == sum(z[2] * z[4] for z in states)
    assert ent >= ex and ex > 0
    print("Translated-target and transverse oracle leaves", len(states))


def record_tree():
    # Rescale epsilon for stress testing. Use synthetic conditional costs with
    # E[A] <= epsilon * eta times h or 1, rather than floating-point samples.
    b, h, eps = F(1, 4096), F(1, 2), F(1, 16)
    q = 3
    a, D = eps * h * pow(b, q - 1), eps * pow(b, q - 1) * pow(h, 2 - q)
    assert a < D and a * a * pow(b, 1 - q) / D == eps * pow(h, q)
    assert a * a * pow(b, 1 - q) / a == eps * h
    B0 = eps * h * a
    regimes = set()
    for static in (False, True):
        ceiling = a if static else D
        nodes = [(F(0), F(1), [], [])]
        for step in range(6):
            nxt = []
            for v, prob, costs, rates in nodes:
                recovery = not static and v >= a
                rate = min(v, ceiling) if recovery else a
                z = b / h if recovery else b
                assert rate * 4 * pow(z, 1 - q) <= 4 * eps * h
                assert rate * pow(z, 2 - q) <= eps * b * (1 if recovery else h)
                regimes.add((static, v < a, v >= ceiling))
                budget = eps * rate * (1 if recovery else h)
                values = [a / 2, 2 * a, 2 * D, F(2)]
                ps = [budget / (4 * x) for x in values]
                assert sum(ps) < 1
                avg = F(0)
                for cost, p in zip([F(0)] + values, [1 - sum(ps)] + ps):
                    assert cost * b <= 16 * pow(eps, 2) * h * h
                    w = max(F(0), v + cost - rate)
                    cs, rs = costs + [cost], rates + [rate]
                    tail = F(0)
                    for cc, rr in zip(reversed(cs), reversed(rs)):
                        tail += cc - rr
                        assert tail <= w
                    assert w == max(
                        [F(0)] + [sum(cs[i:]) - sum(rs[i:]) for i in range(len(cs))]
                    )
                    nxt.append((w, p * prob, cs, rs))
                    avg += p * w
                assert avg <= (B0 if v < a else v - min(ceiling, v) / 2)
            nodes = nxt
            tailmass = sum(node[1] for node in nodes if node[0] > 1)
            assert 0 < tailmass <= sum(B0 / (1 + i * ceiling / 2) for i in range(step + 1))
        assert sum(node[1] for node in nodes) == 1
        print("Static" if static else "Adaptive", "record leaves", len(nodes))
    assert (False, False, False) in regimes and (False, False, True) in regimes


def potentials():
    checked = projected = frozen = 0
    for signs in product((-1, 1), repeat=5):
        x = F(1, 3)
        paths = []
        for i, sign in enumerate(signs):
            eta = F(1, 2) if x > 0 else F(1, 5)
            err = F(sign * (i + 1), 2)
            raw = x - eta * (x + err)
            xp = min(F(2, 3), max(-F(1, 2), raw))
            projected += xp != raw
            paths.append((x, eta, err, xp))
            x = xp
        selected = math.ceil(sum(z[1] for z in paths))
        for j in range(6):
            y, U = F(-1, 4), F(1 + j)
            for x, eta, e, xp in paths:
                if U < 1:
                    assert j != selected
                    U -= eta
                    frozen += 1
                    continue
                assert eta * (xp * xp - y * y) / 2 + pow(xp - y, 2) / 2 <= pow(
                    x - y, 2
                ) / 2 + eta * e * (y - x) + pow(eta, 2) * pow(e, 2)
                yn = y + eta * (xp - y) / U
                old = y * y / 2 + pow(x - y, 2) / (2 * U)
                new = yn * yn / 2 + pow(xp - yn, 2) / (2 * (U - eta))
                assert new <= old + (eta * e * (y - x) + pow(eta, 2) * pow(e, 2)) / U
                y, U = yn, U - eta
                checked += 1
            if j == selected:
                assert 1 <= U < 2
                assert xp * xp / 2 <= 4 * (y * y / 2 + pow(xp - y, 2) / (2 * U))
    assert projected and frozen
    print("Projected potential transitions", checked, "frozen transitions", frozen)


def line_slots():
    count = 0
    for den in range(6, 127):
        h = F(6, den)
        J = math.ceil(2 / h)
        gap = F(2, J)
        assert 2 * h / 3 <= gap <= h
        for x in (F(-1), F(-1, 3), F(1, 7), F(0), F(1)):
            candidates = set()
            for sign in (-1, 1):
                poss = [
                    i
                    for i in range(1, J + 1)
                    if sign * x < -1 + i * gap <= sign * x + 2 * h
                ]
                assert len(poss) <= 4
                candidates.update(poss)
            for time in range(1, 2 * J + 1):
                n = sum(time - offset in candidates for offset in range(J))
                assert F(n, J) <= 4 * h
                count += 1
    print("Absolute spatial grid and offset tests", count)


def static_pieces():
    b = F(1, pow(2, 12))
    mu = 8 * b
    for q in [2, 3, 6]:
        P = 64 * pow(mu, q)
        cap = 2 * mu / P
        for r in (mu / 2, mu, cap / 33, cap / 32, cap, cap * 10):
            if r < cap / 32:
                assert P * min(r, cap) <= min(r, mu) / 16
    D = F(1, 64)
    steps = [(F(1, 32), mu * 2), (F(1), mu / 16), (F(1, 16), mu), (F(1, 16), 1)]
    assert sum(eta * min(mu, lam) / mu for eta, lam in steps) <= F(1, 4)
    for sign in (-1, 1):
        x = 4 * D * sign
        for eta, lam in steps:
            dx = eta * clip(x, lam)
            assert abs(dx) <= 4 * D * eta * min(mu, lam) / mu
            x -= dx
            assert abs(x) >= 3 * D
    print("Static spike persistence and clipping split passed")


def budgets():
    count = 0
    for q in [F(2), F(5, 2), F(3), F(7), F(101)]:
        for d in [1, 2, 3, 8, 22, 500]:
            for fract in (F(1), F(1, 2)):
                r = min(1 / q, 2 / (q + d)) * fract
                c = q * r * r
                z = r / (r + c)
                assert q * (r - c * z) == 1 - z
                assert q * r <= 1 and q + d <= 2 / r
                for w in [0, 1, 9, 64]:  # omega=2^-w, all costs in log2
                    for j in range(1, 19):
                        L = r * q * w + 2 * j / r
                        assert -r * L + c * w == -2 * j
                        assert r * q * w + j * (q + d) <= L
                        for i in range(1, j):
                            old = r * q * w + 2 * i / r
                            if L - w >= old:
                                assert i * (d - q) + 2 * q * j <= L - w
                            else:
                                assert 2 * i + r * w > 2 * j
                            count += 1
    assert F(180, 1024) < F(18, 100)
    assert math.exp(-8) + 0.181 < 0.25
    for log_n in [0, 1, 17, 250, 20000]:
        for log_delta in (0, 1, 30, 1000):
            ell = 100 * math.log(10) + 100 * log_n + 10 * log_delta
            leps = -10 * math.log(10) - 4 * math.log(ell)
            # Log of the union cost, bounding J by 3n and 2L0+2 by 6n/epsilon.
            logcost = math.log(30000) + log_n + 4 * (math.log(6) + log_n - leps) - ell
            assert logcost <= -log_delta - math.log(100) - 2 * log_n
            eps = math.exp(leps)
            assert 2000 * eps * ell + (400 + ell) * math.sqrt(eps) < 0.05
            assert 768 * eps * (1 + math.log(4) + log_n - leps) < 0.5
    print("Nonconvex refresh and precomputation inequalities", count)
    print("Stage contraction, slot tail and test budgets passed")


def heavy_tail_schedule():
    # Powers in actual operating modes, with log-scale arithmetic near p=1.
    checked = 0
    for q in (2.0, 2.5, 3.0, 4.0, 20.0, 200.0, 1000.0):
        for ln in (0.0, 10.0, 100.0, 1000.0, 1e5, 1e7):
            for ld in (-0.01, -2.0, -19.0, -700.0, -1e4):
                ell = 100 * math.log(10) + 100 * ln - 10 * ld
                le = -10 * math.log(10) - 4 * math.log(ell)
                for m in (1, q, q + 1):
                    lb = min(-2 * ln / (2 * q + 1), -ln / q - ld / (q * m))
                    lh = max(-ln / (2 * q + 1), ld / m)
                    la = le + lh + (q - 1) * lb
                    cap = la if m == 1 else le + (q - 1) * lb + (2 - q) * lh
                    assert abs(lh + ln + q * lb) < 1.0e-7
                    assert 2 * lh >= lb - 1.0e-7 and la <= cap + 1.0e-7
                    assert cap <= le + lb + 1.0e-7
                    assert abs(ln + la - le + lb) < 1.0e-7
                    for rec in (False, True):
                        if rec and m == 1:
                            continue
                        z = lb - lh if rec else lb
                        eta = cap if rec else la
                        assert abs(eta + (1 - q) * z - le - lh) < 1.0e-7
                        assert (
                            abs(eta + (2 - q) * z - le - lb - (0 if rec else lh)) < 1.0e-7
                        )
                    assert (
                        abs(2 * la + (1 - q) * lb - cap - le - (1 if m == 1 else q) * lh)
                        < 1.0e-7
                    )
                    checked += 1
    print("Log-scale heavy-tail block checks", checked)


def other_algorithms():
    # Median barrier. For Bernoulli spike groups, enumerate numbers of
    # nonempty groups and bound the chance of a nonzero median by pairs.
    for P in (F(1, 64), F(1, 101)):
        for group in [1, 2, 5, 11]:
            hit = 1 - pow(1 - P, group)
            for k in [3, 5, 9, 15]:
                tail = sum(
                    math.comb(k, j) * pow(hit, j) * pow(1 - hit, k - j)
                    for j in range(k // 2 + 1, k + 1)
                )
                assert tail <= math.comb(k * group, 2) * pow(P, 2)
    # Check the heavy-ball elimination against the actual two states.
    x = prev = z = F(0)
    for t in range(1, 101):
        c = clip(F((t * 7) % 13 - 6, 5), F(1))
        eta = F(1, t)
        assert z == t * x - (t - 1) * prev
        z -= eta * c
        nxt = (t * x + z) / (t + 1)
        assert nxt == x + F(t - 1, t + 1) * (x - prev) - eta * c / (t + 1)
        prev, x = x, nxt
    # Strong contraction with eta, z and conservative scalar bounds.
    for q in (2, 3, 5, 40):
        for mu in (F(1), F(1, 25)):
            for j in (0, 2, 10, 80):
                R = F(1, pow(2, j))
                z = mu * R / 1024
                u = 10 + j
                eta = pow(z, q) / (pow(10, 10) * u)
                KW = 16 * pow(eta, 2) * pow(z, 2 - 2 * q)
                KY = 32 * R * eta * pow(z, 1 - q)
                total = (
                    640 * eta * pow(z, 2 - q) / mu
                    + KW * u
                    + 20 * R * z / mu
                    + 5120 * pow(R, 2) * eta * pow(z, 2 - q) / (mu * KY)
                    + KY * u
                )
                assert total < F(181, 1000) * pow(R, 2)
    print("Median obstruction, momentum recurrence and strong contraction passed")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that checks are enabled")
    exponents()
    dimension_witnesses()
    packing_coupling()
    far_tree()
    static_pieces()
    record_tree()
    potentials()
    line_slots()
    budgets()
    heavy_tail_schedule()
    other_algorithms()
    print("PASS - finite checks only, not a formal proof")
