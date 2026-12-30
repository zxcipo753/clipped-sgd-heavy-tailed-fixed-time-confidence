#!/usr/bin/env python3
"""Finite checks for fixed-time confidence exponents in clipped SGD.

Run with Python 3.8 or later in normal or optimized mode. The exact checks use
rational arithmetic. Large block parameters are tested in logarithmic form.
These examples are independent of the general analytic proofs.
"""
import math
from fractions import Fraction as F
from itertools import product


def check(condition):
    """Keep every finite check active under python -O."""
    if not condition:
        raise AssertionError("Finite check failed")


def clip(x, r):
    return min(r, max(-r, x))


def huber(x, s):
    return x * x / 2 if abs(x) <= s else abs(x) * s - s * s / 2


def exponents():
    count = 0
    for q in map(F, [2, "21/10", "5/2", 3, 4, 5, 8, 17, 101, 1001]):
        p = q / (q - 1)
        beta, alpha = 2 / (2 * q + 1), 1 / q
        check((q - 1) * (2 - p) == q - 2 and q * (p - 1) == p)
        check(1 / q - beta * (F(3, 2) - 1 / p) - beta / (2 * p) == 0)
        last = q
        for d in range(1, 33):
            A = (q - 1) / (2 * (1 - pow(q, -d)))
            levels = [(1 - pow(q, j - d)) / (2 * (1 - pow(q, -d))) for j in range(d + 1)]
            check(levels[0] == F(1, 2) and levels[-1] == 0)
            check(all(q * x - y == A for x, y in zip(levels, levels[1:])))
            check((q - 1) / 2 < A < last)
            check(1 + 2 * A == q + (q - 1) / (pow(q, d) - 1))
            check(1 / q - 1 / (1 + 2 * A) == (q - 1) / (q * (pow(q, d + 1) - 1)))
            last = A
            if d == 1:
                check(A == q / 2)
            if q == 2 and d == 2:
                check(alpha / (1 + 2 * A) == F(3, 14))
            z = (1 + 2 * A) / (2 * q + 1)
            check(1 - z == beta * (q - A))
            for i in range(1, 11):
                r = beta + (alpha - beta) * F(i, 10)
                f = (2 * q + 1) * r - 2
                z0 = 1 / (2 * q + 1)
                u0 = (beta + r - z0 * F(99, 100) * f) / 2
                check(0 < 1 - q * u0 < z0 and 1 - (q + F(1, 2)) * u0 < 0)
                check(F(1, 2) - q * u0 < 0)
                check(0 < q * f <= 1 and (1 - q * f) * beta + q * f * alpha == r)
                check(r - z * f / (1 + 2 * A) == beta)
                for m in (1, q, q + 1):
                    check(q * f / (q * m) == f / m)
                c = F(99, 100) * f / (1 + 2 * A)
                u = (beta + r - z * c) / 2
                check(u - r + z * c < 0 and 1 - u * (q + F(1, 2)) < 0)
                check(1 - z - (q - A) * u < 0)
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
                check(lower > c)
                check(f / q - lower == f * (q - 1) / (q * (pow(q, d + 1) - 1)))
                check(d > 1 or lower == f / (q + 1))
                if d > 1:
                    check(f / (q + (q - 1) / (pow(q, d - 1) - 1)) <= c)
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
                            check((first is not None) == (hits > 0))
                            informative += weight * (first is not None)
                            silent_success += weight * (first is None and output == center)
                            mass += weight
                            cases += 1
                check(mass == 1)
                check(informative <= horizon * p_hit / m)
                check(silent_success <= F(1, m))
    print("Seed, center and coin paths for the packing bound", cases)


def far_tree():
    # q=3, p=3/2, two dimensions, K=4096. All probabilities rational.
    b, K = F(1, pow(2, 24)), 4096
    m = 8 * b
    D, E = F(1, 4096), F(1, 512)
    s, t = b / D, b / E
    P, Q, U = [K * pow(x, 3) for x in (m, s, t)]
    check(D * D == b and pow(E, 8) == pow(b, 3) and Q * E == U)
    check(2 * P + Q + U < 1 and 4 * (2 + 2 + 1) < math.isqrt(K))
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
        check(sum(a * v[0] for a, v in zip(probs, vs)) == l)
        check(sum(a * v[1] for a, v in zip(probs, vs)) == r)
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
                    check(j < 2 and L <= abs(yn - y))
                if L > v0:
                    check(old or B)
                check(L <= v0 * (j < 2) + v1 * (L > v0) + max(0, L - v1))
                if L > v1:
                    # The extreme target gives the smallest right loss.
                    for u in (M, (M + Mn - v1) / 2, Mn - v1):
                        check(x <= u and law(x, y, u)[j] == g)
                        check(xn > u + m and huber(xn - u - m, t) > b * w)
                    residual += mass * (L - v1)
                displacement += mass * L
                e += mass * (B and not old)
                out += mass * (old and not B)
                new.append((xn, yn, Mn, B, mass))
        now = sum(z[4] for z in new if z[3])
        check(now - bad == e - out and out <= bad * (P + Q))
        ent += 4 * E * w * e
        ex += 4 * E * w * out
        states, bad = new, now
    check(sum(z[-1] for z in states) == 1 and residual > 0)
    check(displacement == sum(z[2] * z[4] for z in states))
    check(ent >= ex and ex > 0)
    print("Translated-target and transverse oracle leaves", len(states))


def record_tree():
    # Rescale epsilon for stress testing. Use synthetic conditional costs with
    # E[A] <= epsilon * eta times h or 1, rather than floating-point samples.
    b, h, eps = F(1, 4096), F(1, 2), F(1, 16)
    q = 3
    a, D = eps * h * pow(b, q - 1), eps * pow(b, q - 1) * pow(h, 2 - q)
    check(a < D and a * a * pow(b, 1 - q) / D == eps * pow(h, q))
    check(a * a * pow(b, 1 - q) / a == eps * h)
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
                check(rate * 4 * pow(z, 1 - q) <= 4 * eps * h)
                check(rate * pow(z, 2 - q) <= eps * b * (1 if recovery else h))
                regimes.add((static, v < a, v >= ceiling))
                budget = eps * rate * (1 if recovery else h)
                values = [a / 2, 2 * a, 2 * D, F(2)]
                ps = [budget / (4 * x) for x in values]
                check(sum(ps) < 1)
                avg = F(0)
                for cost, p in zip([F(0)] + values, [1 - sum(ps)] + ps):
                    check(cost * b <= 16 * pow(eps, 2) * h * h)
                    w = max(F(0), v + cost - rate)
                    cs, rs = costs + [cost], rates + [rate]
                    tail = F(0)
                    for cc, rr in zip(reversed(cs), reversed(rs)):
                        tail += cc - rr
                        check(tail <= w)
                    check(w == max(
                        [F(0)] + [sum(cs[i:]) - sum(rs[i:]) for i in range(len(cs))]
                    ))
                    nxt.append((w, p * prob, cs, rs))
                    avg += p * w
                check(avg <= (B0 if v < a else v - 3 * min(ceiling, v) / 4))
            nodes = nxt
            tailmass = sum(node[1] for node in nodes if node[0] > 1)
            check(0 < tailmass <= sum(B0 / (1 + 3 * i * ceiling / 4) for i in range(step + 1)))
        check(sum(node[1] for node in nodes) == 1)
        print("Static" if static else "Adaptive", "record leaves", len(nodes))
    check((False, False, False) in regimes and (False, False, True) in regimes)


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
                    check(j != selected)
                    U -= eta
                    frozen += 1
                    continue
                check(eta * (xp * xp - y * y) / 2 + pow(xp - y, 2) / 2 <= pow(
                    x - y, 2
                ) / 2 + eta * e * (y - x) + pow(eta, 2) * pow(e, 2))
                yn = y + eta * (xp - y) / U
                old = y * y / 2 + pow(x - y, 2) / (2 * U)
                new = yn * yn / 2 + pow(xp - yn, 2) / (2 * (U - eta))
                check(new <= old + (eta * e * (y - x) + pow(eta, 2) * pow(e, 2)) / U)
                y, U = yn, U - eta
                checked += 1
            if j == selected:
                check(1 <= U < 2)
                check(xp * xp / 2 <= 4 * (y * y / 2 + pow(xp - y, 2) / (2 * U)))
    check(projected and frozen)
    print("Projected potential transitions", checked, "frozen transitions", frozen)


def line_slots():
    count = 0
    for den in range(6, 127):
        h = F(6, den)
        J = math.ceil(2 / h)
        gap = F(2, J)
        check(2 * h / 3 <= gap <= h)
        for x in (F(-1), F(-1, 3), F(1, 7), F(0), F(1)):
            candidates = set()
            for sign in (-1, 1):
                poss = [
                    i
                    for i in range(1, J + 1)
                    if sign * x < -1 + i * gap <= sign * x + 2 * h
                ]
                check(len(poss) <= 3)
                candidates.update(poss)
            for time in range(1, 2 * J + 1):
                n = sum(time - offset in candidates for offset in range(J))
                check(F(n, J) <= 3 * h)
                count += 1
    print("Absolute spatial grid and offset tests", count)


def preset_checks():
    """Check the normalized finite grid and pair entire paths for each seed."""
    m, P = F(1, 512), F(1, 4096)
    A = 2 * m / P
    check(P * (2*m - A) + (1-P)*2*m == 0)
    check(P * A**2 + (2*m)**2 <= 1)

    def phi(key, x):
        if not x or key == 0:
            return F(0)
        if key == 1:
            return min(x / 8, F(3, 4))
        if key == 2:  # Nonconcave, with nonincreasing response/input.
            return max(min(x, F(1, 16)), x / 4)
        if key == 3:  # Jump at the origin.
            return F(1, 2)
        if key == 4:
            return x / 2
        return 128 * min(1, 256*x)

    def position(x, key, noise, s):
        g = clip(x, s) + noise
        return x - ((g > 0) - (g < 0)) * phi(key, abs(g))

    paths, pairs, split, large = 0, 0, 0, 0
    for seed in [(1, 4, 1, 4, 0), (3, 1, 2, 1, 4),
                 (1, 3, 4, 5, 2), (4, 4, 4, 4, 4)]:
        w = [phi(key, m) for key in seed]
        d = [phi(key, A) for key in seed]
        W = 1 + sum(w)
        for rare in product((0, 1), repeat=len(seed)):
            x = F(0)
            for key, bit in zip(seed, rare):
                x = 1 + position(x-1, key, 2*m - bit*A, m)
            check(x <= 1 - W + 2*sum(t*b for t, b in zip(d, rare)))
            if x > F(1, 2):
                check(sum(min(1, t/W)*b for t, b in zip(d, rare)) > F(1, 4))
        for R in [F(1), F(4)]:
            Bn = m*R/8
            D0 = F(1, 4) if R == 1 else F(1, 2)
            check(D0**2 == 256*Bn)
            levels = [F(1, 2**j) for j in range(4)]
            for y in [min(1, x/W) for x in d] + [F(j, 128) for j in range(129)]:
                cover = sum(rho for rho in levels if y*W >= max(D0, rho*W))
                check(y <= D0 + F(1, 8) + 2*cover)
            for rho in levels:
                D = max(D0, rho*W)
                slope = 8*Bn/max(D0, rho)
                ratio = slope/m
                large += D > R
                s, cap = slope, D/(16*ratio)
                check(huber(D/4, s) >= Bn and s <= min(A/2, D/4))
                J = 1 + W/cap
                check(ratio >= 1 and rho**2*J <= 17*R)
                # Determine the longest valid suffix by looking at all cuts.
                pieces, end = [], len(seed)
                while end:
                    left = min(i for i in range(end) if sum(w[i+1:end]) <= cap)
                    pieces.append(range(left, end))
                    end = left
                split += len(pieces) > 1
                check(len(pieces) <= J)
                chosen = [[i for i in group if d[i] >= D] for group in pieces]
                K = sum(map(len, chosen))
                lower = sum(P*j/(2*(1+P*j))
                            for group in chosen for j in range(1, len(group)+1))
                check(lower >= P*K*K/(4*(J + P*K)))
                # Cache every trajectory. Pair via a sign involution on the
                # entire noise string, including later nonzero noises.
                trajectories = {}
                for coins in product((-1, 0, 1), repeat=len(seed)):
                    x = F(0)
                    path = []
                    for key, c in zip(seed, coins):
                        x = position(x, key, c*A, s)
                        path.append(x)
                    trajectories[coins] = path
                failures = total = F(0)
                for coins, path in trajectories.items():
                    hits = sum(c != 0 for c in coins)
                    pr = (P/2)**hits * (1-P)**(len(seed)-hits)
                    total += pr
                    for group in chosen:
                        first = next((i for i in group if coins[i]), None)
                        for j in group:
                            failures += pr * (huber(path[j], s) > Bn)
                            if first is None or j < first:
                                continue
                            twin = coins[:first] + (-coins[first],) + coins[first+1:]
                            other = trajectories[twin][j]
                            check(abs(other - path[j]) >= 3*D/4)
                            check(max(huber(other, s), huber(path[j], s)) > Bn)
                            pairs += 1
                    paths += 1
                check(total == 1 and failures >= lower)
    check(split and pairs and large)
    print("Preassigned responses: paths", paths, "paired endpoints", pairs)


def unknown_confidence():
    """Exact exponent choices for the two lower bounds without delta."""
    cases = 0
    for q in map(F, (2, "21/10", 3, "11/2", 8, 101)):
        beta = 2/(2*q+1)
        for t in (F(1, 100), F(1, 2), F(99, 100), F(1)):
            r = beta + t*(1/q-beta)
            a = 1-q*r
            f = r-2*a
            fixed = f/(r-a)
            line = f/(1-q*a)
            uniform = f/(1-(q+1)*a)
            check(f/q < line <= uniform <= 1/q and uniform == fixed/q)
            check(fixed*(f+a) == f and 0 < fixed <= 1)
            c = F(99, 100)*fixed
            # Simultaneous strict inequalities in the static lower bound.
            h = min(f/100, (f-c*(r-a))/(20*(q+1)))
            u, v, z = r-h/q, a+2*h, r-a+h
            check(0 < 1-q*u < v <= u/2 and u < r)
            check(1-q*u+u-2*v < z and 2*v < r-z*c)
            for c in (F(0), F(99, 100)*line, F(99, 100)*uniform):
                check(c < r)
                theta = c/(2-q*c)
                check(0 <= theta < 1)
                # Solve the strict scale inequalities backward, one
                # dimension at a time. Compare with the closed form.
                bound = F(0)
                for d in range(1, 65):
                    bound = (r-c+c*bound)/(2-q*c)
                    S0 = (1-theta**d)/(1-theta)
                    check(bound == (r-c)*S0/(2-q*c))
                    if d == 1:
                        check((bound > a) == (c < line))
                    if bound > a:
                        break
                check(bound > a)
                v0 = a + min(bound-a, r-a, 1/(q+1)-a)/3
                u = (r+max(v0, (1-v0)/q))/2
                check(1-q*u < v0 < u < r)
                slack = r-c-(2-q*c)*v0/S0
                check(slack > 0)
                v = [v0*(1-theta**(d-i))/(1-theta**d) for i in range(d+1)]
                check(v[-1] == 0)
                for cur, nxt in zip(v, v[1:]):
                    z = 1-q*cur-nxt + slack/(1+c)
                    check(cur > 0 and cur >= nxt)
                    check(0 < 1-q*cur-nxt < z)
                    check(r-2*cur-c*z == slack/(1+c) > 0)
                cases += 1
    print("Unknown-confidence exponent choices", cases)


def global_clipping():
    """Test the unlocalized decomposition using asymmetric finite laws."""
    cases = 0
    for b in (F(1), F(1, 8), F(1, 64)):
        radius = 4/b
        for mu in (0, -1, radius/2, radius, 3*radius, -10*radius):
            for tail in (1, 4, 64, 4096):
                prob = F(1, 1+tail**2)
                law = [(prob, F(tail)), (1-prob, -F(1, tail))]
                check(sum(w*x for w, x in law) == 0)
                check(sum(w*x*x for w, x in law) == 1)
                def shrink(g):
                    return min(F(1), radius/abs(g)) if g else F(1)
                A = sum(w*shrink(mu+x) for w, x in law)
                errors = [(w, clip(mu+x, radius)-A*mu) for w, x in law]
                check(abs(sum(w*y for w, y in errors)) <= b)
                check(sum(w*y*y for w, y in errors) <= 10)
                check(max(abs(y) for _, y in errors) <= 3*radius)
                cases += 1
    print("Global clipping examples at finite variance", cases)


def limited_steps():
    """Local excess-distance bounds and exact linear-taper sums."""
    planar = crossing = tapered = 0
    for s in (F(1, 16), F(1, 4)):
        for w, old_w in [(F(1), F(1)), (F(1), F(7, 5)), (F(2), F(5, 2))]:
            def excess(y, weight):
                return min(F(1), max(F(0), abs(y)-2*s*weight))

            def entered(y, weight):
                return min(F(1), max(F(0), y/(s*weight)-2))

            for j in range(-40, 41):
                y = j*s/4
                bad = huber(y, s) > s*s*old_w
                check(excess(y, old_w) == 0 or bad)
                for jump in map(F, (-3, -1, '-1/2', 0, '1/8', 1, 4)):
                    length = min(F(1, 2), abs(jump))
                    check(length <= (excess(y+jump, w) - excess(y, old_w)
                                      + 5*s*w + 2*bad))
                    planar += 1
                for A in map(F, (0, '1/16', '1/2', 1, 2, 8, 32)):
                    new = y - A*clip(y, s)*F(8, 7)
                    check(excess(y, old_w)-excess(new, w) <= 2*s*A*bad)
                    new = y - A*max(F(0), clip(y, s))
                    check(entered(y, old_w)-entered(new, w) <= A*bad)
                    if y >= 4*s*w-s:
                        check(entered(y, w) == 1)
                    crossing += 1
    for q in (2, 3, 5):
        for b in (F(1, 4), F(1, 16)):
            for h in (F(1), F(1, 2)):
                eps = F(1, 19)
                length = math.ceil(b**(-q)/eps)
                a, radius = eps*h*b**(q-1), 4*b**(1-q)
                check(h/b <= length*a <= 2*h/b)
                for k in (1, 2, length//3, length, 2*length-1, 2*length):
                    U = 1 + a*k*(k+1)/(4*length)
                    eta = a*k/(2*length)
                    check(U >= a*k**2/(4*length))
                    check((eta*radius)**2/U <= a*radius**2/length <= 16*eps**2*h*b)
                    if k == 2*length:
                        check(h/b <= U-1 <= 4*h/b)
                    tapered += 1
    for q in map(F, (2, '5/2', 6, 101)):
        beta = 2/(2*q+1)
        for t in (F(1, 1000), F(1, 2), F(1)):
            r = beta+t*(1/q-beta)
            a0 = 1-q*r
            f = r-2*a0
            for exponent in (r, r-a0):
                c = f/exponent
                check(0 < c <= 1)
                if t == 1:
                    check(c == 1)
                test = c*F(999, 1000)
                gap = (f-test*exponent)/16
                v, u, z = a0+2*gap, r-gap/q, exponent+gap
                check(0 < 1-q*u < v < min(z, u))
                check(2*v < r-test*z and r-v-z < 0)
                check(z > (r if exponent == r else r-a0))
            check((1-f/r)*r == 2*a0)
    print("Capped-step checks: transverse, translated and tapered", planar, crossing, tapered)


def multiscale():
    """Check the recovery decisions on arbitrary monotone record vectors.

    In units of d(b), the thresholds are powers of two. At level j,
    multiplying a charge P made at level k by the ratio of levels gives
    the amount removed before truncation. Raising to q keeps the comparison
    exact, even if the levels themselves are irrational.
    """
    from itertools import combinations_with_replacement
    cases = 0
    for q in (2, 3, 5):
        h = F(1, 2)
        base = h**(q-1)  # ba/d(b)
        levels = range(4)
        values = sorted({F(0), base/2, base, (1+base)/2, F(1), F(3, 2),
                         F(2), F(15, 4), F(4), F(7), F(8), F(12)})
        modes = set()
        for raw in combinations_with_replacement(values, len(levels)):
            V = raw[::-1]
            full = [j for j in levels if V[j] >= 2**j]
            if full:
                k = max(full)
                charge = F(2**(k+1))
                modes.add(k)
            elif V[0] >= base:
                k, charge = 0, V[0]
                modes.add("partial")
            else:
                k, charge = 0, F(0)
                modes.add("base")
            check(min(V[k], charge) >= charge/2)
            for u in levels:
                if not any(j >= u for j in full):
                    for w in range(u, len(levels)):
                        check(V[w]**q <= max(base, charge)**q * F(2)**(w-k))
                else:
                    check(sum(V[u:]) >= 2**u)
                    check(min(V[k], charge) >= 2**u)
            cases += 1
        check(modes == set(levels) | {"partial", "base"})

    # A factor one, in place of two, would not clear the next record.
    # At q=2 take both current records equal to 3/2 in units of d(b).
    check(F(3, 2)**2 > 2 and F(3, 2) < 2)
    for q in map(F, (2, "21/10", 3, 7, 101, 1001)):
        beta = 2/(2*q+1)
        for t in (F(1, 10**6), F(1, 2), F(99, 100), F(1)):
            r = beta + t*(1/q-beta)
            a, f = 1-q*r, (2*q+1)*r-2
            for j, denominator in enumerate((q*((q+1)*r-1), 1-q+q*q*r)):
                c = f/denominator
                check(0 < c <= 1/q and denominator == q*f+(q+j)*a)
                check(c*denominator == f == denominator/q-a*(1+j/q))
                for z in (F(0), denominator/2, denominator, 2*denominator):
                    check(min(f, z/q-a*(1+j/q)) <= c*z)
                if t == 1:
                    check(c == 1/q)
            # Interpolation between the noise moment and the coefficient moment.
            p = q/(q-1)
            for moment in (F(10001, 10000), p, (1+p)/2, 2*p, F(10**5)):
                k = min(q, moment/(moment-1))
                check(1 < k <= q and (k-1)*moment <= k)
                check(1-(k-1)*(moment-1) >= 0)
                check((k-1)*moment*(r-a) <= k*(r-a) <= 1)
                uniform = f/(k*f + k*a)
                line = f/(k*f + (k+1)*a)
                check(uniform == max(f/(q*(r-a)), (1-1/moment)*f/(r-a)))
                check(line >= max(f/(1-q*a), (1-1/moment)*f/r))
                if moment > p and t < 1:
                    check(line > max(f/(1-q*a), f/(k*r)))
                    check(line == f/(k*(r-a)+a))
                if moment <= p:
                    check(line == f/(1-q*a))
                if moment >= p:
                    check(uniform == (1-1/moment)*f/(r-a))
                if t == 1:
                    check(uniform == line == 1/k)
    # With m=O(L), epsilon=O(L^-6), the exponents of L below
    # are the feedback, tail, cap and summed full-level moment factors.
    for exponent in (2-6+2+1, 1+3-6, 1+4-6, 2+3-6):
        check(exponent < 0)
    print("Multiscale record vectors and exponent checks", cases)


def budgets():
    """Blockwise probability and comparison constants."""
    for log_n in [0, 1, 17, 250, 20000]:
        for log_delta in (0, 1, 30, 1000):
            ell = 100 * math.log(10) + 100 * log_n + 10 * log_delta
            leps = -10 * math.log(10) - math.log(ell)
            logcost = math.log(30000) + log_n + 4 * (math.log(6) + log_n - leps) - ell
            check(logcost <= -log_delta - math.log(100) - 2 * log_n)
            eps = math.exp(leps)
            check(6 * eps <= 1 / (100 * ell))
            check(42000 * eps * ell + 0.01 < 0.05)
            check(48 * eps * (1 + math.log(4) + log_n - leps) < 0.5)
            check(8 * (20 / ell + 48) <= 400)
            check(16 * eps * eps * ell <= 1 and 256 * eps < 1)
            check(16 * eps * ell * math.sqrt(2) < 1)
    check(12 * F(4, 3) == 16 and F(16, 48) + F(1, 6) == F(1, 2))
    print("Slot probabilities and window constants passed")


def heavy_tail_schedule():
    # Powers in actual operating modes, with log-scale arithmetic near p=1.
    checked = 0
    for q in (2.0, 2.5, 3.0, 4.0, 20.0, 200.0, 1000.0):
        for ln in (0.0, 10.0, 100.0, 1000.0, 1e5, 1e7):
            for ld in (-0.01, -2.0, -19.0, -700.0, -1e4):
                ell = 100 * math.log(10) + 100 * ln - 10 * ld
                for m in (1, q, q + 1):
                    le = -10 * math.log(10) - (1 if m == q+1 else 2) * math.log(ell)
                    lb = min(-2 * ln / (2 * q + 1), -ln / q - ld / (q * m))
                    lh = max(-ln / (2 * q + 1), ld / m)
                    la = le + lh + (q - 1) * lb
                    cap = la if m == 1 else le + (q - 1) * lb + (2 - q) * lh
                    check(abs(lh + ln + q * lb) < 1.0e-7)
                    check(2 * lh >= lb - 1.0e-7 and la <= cap + 1.0e-7)
                    check(cap <= le + lb + 1.0e-7)
                    check(abs(ln + la - le + lb) < 1.0e-7)
                    for rec in (False, True):
                        if rec and m == 1:
                            continue
                        z = lb - lh if rec else lb
                        eta = cap if rec else la
                        check(abs(eta + (1 - q) * z - le - lh) < 1.0e-7)
                        check((
                            abs(eta + (2 - q) * z - le - lb - (0 if rec else lh)) < 1.0e-7
                        ))
                    check((
                        abs(2 * la + (1 - q) * lb - cap - le - (1 if m == 1 else q) * lh)
                        < 1.0e-7
                    ))
                    checked += 1
    print("Log-scale heavy-tail block checks", checked)


if __name__ == "__main__":
    exponents()
    dimension_witnesses()
    packing_coupling()
    far_tree()
    preset_checks()
    unknown_confidence()
    global_clipping()
    limited_steps()
    record_tree()
    potentials()
    line_slots()
    multiscale()
    budgets()
    heavy_tail_schedule()
    print("PASS - finite checks only, not a formal proof")
