"""Finite checks for matching stopped paths by transition counts.

Run with Python 3.9 or later: python check_matching.py
No packages outside the standard library are required. All path counts,
polynomial identities and fair-coin probabilities are exact. Only the
local logistic weights and the Gaussian comparisons use floating point.

The discrepancy is the sum of the two residual masses, with no factor 1/2.
Numerical convergence checks illustrate the limits, not a proof of them.
"""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import comb, cosh, erfc, exp, fsum, isclose, log, pi, sqrt


@lru_cache(maxsize=None)
def binomial_row(n):
    """Coefficients in increasing degree of (1+x)^n."""
    result = [1]
    for k in range(n):
        result.append(result[-1] * (n - k) // (k + 1))
    return tuple(result)


def multiply(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        if u:
            for j, v in enumerate(b):
                c[i + j] += u * v
    return c


def parity_counts(n, m):
    """Even minus odd counts at each total number of ones."""
    first = [(-1)**j * comb(m, j) for j in range(m + 1)]
    return multiply(first, binomial_row(n - m))


def fair_mass(counts):
    return Fraction(sum(map(abs, counts)), 1 << (len(counts) - 1))


def scaled_mass(counts, m, h):
    """n^(m/2) D_n at log odds 2h/sqrt(n), by tilting the fair law."""
    n = len(counts) - 1
    if h == 0:
        return n**(m / 2) * float(fair_mass(counts))
    z = h / sqrt(n)
    normalizer = n * log(cosh(z))
    # Divide big integers before converting to double, even when n > 1024.
    weights = (abs(c) / (1 << n) * exp((2 * k - n) * z - normalizer)
               for k, c in enumerate(counts))
    return n**(m / 2) * fsum(weights)


def hermite(m, x):
    """Probabilists' Hermite polynomial He_m."""
    a, b = 1.0, x
    for j in range(1, m + 1):
        a, b = b, x * b - j * a
    return a


def phi(x):
    return exp(-x * x / 2) / sqrt(2 * pi)


def gaussian_limit(m, h):
    """Compute E|He_m(G+h)| by integration between successive roots."""
    a, b = sqrt(3 - sqrt(6)), sqrt(3 + sqrt(6))
    roots = {1: (0,), 2: (-1, 1), 3: (-sqrt(3), 0, sqrt(3)),
             4: (-b, -a, a, b)}[m]
    if h == 0:
        return 2 * fsum(abs(hermite(m - 1, r)) * phi(r) for r in roots)

    def primitive(x):
        # Integral of He_m(t+h) phi(t) from minus infinity to x.
        series = fsum(comb(m, j) * h**(m - j) * hermite(j - 1, x)
                      for j in range(1, m + 1))
        return h**m * erfc(-x / sqrt(2)) / 2 - phi(x) * series

    values = [0.0] + [primitive(r - h) for r in roots] + [h**m]
    return fsum(abs(x - y) for x, y in zip(values, values[1:]))


def check_parity():
    print("Scaled parity discrepancy at p = logistic(2h/sqrt(n))")
    print(" m   h         32        128        512       2048      limit")
    for m in range(1, 5):
        rows = []
        for n in (32, 128, 512, 2048):
            row = parity_counts(n, m)
            # Independently select m positions among the k ones and n-k
            # zeros of each fixed-composition word instead of taking a prefix.
            for k, c in enumerate(row):
                signed = sum((-1)**j * comb(k, j) * comb(n - k, m - j)
                             for j in range(m + 1))
                assert c * comb(n, m) == binomial_row(n)[k] * signed
            rows.append(row)
        for h in (-1, 0, 1):
            values = [scaled_mass(c, m, h) for c in rows]
            limit = gaussian_limit(m, h)
            assert isclose(limit, gaussian_limit(m, -h), abs_tol=1e-13)
            assert isclose(values[-1], limit, rel_tol=0.005), (m, h, values)
            print(f"{m:2} {h:3}", *(f"{v:10.6f}" for v in values + [limit]))


def check_period_two():
    """Enumerate paths of s --0/1--> t --forced--> s, one edge per step."""
    cases = 0
    for n in range(1, 19):
        choices = (n + 1) // 2
        for m in range(1, min(choices, 4) + 1):
            signed = Counter()
            for bits in product((0, 1), repeat=choices):
                edges = [0, 0, 0]  # two parallel random edges, one return
                j = 0
                for step in range(n):
                    if step % 2 == 0:
                        edges[bits[j]] += 1
                        j += 1
                    else:
                        edges[2] += 1
                signed[tuple(edges)] += (-1)**sum(bits[:m])
            row = parity_counts(choices, m)
            assert all(signed[choices - k, k, n // 2] == c
                       for k, c in enumerate(row))
            mass = Fraction(sum(map(abs, signed.values())), 1 << choices)
            assert mass == fair_mass(row)
            cases += 1
    print(f"Period-two chain: {cases} cases through 18 edges agree exactly.")


def allocation_difference(s, k):
    """Weak compositions of s into k slots, first slot empty minus nonempty."""
    if s + k == 1:
        return 1
    total = binomial_row(s + k - 1)[s]
    return total * (k - 1 - s) // (s + k - 1)


def two_row_counts(n):
    """Edge order is 00, 01, 10, 11. Compare destinations of first exits."""
    for b in range(1, (n + 1) // 2 + 1):
        for c in (b, b-1):
            for a in range(n - b - c + 1):
                d = n - b - c - a
                if c + d == 0:  # no departure from vertex one yet
                    continue
                delta = -allocation_difference(a, c+1) * allocation_difference(d, b)
                yield (a, b, c, d), delta


def check_two_rows():
    """At p0=p1=1/2 the scaled two-parameter discrepancy tends to 4/pi."""
    print("Two-row Markov example: checking signed counts through 11 steps.")
    for n in range(1, 12):
        direct = Counter()
        late = 0
        for path in product((0, 1), repeat=n):
            if 1 not in path[:-1]:
                late += 1
                continue
            state, counts = 0, [0]*4
            for bit in path:
                counts[2*state + bit] += 1
                state = bit
            direct[tuple(counts)] += 1 if path[0] == path[path.index(1)+1] else -1
        assert late == 2
        assert dict(direct) == dict(two_row_counts(n))
    for n in (32, 64, 128, 256, 512):
        total = 2 + sum(abs(x) for _, x in two_row_counts(n))
        scaled = n * total / (1 << n)
        print(f" n={n:4}  n D_n={scaled:.8f}, limit={4/pi:.8f}")
    assert isclose(scaled, 4/pi, rel_tol=0.015)


def winner_counts(winner, loser, limit, expand):
    """Count winning paths by depth and ones, in either of two ways.

    With expand=True, keep the last n-1 letters and extend every winning
    path to all later depths. Otherwise retain only the longest prefix
    state and return counts of new declarations at each depth.
    """
    n = len(winner)
    prefixes = {w[:i] for w in (winner, loser) for i in range(n)}
    live = Counter({("", 0): 1})
    wins = [[0]]
    for depth in range(1, limit + 1):
        after = Counter()
        row = [0] * (depth + 1)
        if expand:
            for k, count in enumerate(wins[-1]):
                row[k] += count
                row[k + 1] += count
        for (state, k), count in live.items():
            for bit in ("0", "1"):
                t, j = state + bit, k + int(bit)
                if t == winner:
                    row[j] += count
                elif t != loser:
                    if expand:
                        t = t[max(0, len(t) - n + 1):]
                    else:
                        while t not in prefixes:
                            t = t[1:]
                    after[t, j] += count
        live = after
        wins.append(row)
    return wins


def check_stopped_paths(limit=48):
    # Complementing histories where 0110 beats 1000 gives 1001 vs 0111.
    events = (("1000", "0110"), ("1001", "0111"))
    full = [winner_counts(*pair, limit, True) for pair in events]
    fresh = [winner_counts(*pair, limit, False) for pair in events]
    residual = [[0], [0]]
    nonzero = []
    previous = Fraction(1)
    for n in range(1, limit + 1):
        for side in (0, 1):
            row = fresh[side][n].copy()
            for k, count in enumerate(residual[side]):
                row[k] += count
                row[k + 1] += count
            residual[side] = row
        for k in range(n + 1):
            matched = min(residual[0][k], residual[1][k])
            for side in (0, 1):
                residual[side][k] -= matched
                difference = full[side][n][k] - full[1 - side][n][k]
                assert residual[side][k] == max(0, difference)
        mass = Fraction(sum(map(sum, residual)), 1 << n)
        # At the fair coin the two eventual accepting probabilities sum to one.
        undeclared = 1 - Fraction(sum(sum(a[n]) for a in full), 1 << n)
        depth_tail = mass + undeclared
        assert 0 <= mass <= depth_tail <= previous
        previous = depth_tail
        if mass:
            nonzero.append((n, mass, depth_tail))
    print(f"Penney race: full expansion and greedy matching agree to depth {limit}.")
    print(" depth    declared imbalance    full unmatched mass D_n")
    for n, mass, tail in nonzero[:5] + nonzero[-1:]:
        print(f"{n:6} {str(mass):>22} {str(tail):>26}")


def scaled_overlap_row(x, y):
    """Coefficients of [p(1-p)]^n (C_p(x,x)-C_p(x,y)).

    Each overlap contributes the reciprocal probability of the matched
    suffix. This calculation uses p directly, without an odds substitution.
    """
    n = len(x)
    row = [0] * (2 * n)
    for k in range(1, n + 1):
        suffix = x[-k:]
        sign = int(x.startswith(suffix)) - int(y.startswith(suffix))
        if sign:
            a, b = n - suffix.count("1"), n - suffix.count("0")
            for j, c in enumerate(binomial_row(b)):
                row[a + j] += sign * (-1)**j * c
    return row


def reflect(p):
    """Change variable from p to 1-p in a coefficient vector."""
    out = [0] * len(p)
    for i, a in enumerate(p):
        if a:
            for j, c in enumerate(binomial_row(i)):
                out[j] += a * (-1)**j * c
    return out


def odds_polynomial(x, y):
    """Use the prefix counts to construct the degree <= n-1 odds polynomial."""
    n = len(x)
    out = [0] * n
    for i in range(n):
        sign = int(x[i:] == x[:n - i]) - int(x[i:] == y[:n - i])
        h = x[:i].count("1")
        for j, c in enumerate(binomial_row(n - 1 - i)):
            out[h + j] += sign * c
    return out


def forbidden_suffixes(x, y):
    """Minimal bad suffixes before appending x to a target-free history.

    A shorter bad suffix makes any extension to its left redundant.
    Minimal sets agree exactly for property R: a distinguishing suffix
    has length < n and therefore is itself a target-free witness.
    """
    bad = {w[:-k] for w in (x, y) for k in range(1, len(x))
           if w[-k:] == x[:k]}
    return {f for f in bad if not any(f != g and f.endswith(g) for g in bad)}


def direct_replacement_test(x, y):
    """Check terminal substitution on all histories shorter than a target."""
    def legal(history, target):
        before_last = (history + target)[:-1]
        return x not in before_last and y not in before_last

    for size in range(len(x)):
        for bits in product("01", repeat=size):
            history = "".join(bits)
            if legal(history, x) != legal(history, y):
                return False
    return True


def check_symmetry(limit=7):
    print("Ordered distinct pairs; last column counts odd pairs satisfying")
    print("P = G or P = reverse(G), with both vectors padded to length n.")
    print(" n    pairs      odd        R   covered")
    for n in range(1, limit + 1):
        words = ["".join(u) for u in product("01", repeat=n)]
        pairs = odd = property_r = covered = 0
        for x, y in product(words, repeat=2):
            if x == y:
                continue
            pairs += 1
            a, b = scaled_overlap_row(x, y), scaled_overlap_row(y, x)
            # Cross-multiply Win(p) + Win(1-p) = 1, where Win = b/(a+b).
            symmetric = multiply(a, reflect(a)) == multiply(b, reflect(b))
            P, G = odds_polynomial(x, y), odds_polynomial(y, x)
            reciprocal = multiply(P, P[::-1]) == multiply(G, G[::-1])
            assert symmetric == reciprocal, (x, y)
            replaceable = forbidden_suffixes(x, y) == forbidden_suffixes(y, x)
            assert replaceable == direct_replacement_test(x, y), (x, y)
            assert not replaceable or symmetric, (x, y)
            odd += symmetric
            property_r += replaceable
            covered += symmetric and (P == G or P == G[::-1])
        print(f"{n:2} {pairs:8} {odd:8} {property_r:8} {covered:9}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that verification assertions are active.")
    check_parity()
    check_period_two()
    check_two_rows()
    check_stopped_paths()
    check_symmetry()
