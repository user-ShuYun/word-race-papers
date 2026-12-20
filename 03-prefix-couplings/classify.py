"""Exact slowdown test at rational biases, using only Python's standard library.

Inputs follow matcher.py. All transient states must be reachable, all must
have an exit path. The method also checks equivalence for the entire open
interval. Return (h, beta) with beta in {0, 1/2, 1}, or (0,None) for bounded
stopping times. This reference implementation favors clarity over speed.
"""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from math import comb
from matcher import OUT0, OUT1, block_pair, first_change, unequal_time


# Polynomials in z with coefficients in Q, in ascending order; () denotes 0.
def trim(a):
    a = list(a)
    while a and not a[-1]:
        a.pop()
    return tuple(a)


def add(a, b):
    return trim((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)
                for i in range(max(len(a), len(b))))


def scale(a, c):
    return trim(x * c for x in a)


def mul(a, b):
    c = [0] * (len(a) + len(b))
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    c[i + j] += x * y
    return trim(c)


def divide(a, b):
    if not b:
        raise ZeroDivisionError
    d = [0] * max(0, 1 + len(a) - len(b))
    a = list(a)
    for i in reversed(range(len(d))):
        d[i] = c = Q(a.pop(), b[-1])
        if c:
            for j, x in enumerate(b[:-1]):
                a[i + j] -= c * x
    return trim(d), trim(a)


def gcd(a, b):
    while b:
        a, b = b, divide(a, b)[1]
    return scale(a, Q(1, a[-1])) if a else ()


def deriv(a):
    return trim(i * a[i] for i in range(1, len(a)))


def value(a, z):
    x = 0
    for c in reversed(a):
        x = x * z + c
    return x


def sturm(a):
    seq = [a, deriv(a)]
    while seq[-1]:
        seq.append(scale(divide(*seq[-2:])[1], -1))
    return seq[:-1]


def variations(seq, z):
    vals = [value(f, z) for f in seq]
    signs = [x > 0 for x in vals if x]
    return sum(a != b for a, b in zip(signs, signs[1:]))


def exact_root(n, k):
    """Return an exact positive integer kth root or None."""
    left, right = 0, 1 << ((n.bit_length()+k-1)//k)
    while left+1 < right:
        mid = (left+right)//2
        if mid**k <= n:
            left = mid
        else:
            right = mid
    return left if left**k == n else None


def positive_factor(f):
    """For binomials, strip common powers while preserving the positive root.

    Long fixed-size blocks often give e.g. 3**16*z**32 = 1.  Working
    modulo 3*z**2-1 then suffices.  Other polynomials are left unchanged.
    """
    d = len(f)-1
    if d < 2 or any(f[1:-1]):
        return f
    c = Q(-f[0],f[-1])
    if c <= 0:
        return f
    for k in range(d,1,-1):
        if d % k:
            continue
        x,y = exact_root(c.numerator,k),exact_root(c.denominator,k)
        if x and y:
            return (-x,)+(0,)*(d//k-1)+(y,)
    return f


class Root:
    """Smallest positive zero. Exact interval and gcd tests; no floats."""
    def __init__(self, d):
        self.poly = positive_factor(divide(d, gcd(d, deriv(d)))[0])
        self.seq = sturm(self.poly)
        self.left, self.right = Q(0), Q(1)
        self.at_zero = variations(self.seq, 0)
        while value(self.poly, self.right) == 0 or self.count(self.right) == 0:
            self.right *= 2
        while self.count(self.right) != 1:
            self.refine()
        self.zero = lru_cache(maxsize=1024)(self.zero)

    def count(self, b):
        return self.at_zero - variations(self.seq, b)

    def refine(self):
        z = (self.left + self.right) / 2
        while not value(self.poly, z):
            z = (self.left + z) / 2
        if self.count(z):
            self.right = z
        else:
            self.left = z

    def zero(self, a):
        if not a:
            return True
        g = gcd(self.poly, a)
        seq = sturm(g)
        return variations(seq, self.left) != variations(seq, self.right)

    def sign(self, a):
        if self.zero(a):
            return 0
        while True:
            lo = hi = 0
            for c in reversed(a):
                lo = lo * (self.left if lo >= 0 else self.right) + c
                hi = hi * (self.right if hi >= 0 else self.left) + c
            if lo > 0 or hi < 0:
                return 1 if lo > 0 else -1
            self.refine()


# Integer polynomials in x, y are dicts keyed by (number of ones, zeros).
def product(a, b):
    result = defaultdict(int)
    for (i, j), c in a.items():
        for (k, l), d in b.items():
            result[i + k, j + l] += c * d
    return {key: v for key, v in result.items() if v}


def components(machine):
    """Iterative Kosaraju, in topological order, with model validation."""
    n = len(machine)
    if n == 0:
        raise ValueError('a transient initial state is required')
    back = [[] for _ in machine]
    exits = set()
    for s, row in enumerate(machine):
        if len(row) != 2:
            raise ValueError('each state needs two transitions')
        for v in row:
            if v in (OUT0, OUT1):
                exits.add(s)
            elif 0 <= v < n:
                back[v].append(s)
            else:
                raise ValueError('invalid state')
    stack = list(exits)
    while stack:
        for v in back[stack.pop()]:
            if v not in exits:
                exits.add(v)
                stack.append(v)
    if len(exits) != n:
        raise ValueError('a state has no path to a decision')
    seen, order, stack = set(), [], [(0, False)]
    while stack:
        s, done = stack.pop()
        if done:
            order.append(s)
        elif s not in seen:
            seen.add(s)
            stack.append((s, True))
            stack.extend((v, False) for v in machine[s] if v >= 0)
    if len(seen) != n:
        raise ValueError('remove unreachable states')
    grouped, index = [], {}
    for s in reversed(order):
        if s in index:
            continue
        c = len(grouped)
        index[s] = c
        group = [s]
        for u in group:
            for v in back[u]:
                if v not in index:
                    group.append(v)
                    index[v] = c
        grouped.append(group)
    successors = [{index[v] for u in group for v in machine[u]
                   if v >= 0 and index[v] != i} for i, group in enumerate(grouped)]
    return grouped, successors


def determinant(machine, group):
    """det(I-Q) for one diagonal block, via traces and Newton identities."""
    m, members = len(group), set(group)
    traces = [defaultdict(int) for _ in range(m + 1)]
    for start in group:
        paths = {(start, 0): 1}
        for n in range(1, m + 1):
            nxt = defaultdict(int)
            for (s, k), c in paths.items():
                for bit, v in enumerate(machine[s]):
                    if v in members:
                        nxt[v, k + bit] += c
                        if v == start:
                            traces[n][k + bit, n - k - bit] += c
            paths = nxt
    parts = [{(0, 0): 1}]
    for n in range(1, m + 1):
        d = defaultdict(int)
        for i in range(1, n + 1):
            if traces[i] and parts[n - i]:
                for key, c in product(traces[i], parts[n - i]).items():
                    d[key] -= c
        assert all(c % n == 0 for c in d.values())
        parts.append({key: c // n for key, c in d.items() if c})
    return {k: v for part in parts for k, v in part.items()}


def numerator(pair, den):
    """Multiply the output-one difference by den, then divide by 1-x-y."""
    m = sum(map(len, pair))
    result = defaultdict(int)
    for machine, sign in zip(pair, (1, -1)):
        paths = {(0, 0): sign}
        for n in range(1, m + 1):
            nxt, stop = defaultdict(int), defaultdict(int)
            for (s, k), c in paths.items():
                for bit, dest in enumerate(machine[s]):
                    if dest == OUT1:
                        stop[k + bit, n - k - bit] += c
                    if dest >= 0:
                        nxt[dest, k + bit] += c
            for (i, j), c in product(stop, den).items():
                if i + j <= m:
                    result[i, j] += c
            paths = nxt
            if not paths:
                break
    r = {}
    for n in range(m + 1):
        for i in range(n + 1):
            j = n - i
            c = result.get((i, j), 0) + r.get((i - 1, j), 0) + r.get((i, j - 1), 0)
            if c:
                if n == m:
                    raise ValueError('not equivalent on the open interval')
                r[i, j] = c
    return r


def ray(poly, l, r, axis=None):
    out = [0] * (1 + max((i + j for i, j in poly), default=0))
    for (i, j), c in poly.items():
        out[i + j] += c * l**i * r**j * (1 if axis is None else (i, j)[axis])
    return trim(out)


class Point:
    """x=(a+J)/2, y=1-x, J^2=-b, with a,b in Q[z] at an isolated root."""
    def __init__(self, root, a, b, real):
        self.root, self.real, self.b = root, real, b
        imag = () if real else (Q(1, 2),)
        self.one = ((1,), ())
        self.zero = ((), ())
        self.x = scale(a, Q(1, 2)), imag
        self.y = add((1,), scale(a, Q(-1, 2))), scale(imag, -1)
        self.powers = [[self.one], [self.one]]
        self.term = lru_cache(maxsize=32768)(self.term)

    def times(self, x, y):
        a, b = x
        c, d = y
        return (divide(add(mul(a, c), scale(mul(self.b, mul(b, d)), -1)), self.root.poly)[1],
                divide(add(mul(a, d), mul(b, c)), self.root.poly)[1])

    def term(self, i, j):
        for k, arg, powers in zip((i, j), (self.x, self.y), self.powers):
            while len(powers) <= k:
                powers.append(self.times(powers[-1], arg))
        return self.times(self.powers[0][i], self.powers[1][j])

    def vanishes(self, pair):
        return all(self.root.zero(a) for a in pair)

    def coefficient(self, poly, k=0, l=0):
        """Coefficient under x -> x(1+u), y -> y(1+v)."""
        a = b = ()
        for (i, j), c in poly.items():
            if i >= k and j >= l:
                x, y = self.term(i, j)
                weight = c * comb(i, k) * comb(j, l)
                a, b = add(a, scale(x, weight)), add(b, scale(y, weight))
        return a, b

    def survives(self, poly, order, slope=None):
        """Any nonzero coefficient through the requested (weighted) order?"""
        if order < 0:
            return False
        if slope is None:
            return any(not self.vanishes(self.coefficient(poly, k, n - k))
                       for n in range(order + 1) for k in range(n + 1))
        # Replace u,v by (den-num)*u+v, -num*u+v to avoid division.
        num, den = slope
        left, right = add(den, scale(num, -1)), scale(num, -1)
        pw = [[(1,)], [(1,)]]
        for row, arg in zip(pw, (left, right)):
            for _ in range(order):
                row.append(divide(mul(row[-1], arg), self.root.poly)[1])
        for n in range(order + 1):
            sources = [self.coefficient(poly, i, n - i) for i in range(n + 1)]
            for u in range(max(0, 2 * n - order), n + 1):
                a = b = ()
                for i, src in enumerate(sources):
                    for t in range(max(0, u - n + i), min(i, u) + 1):
                        coeff = scale(mul(pw[0][t], pw[1][u - t]),
                                      comb(i, t) * comb(n - i, u - t))
                        v, w = self.times(src, (coeff, ()))
                        a, b = add(a, v), add(b, w)
                if not self.vanishes((a, b)):
                    return True
        return False


class Model:
    def __init__(self, pair):
        self.parts = []
        self.den = {(0, 0): 1}
        for machine in pair:
            groups, succ = components(machine)
            factors = [determinant(machine, s) for s in groups]
            self.parts.append((factors, succ))
            for factor in factors:
                self.den = product(self.den, factor)
        self.R = numerator(pair, self.den)

    def classify(self, p):
        """Return (height, excess exponent), for an exact rational p."""
        if not isinstance(p, (int, Q)) or not 0 < p < 1:
            raise ValueError('use Fraction in the open unit interval')
        l, r = p.numerator, p.denominator - p.numerator
        d = ray(self.den, l, r)
        if len(d) == 1:
            return 0, None
        root = Root(d)
        height, critical = 0, []
        for factors, succ in self.parts:
            dp = [0] * len(factors)
            for i in reversed(range(len(factors))):
                if root.zero(ray(factors[i], l, r)):
                    critical.append(factors[i])
                    dp[i] = 1
                dp[i] += max((dp[j] for j in succ[i]), default=0)
            height = max(height, dp[0])
        assert height > 0
        if not self.R or len(critical) <= height:
            return height, 0
        a = trim([1, 0, l*l - r*r])
        b = add((0, 0, 4*l*l), scale(mul(a, a), -1))
        sign = root.sign(b)
        if sign < 0:
            return height, 0
        pt = Point(root, a, b, sign == 0)
        slopes = []
        for f in critical:
            if pt.vanishes(pt.coefficient(f)):
                dx, dy = ray(f, l, r, 0), ray(f, l, r, 1)
                slopes.append((dx, add(dx, dy)))
        count = len(slopes)
        if pt.survives(self.R, count - height - 1):
            return height, 1
        for num, den in slopes:
            same = sum(root.zero(add(mul(num, d0), scale(mul(n0, den), -1)))
                       for n0, d0 in slopes)
            if same > height and pt.survives(
                    self.R, count + same - 2 * height - 1, (num, den)):
                return height, Q(1, 2)
        return height, 0


if __name__ == '__main__':
    for make in (unequal_time, first_change, block_pair):
        test = Model(make())
        for p in (Q(1, 3), Q(1, 2), Q(2, 3)):
            print(make.__name__, str(p), 'h, beta =', test.classify(p))

