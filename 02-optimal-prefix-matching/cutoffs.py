"""Independent certificates for cutoff lengths of finite parts in word races.

Run without arguments for the example, 201 optima and the rare-letter tests.
With a file argument, check a positive JSON certificate from
finite_parts.py. A file name of - reads JSON from standard input.
Only Python's standard library and integer arithmetic are used.

The counting recursion is based on the first completion in an appended
word. It does not use a prefix automaton or the interval selection rule.
A record type is identified by (length, ones) BEFORE the target. On the
second side the entire record is complemented. The checker verifies the
certificate, not that it was produced by any particular algorithm.
"""
import argparse
from itertools import product
import json
from math import comb
from fractions import Fraction as Q
from pathlib import Path
import sys


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def shift(row):
    """Multiply by 1+t."""
    return [x+y for x, y in zip(row+[0], [0]+row)]


def capacities(v, w, N):
    """All capacities through preceding length N.

    If a word t is appended to a safe history of length n, its first
    completion has a unique winner z and uses a suffix of z of length
    l-j as a prefix of t. The preceding history of z then has length
    n-j. The full match (j=0) gives the row being computed.
    """
    ell = len(v)
    overlap = []
    for target in (v, w):
        overlap.append([(side, j, source[:j].count("1"))
                        for side, source in enumerate((v, w))
                        for j in range(1, ell) if source[j:] == target[:ell-j]])
    history = [[], []]
    safe = [1]

    def subtract(row, sub, k):
        for i, x in enumerate(sub):
            row[i+k] -= x

    for n in range(N+1):
        if n:
            safe = shift(safe)
        if n >= ell:
            for side, target in enumerate((v, w)):
                subtract(safe, history[side][n-ell], target.count("1"))
        require(min(safe) >= 0, "negative safe count")
        for side, rules in enumerate(overlap):
            row = safe[:]
            for owner, j, k in rules:
                if n >= j:
                    subtract(row, history[owner][n-j], k)
            require(min(row) >= 0, "negative capacity")
            history[side].append(row)
    return history[0], [r[::-1] for r in history[1]]


def check_flags(v, w):
    require(isinstance(v, str) and isinstance(w, str) and len(v) == len(w)
            and v != w and not set(v+w)-set("01"), "bad pair")
    require(v.count("1") == w.count("0"), "terminal counts differ")
    # Check the polynomial identity in Theorem 9 at 2*ell-1 distinct
    # odds. Clear (1+t)^(ell-1) in both directions. The difference
    # has degree at most 2*ell-2, so this is exact interpolation.
    def cleared(x, y, t):
        a = b = 0
        for j in range(len(x)):
            u = x[:j].count("1")
            c = (int(x.startswith(x[j:]))-int(y.startswith(x[j:])))
            d = c*(1+t)**(len(x)-1-j)
            a += d*t**u
            b += d*t**(j-u)
        return a*b
    for t in range(1, 2*len(v)):
        require(cleared(v, w, t) == cleared(w, v, t), "odd symmetry fails")


def compare_direct(v, w, rows, N):
    """Enumerate all preceding strings through N, independent of overlaps."""
    for i, (x, y) in enumerate(((v, w), (w, v))):
        for n in range(N+1):
            counts = [0]*(n+1)
            for bits in product("01", repeat=n):
                rec = "".join(bits)+x
                if x not in rec[:-1] and y not in rec[:-1]:
                    counts[bits.count("0" if i else "1")] += 1
            require(counts == rows[i][n], "literal string count differs")


def lower(a, b, N):
    """Smallest depth passing the two necessary coefficient inequalities.

    Return the last failing coefficient as a witness. A nonpositive
    result in both directions is only a lower-bound test.
    """
    x = [0]
    y = [0]
    witness = None
    for n, (u, v) in enumerate(zip(a, b)):
        if n:
            x, y = shift(x), shift(y)
        # x = mandatory A minus all available B, and vice versa for y.
        for k in range(n+1):
            x[k] += (u[k] if n <= N else 0)-v[k]
            y[k] += (v[k] if n <= N else 0)-u[k]
        if n >= N:
            if max(x+y) <= 0:
                return n, witness
            z, side = (x, "A") if max(x) >= max(y) else (y, "B")
            witness = (n, side, z.index(max(z)), max(z))
    raise ValueError("need more capacity rows")


def balance(rows, N, stop):
    """Try a direct selection by type, never reversing the running sign.

    A positive residual calls for B records. Add as many as needed
    subject to capacity. Deal with negative residuals symmetrically.
    No claim that this works or is optimal on unrestricted pairs.
    """
    a, b = rows
    chosen = []
    r = [0]
    for n in range(stop+1):
        if n:
            r = shift(r)
        u, v = a[n], b[n]
        if n > N:
            u = [min(c, max(0, -x)) for c, x in zip(u, r)]
            v = [min(c, max(0, x)) for c, x in zip(v, r)]
        chosen.append((u, v))
        r = [x+i-j for x, i, j in zip(r, u, v)]
        if n >= N and not any(r):
            return chosen
    return None


def by_binomial(chosen):
    """Check both sides directly after homogeneous expansion."""
    M = len(chosen)-1
    diff = [0]*(M+1)
    for n, (u, v) in enumerate(chosen):
        C = [comb(M-n, j) for j in range(M-n+1)]
        for k, (a, b) in enumerate(zip(u, v)):
            if a != b:
                for j, w in enumerate(C):
                    diff[k+j] += (a-b)*w
    require(not any(diff), "the homogeneous polynomials differ")


def verify(doc, cap=512):
    """Validate nested coverage and equal masses for each submitted part."""
    v, w = doc["v"], doc["w"]
    check_flags(v, w)
    require(doc["odd"] is True and doc["complementary_counts"] is True,
            "incorrect flags or a negative instance")
    groups = doc["parts"]
    require(isinstance(groups, list) and groups, "no parts")
    ell = len(v)
    previous = ell-1
    for group in groups:
        n, m = group["through"], group["end"]
        require(type(n) is int and type(m) is int and previous < n <= m,
                "inconsistent lengths")
        require(cap == 0 or m <= cap, "increase --limit to cover the given data")
        previous = m
    M = previous-ell
    rows = capacities(v, w, M)
    compare_direct(v, w, rows, min(12, M))
    seen = [{}, {}]
    out = []
    for group in groups:
        N = group["through"]-ell
        m = group["end"]-ell
        take = [([0]*(j+1), [0]*(j+1)) for j in range(m+1)]
        sizes = []
        for i, name in enumerate(("A", "complemented_B")):
            types = group[name]
            require(isinstance(types, list) and types, "empty side")
            total = 0
            for item in types:
                require(isinstance(item, list) and len(item) == 4 and
                        all(type(a) is int for a in item), "invalid type row")
                n, k, begin, end = item
                require(0 <= k <= n <= m, "type outside cutoff")
                require(0 <= begin < end <= rows[i][n][k], "invalid rank interval")
                # The generator consistently selects initial rank intervals.
                require(seen[i].get((n, k), 0) == begin, "duplicate or skipped rank")
                seen[i][n, k] = end
                take[n][i][k] += end-begin
                total += end-begin
            sizes.append(total)
            require(all(seen[i].get((j, k), 0) == x for j in range(N+1)
                        for k, x in enumerate(rows[i][j])), "missing required records")
        by_binomial(take)
        lb, _ = lower(*rows, N)
        require(lb <= m, "impossible cutoff")
        candidate = balance(rows, N, lb)
        if candidate is not None:
            by_binomial(candidate)
        out.append((N+ell, m+ell, *sizes, lb+ell, candidate is not None))
    return out


def power_inequalities():
    # Prefix states "", 0, 1, 01, 10, 010, 100, 0101, 1000.
    # -1 is an absorbing exit of weight zero in each matrix product.
    edges = [(1, 2), (1, 3), (4, 2), (5, 2), (6, 3),
             (6, 7), (8, 3), (5, -1), (1, -1)]
    for p, a, side in [(37, 958527, -1), (13, 963020, 1)]:
        def mv(x):
            return [(50-p)*x[i]+p*x[j] for i, j in edges]+[0]
        x = [1]*9+[0]
        for _ in range(30):
            x = mv(x)
        y = mv(x)
        require(min(x[:-1]) > 0 and all(side*(1000000*y[i]-50*a*x[i]) > 0
                for i in range(9)), "matrix comparison failed")
    require(958527**250*1000000**31 < 963020**281, "power comparison failed")


def example():
    v, w = "10001", "01011"
    check_flags(v, w)
    power_inequalities()
    print("The two matrix inequalities and the integer-power comparison pass.")
    rows = capacities(v, w, 250)
    compare_direct(v, w, rows, 15)
    print("Direct string counts agree through preceding length 15.")
    print("through  minimum  last failure: depth, side, preceding ones, excess")
    for n in range(201):
        m, witness = lower(*rows, n)
        take = balance(rows, n, m)
        require(take is not None and len(take)-1 == m, "no exact optimum")
        for j, pair in enumerate(take):
            for i in (0, 1):
                require(all(0 <= x <= c for x, c in zip(pair[i], rows[i][j])),
                        "invalid upper bound")
                if j <= n:
                    require(pair[i] == rows[i][j], "not all required records chosen")
        # A fresh Horner expansion checks the proposed homogeneous identity.
        left, right = [], []
        for j, (u, z) in enumerate(take):
            if j:
                left, right = shift(left), shift(right)
            else:
                left = right = [0]
            left = [x+y for x, y in zip(left, u)]
            right = [x+y for x, y in zip(right, z)]
        require(left == right, "different masses")
        if n in (3, 5, 7, 10, 20, 40, 80, 120, 200):
            by_binomial(take)
            d, side, k, excess = witness
            print(n+5, m+5, d+5, side, k, excess)
    print("All 201 minima for total depths 5 to 205 have matching lower and upper certificates.")


def nearest(x, t):
    """Round t*x to a nearest integer with ties towards zero."""
    p, q = t.numerator, t.denominator
    return (-1 if x < 0 else 1)*((2*p*abs(x)+q-1)//(2*q))


def allowed(scale, cap, start, a, b, h):
    """Largest member of the interval on the designated types."""
    out = cap
    for k in range(start, len(a)-start):
        x, y, z = a[k], b[k], h[k]
        require(min(x, y) >= 2, "small mixed capacity")
        if z < 0:
            x, y, z = y, x, -z
        if z:
            top = (1-scale)*x+scale*y-Q(3, 2)
            out = min(out, scale+top/z)
    require(scale < out <= cap, "scale did not advance")
    return out


def end_selection(rows, m, J, eps):
    """Try the modification in Section 7, in the rare-letter orientation.

    Return three preceding lengths and all selected capacities. The
    last argument is an exact rational. Invalid parameter choices may
    fail. A finite verification of the returned lists always follows.
    """
    old = [0]
    scale = Q(0)
    end = middle = None
    take = []
    h = [0]
    require(0 < eps < 1 and 1 <= J and 2*J+2 < m, "bad band sizes")
    for n, (a, b) in enumerate(zip(*rows)):
        if n:
            h = shift(h)
        h = [z+x-y for x, y, z in zip(a, b, h)]
        require(a == b[::-1] and h == [-v for v in reversed(h)],
                "need the symmetric rare case")
        if n <= m:
            take.append((a, b))
            if n == m:
                old = [0]*(n+1)
            continue
        prev = shift(old)
        if end is None:
            r = [0]*(n+1)
            hit = True
            for k in range(1, J+1):
                require(h[k] > 0, "wrong sign")
                R = nearest(h[k], eps)
                r[k] = min(R, prev[k]+a[k])
                r[n-k] = -r[k]
                hit = hit and (r[k] == R)
            if hit:
                end = n
        elif middle is None:
            scale = allowed(scale, eps, J+1, a, b, h)
            r = [nearest(z, eps if min(k, n-k) <= J else scale)
                 for k, z in enumerate(h)]
            if scale == eps:
                middle = n
        else:
            scale = allowed(scale, Q(1), 1, a, b, h)
            r = [nearest(z, scale) for z in h]
        inc = [x-y for x, y in zip(r, prev)]
        require(all(-y <= t <= x for x, y, t in zip(a, b, inc)),
                "an increment is outside the permitted interval")
        # H-U is the carry for the actual selected histories.
        wanted = [x-y-t for x, y, t in zip(a, b, inc)]
        A = [max(0, t) for t in wanted]
        B = [max(0, -t) for t in wanted]
        require(all(0 <= x <= i and 0 <= y <= j
                    for x, y, i, j in zip(A, B, a, b)), "bad selection")
        take.append((A, B))
        old = r
        if middle is not None and r == h:
            by_binomial(take)
            return end, middle, n, take
    raise ValueError("need a higher cutoff or other band parameters")



def bands_test():
    trials = 0
    print("Rare digits. All lengths in this table exclude the terminal word.")
    print("d  through  ends-settled  common-scale  selected")
    for d in range(2, 10):
        v, w = "1"+"0"*(d+1), "10"+"1"*d
        check_flags(v, w)
        rows = capacities(v, w, 400)
        require(rows == capacities(v, "1"*d+"01", 400), "two boundary forms disagree")
        for m in (16, 32, 64):
            i, j, n, take = end_selection(rows, m, m//8, Q(1, 16))
            print(f"{d:1d} {m:7d} {i:12d} {j:13d} {n:9d}")
            trials += 1
    print(f"{trials} selections verified in both rare-word forms, with J=m/8 and cap 1/16.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("file", nargs="?", help="positive JSON certificate, or - for stdin")
    p.add_argument("--limit", type=int, default=512, help="total length cap for supplied certificates (0 for none)")
    args = p.parse_args()
    if not args.file:
        example()
        return bands_test()
    obj = (json.load(sys.stdin) if args.file == "-" else
           json.loads(Path(args.file).read_text(encoding="utf-8-sig")))
    details = verify(obj, args.limit)
    print("through end A B lower-bound tight")
    for row in details:
        print(*row)
    print("Verified rank intervals, coverage and mass identities for every supplied part.")


if __name__ == "__main__":
    main()
