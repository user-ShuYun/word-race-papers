"""Exact finite checks for waiting-time reversals in races between words.

Run with Python 3.9 or later, using only the standard library:

    python verify.py

Each row counts ordered pairs (A, B) with E[T_A] > E[T_B] and
P(T_A < T_B) > 1/2.  The two maxima are taken separately.  The column
immediately following each maximum counts its attaining ordered pairs.
A dash indicates that the set of reversals is empty.

Enumeration uses the overlap formula and integer cross multiplication.
For the proposed extremizers, a separate absorbing Markov chain calculation
checks the two individual means and the race probability over the rationals.
"""

from fractions import Fraction
from itertools import product


def overlap(x, y, q):
    """Sum q**k over nonempty suffixes of x equal to prefixes of y."""
    return sum(q**k for k in range(1, len(x) + 1) if y.startswith(x[-k:]))


def enumerate_reversals(q, n):
    """Examine all pairs, skipping cross overlaps when the means rule them out."""
    alphabet = tuple(map(str, range(q)))
    words = ["".join(w) for w in product(alphabet, repeat=n)]
    means = [(w, overlap(w, w, q)) for w in words]
    count = gap = gap_count = probability_count = 0
    numerator, denominator = 0, 1
    for A, a in means:
        for B, b in means:
            if a <= b:
                continue
            x = a - overlap(A, B, q)
            y = b - overlap(B, A, q)
            if y <= x:  # y/(x+y) <= 1/2
                continue
            count += 1
            if a - b > gap:
                gap, gap_count = a - b, 1
            elif a - b == gap:
                gap_count += 1
            comparison = y * denominator - (x + y) * numerator
            if comparison > 0:
                numerator, denominator, probability_count = y, x + y, 1
            elif comparison == 0:
                probability_count += 1
    return count, gap, gap_count, Fraction(numerator, denominator), probability_count


def repeat_to_length(block, length):
    return (block * ((length + len(block) - 1) // len(block)))[:length]


def gap_pair(q, n):
    A = repeat_to_length("01", n)
    return A, A[1:] + (A[-1] if q == 2 else "2")


def probability_pair(q, n):
    """Construct one candidate maximizer in each residue class."""
    m = n - 1
    if q == 2:
        if n == 4:
            return "0101", "1011"
        if n % 3 == 1:
            block = ("0010", "0010", "0001", "0100")[n % 4]
        else:
            block = "010" if n % 3 == 0 else "001"
        # Break the periodic continuation at both ends of the common word.
        flip = {"0": "1", "1": "0"}
        alpha, beta = flip[block[-1]], flip[block[m % len(block)]]
    else:
        if n % 2 == 0:
            block, alpha = "01", "0"
        else:
            block, alpha = (("010", "1"), ("001", "0"), ("010", "1"))[m % 3]
        beta = "2"
    W = repeat_to_length(block, m)
    return alpha + W, W + beta


def probability_formula(q, n):
    """Evaluate the two exact formulas of Theorem 2 independently."""
    N = q**n
    if q == 2:
        if n == 4:
            return Fraction(9, 14)
        if n % 3 == 0:
            return Fraction(7 * (N - 2), 10 * N + 4)
        if n % 3 == 2:
            return Fraction(7 * N, 10 * N + 16)
        offset = (8, 16, 32, 4)[n % 4]
        return Fraction(15 * (N if n % 4 == 2 else N - 2), 22 * N + offset)
    d = 2 if n % 2 == 0 else 3
    H = sum(q**i for i in range(n - 1, 0, -d)) - q
    if d == 3 and (n - 1) % 3 == 0:
        H += 2 * q - q**2
    return Fraction(N, 2 * N - H)


def check_periodic_ends(q, D, m):
    """Inspect the conditional experiment in the proof of the counting bound.

    Test the two extension restrictions, the probability bound for each
    short match, and the symmetry exchanging the proper border weights.
    """
    alphabet = tuple(map(str, range(q)))
    different = positive = 0
    matches = [0] * D
    for letters in product(alphabet, repeat=D):
        W = repeat_to_length("".join(letters), m)
        for j in range(2, D):
            if (m - j + 1) % D and W[:j - 1] == W[-(j - 1):]:
                matches[j] += 1
        for alpha, beta in product(alphabet, repeat=2):
            if alpha == letters[-1] or beta == letters[m % D]:
                continue
            A, B = alpha + W, W + beta
            U = overlap(A, A, q) - q**(m+1)
            V = overlap(B, B, q) - q**(m+1)
            assert max(U, V) < q**D
            different += int(U != V)
            positive += int(U > V)
            if U > V:
                v = overlap(B, A, q)
                assert v < q**(D+1)
                u = overlap(A, B, q)
                assert u == overlap(W, W, q)
                N = q**(m+1)
                p = Fraction(N + V - v, 2*N + U + V - u - v)
                c = Fraction(2*q - 1, q)
                Z = u - q**m - U + (c - 1) * (V - v)
                assert p - 1/c == Z / (c * (2*N + U + V - u - v))
    assert different == 2 * positive and different * q**6 >= q**(D+2)
    for j in range(2, D):
        assert matches[j]**2 * q**(j-1) <= q**(2*D)


def markov(q, *targets):
    """Return the mean stopping time and the first target's win probability.

    Transient states are proper prefixes, including the empty word. After
    reading a letter, keep the longest suffix that is still such a prefix,
    unless a target has just been completed. The two right-hand sides of
    (qI - N) correspond to time spent and absorption at the first target,
    where N counts letters giving each transient-to-transient transition.
    """
    prefixes = {w[:i] for w in targets for i in range(len(w))}
    states = sorted(prefixes, key=lambda s: (len(s), s))
    index = {s: i for i, s in enumerate(states)}
    size = len(states)
    matrix = []
    for i, state in enumerate(states):
        row = [0] * size + [q, 0]
        row[i] = q
        for letter in range(q):
            t = state + str(letter)
            if t in targets:
                row[-1] += int(t == targets[0])
                continue
            while t not in index:
                t = t[1:]
            row[index[t]] -= 1
        matrix.append(list(map(Fraction, row)))

    # Gauss-Jordan elimination with both right-hand sides at once.
    for col in range(size):
        pivot = next(i for i in range(col, size) if matrix[i][col])
        matrix[col], matrix[pivot] = matrix[pivot], matrix[col]
        divisor = matrix[col][col]
        matrix[col] = [x / divisor for x in matrix[col]]
        for i, row in enumerate(matrix):
            factor = row[col]
            if i != col and factor:
                matrix[i] = [x - factor * y for x, y in zip(row, matrix[col])]
    return tuple(matrix[index[""]][-2:])


def check_pair(q, n, pair):
    A, B = pair
    assert len(A) == len(B) == n and A != B
    assert set(A + B) <= set(map(str, range(q)))
    a, b = overlap(A, A, q), overlap(B, B, q)
    u, v = overlap(A, B, q), overlap(B, A, q)
    p = Fraction(b - v, a - u + b - v)
    assert a > b and 2 * p > 1, (q, n, pair)
    assert markov(q, A) == (a, 1), (q, n, A)
    assert markov(q, B) == (b, 1), (q, n, B)
    assert markov(q, A, B) == (p * a + (1 - p) * v, p), (q, n, pair)
    return a - b, p


def main():
    if not __debug__:
        raise SystemExit("Run without -O to enable the verification assertions.")
    print(" q   n   reversals   max_gap   #gap       max_p     #p")
    for q, limit in ((2, 11), (3, 6), (4, 5)):
        for n in range(1, limit + 1):
            count, gap, ng, p, np = enumerate_reversals(q, n)
            assert (count > 0) == (n >= (4 if q == 2 else 3)), (q, n)
            if count:
                predicted = sum(q**k for k in range(n - 2, 0, -2))
                if q == 2 and n % 2 == 0:
                    predicted -= q
                assert gap == predicted, (q, n, gap, predicted)
                assert check_pair(q, n, gap_pair(q, n))[0] == gap, (q, n)
                assert check_pair(q, n, probability_pair(q, n))[1] == p, (q, n)
                assert p == probability_formula(q, n), (q, n, p)
            print(f"{q:2} {n:3} {count:11} {gap or '-':>9} {ng:6} "
                  f"{str(p) if count else '-':>11} {np:6}")
    experiments = 0
    for q, limit in ((2, 8), (3, 6)):
        for D in range(5, limit + 1):
            for m in range(D+1, 2*D+1):
                check_periodic_ends(q, D, m)
                experiments += 1
    print(f"Periodic conditioning checks passed: {experiments}.")
    for q in range(2, 10):
        for n in range(4 if q == 2 else 3, 161):
            A, B = probability_pair(q, n)
            x = overlap(A, A, q) - overlap(A, B, q)
            y = overlap(B, B, q) - overlap(B, A, q)
            assert Fraction(y, x+y) == probability_formula(q, n), (q, n)
    print("Extremizer formula checks passed for q = 2 through 9, n up to 160.")


if __name__ == "__main__":
    main()
