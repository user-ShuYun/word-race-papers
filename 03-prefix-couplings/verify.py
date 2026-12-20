"""Reproducibility checks. Run with Python 3.10+ and assertions enabled."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product
from math import comb, pi, sqrt, tanh
from random import Random

from classify import Model
from matcher import regular_map, regular_stop, block_data, switch_table
from matcher import (Matcher, OUT0, OUT1, block_pair, first_change, output,
                     prepend, step, tangent_pair, unequal_time)


def mass(row, p):
    n = len(row) - 1
    return sum(c * p**k * (1-p)**(n-k) for k, c in enumerate(row))


def brute(pair, n):
    """Enumerate the full layer. No ranking needed for the optimal value."""
    a, b = pair
    matcher = Matcher(*pair)
    d, ta, tb = matcher.profile(n)
    counters = [Counter(), Counter()]
    seen, visits, stopped = set(), Counter(), 0
    for chars in product('01', repeat=n):
        w = ''.join(chars)
        k = w.count('1')
        va, vb = output(a, w), output(b, w)
        counters[0][k, va] += 1
        counters[1][k, vb] += 1
        result = matcher.map(w)
        if result is None:
            visits[k] += 1
            continue
        v, t = result
        assert v not in seen and v[t:] == w[t:] and v.count('1') == k
        seen.add(v)
        assert va is not None and va == output(b, v[:t]) == output(a, w[:t])
        assert matcher.map(v, 1) == (w, t)
        stopped += 1
    for k in range(n + 1):
        matched = sum(min(c[k, label] for c in counters) for label in [0, 1])
        assert visits[k] == d[k] == comb(n, k) - matched
        assert ta[k] == counters[0][k, None] and tb[k] == counters[1][k, None]
    print(f"  {n:2} bits: {2**n:7} strings, {stopped:7} inverse checks, pending {sum(d)}")


def literal_counts(pair, depth):
    """Ordinary unpruned transition counts for comparison with the matcher."""
    m = Matcher(*pair)
    rows = [{(0, 0): 1}, {(0, 0): 1}]
    for n in range(depth + 1):
        tail, a, b = m.profile(n)
        for k in range(n + 1):
            matches = sum(min(row.get((label, k), 0) for row in rows)
                          for label in (OUT0, OUT1))
            assert tail[k] == comb(n, k) - matches
            for live, row in zip((a, b), rows):
                assert live[k] == comb(n, k) - sum(
                    row.get((s, k), 0) for s in (OUT0, OUT1))
        for side in [0, 1]:
            nxt = defaultdict(int)
            for (s, k), count in rows[side].items():
                for bit in (0, 1):
                    nxt[step(pair[side], s, bit), k + bit] += count
            rows[side] = nxt


def block_signed(n):
    """Signed type counts by terminal-series expansion, no automaton pruning."""
    # Compute U1 and U2 independently by division by x^2 + y^2.
    tags = []
    for removed in ([0, 0, 0, 0, 16, 0, 0, 0, 0],
                    [1, 0, 0, 0, 14, 0, 0, 0, 1]):
        coeffs = [comb(8,k) - removed[k] for k in range(9)]
        for k in range(2, 9):
            coeffs[k] -= coeffs[k-2]
        assert coeffs[7:] == [0, 0]
        tags.append(coeffs[:7])
    walk = {0: 1}
    rows = [0]
    for t in range(1, n + 1):
        rows = [a+b for a, b in zip([0]+rows, rows+[0])]
        if t < 18 or (t-18) % 8:
            continue
        ell = (t-18)//8
        if ell:
            nxt = defaultdict(int)
            for k, a in walk.items():
                for delta, mult in [(-1, 1), (0, 14), (1, 1)]:
                    nxt[k+delta] += a * mult
            walk = nxt
        for j in range(7):
            center = 6 + 4*ell + j
            rows[center] += 54 * tags[0][j] * 16**ell
            for k, a in walk.items():
                rows[center + 4*k] -= 54 * tags[1][j] * a
    return rows


def regular_checks():
    machine = regular_stop()
    live = {0: 1}
    for n in range(147):
        if n >= 18:
            j, residue = divmod(n-18, 8)
            ref = 3840 * 16**j * 2**residue
            assert Q(sum(live.values()), ref) == 1 + Q(27, 8)*(j+1)
        nxt = defaultdict(int)
        for s, count in live.items():
            for dest in machine[s]:
                if dest >= 0:
                    nxt[dest] += count
        live = nxt
    words, tags, loops, hits = block_data()
    table = switch_table()
    assert len(table) == 57600
    pair = block_pair()
    rng = Random(9427)
    for (tag, last), swapped in table.items():
        assert table[swapped] == (tag,last)
        assert (tag+last).count('1') == ''.join(swapped).count('1')
        j = tags[tag]
        assert tags[swapped[0]] == 1-j and swapped[1] not in loops[j]
    for _ in range(3000):
        tag = rng.choice(sorted(tags))
        j = tags[tag]
        first = ''.join(rng.choices(sorted(loops[j]), k=rng.randrange(7)))
        second = ''.join(rng.choices(sorted(loops[1-j]), k=rng.randrange(7)))
        hit = rng.choice(sorted(hits))
        last = rng.choice([w for w in words if w not in loops[1-j]])
        w = tag + first + hit + second + last + '011010'
        v, depth = regular_map(w)
        assert depth == len(w)-6 and regular_map(v) == (w,depth)
        assert w.count('1') == v.count('1') and w[depth:] == v[depth:]
        assert output(pair[0], w) == output(pair[1],v)
        assert output(machine, w[:depth-1]) is None and output(machine,w[:depth]) == 0
    print("Regular stopping DFA:", len(machine), "transient states, tail through 146")
    print("Selector/exit switch: 28,800 pairs, 3,000 seeded loop swaps")


def walk_sums(checkpoints):
    """Exact return sum G_J with a common denominator 16^J."""
    a_prev, a, g = 0, 1, 1
    for j in range(max(checkpoints) + 1):
        if j in checkpoints:
            yield j, Q(g, 1 << (4*j))
        # (1 - 28 z + 192 z^2)^(-1/2)
        top = 14 * (2*j+1) * a - 192 * j * a_prev
        assert top % (j+1) == 0
        a_prev, a = a, top // (j+1)
        g = 16*g + a


def examples():
    one = Matcher(*first_change())
    for n in range(1, 257):
        d, a, b = one.profile(n)
        expect = [1] + [int((2*k-n) % 3 != 0) for k in range(1, n)] + [1]
        assert d == expect and sum(a) == sum(b) == 2
    print("First-change identity: all 1 <= n <= 256, all types")
    assert sum(d) == 172
    for p in (Q(1,2), Q(1,3), Q(3,5), Q(7,8)):
        q = 1-p
        z = p*q
        exact = (2-z)/(3+z*z)
        partial = sum(mass(one.profile(n)[0],p)-p**n-q**n for n in range(1,81))
        # k+l > 80 implies k>40 or l>40. The full double sum has mass 1.
        assert 0 < exact-partial <= p**40+q**40
        if p == Q(1,2):
            assert exact == Q(4,7) and 1+p/q+q/p+exact == Q(25,7)
    print("Mean additional bits: four rational checks, 4/7 at fairness")
    print("  n, fair D/T, D/(nT) at p=1/2+1/n")
    for n in (16, 64, 128, 256):
        d, a, _ = one.profile(n)
        p = Q(1, 2) + Q(1, n)
        print(f"  {n:3}   {sum(d)/2:5.1f}   {float(mass(d,p)/(n*mass(a,p))):.8f}")
    print(f"  tilted limit     {tanh(2)/6:.8f}")
    blocks = Matcher(*block_pair())
    # Check every type, including depths away from the two closed-form rows.
    for n in range(1, 145):
        d, a, b = blocks.profile(n)
        assert a == b and d == [t + abs(x) for t, x in zip(a, block_signed(n))]
    print("Block identity: all 1 <= n <= 144, all types")
    for j, g in walk_sums(set(range(16))):
        for n in [18 + 8*j, 19 + 8*j]:
            d, a, b = blocks.profile(n)
            assert Q(sum(d), sum(a)) == 1 + Q(9, 160)*g
            assert sum(a) == 3840 * 16**j * (1 + n % 2)
    print("Random-walk ratio: both residue classes for 0 <= J <= 15")
    print("  J     D/T        2^(n/2) D/sqrt(n)     2^((n+1)/2) D'/sqrt(n+1)")
    for j, g in walk_sums({16, 256, 4096, 65536}):
        n = 18 + 8*j
        ratio = 1 + Q(9, 160) * g
        x = float(Q(15,2) * ratio)
        print(f"  {j:5} {float(ratio):10.6f}   {x/sqrt(n):.8f}                 {x*sqrt(2/(n+1)):.8f}")
    print(f"  limit                {27/32/sqrt(2*pi):.8f}                 {27/32/sqrt(pi):.8f}")


def classifications():
    print("Exact (h, beta) from transition tables")
    half = Q(1,2)
    for make, want in [(unequal_time, 0), (first_change, 1), (block_pair, half),
                       (tangent_pair, 0)]:
        pair = make()
        model = Model(pair)
        tests = [(Q(1,3), 0), (half, want), (Q(2,3), 0)]
        if make == tangent_pair:
            tests.append((Q(3,4), 1))
        results = []
        for p, beta in tests:
            h, found = model.classify(p)
            assert (h, found) == (1, beta)
            results.append(f"p={p}: ({h},{found})")
        print(" ", make.__name__, tuple(map(len, pair)), ", ".join(results))
    balanced = [''.join(w) for w in product('01',repeat=8) if w.count('1') == 4]
    for make, want in [(first_change, 1), (block_pair, half)]:
        pair = make()
        for h in (2, 3):
            if want == 1:
                pair = prepend(pair, 6, {'111111'}, {'000000'})
            else:
                pair = prepend(pair, 8, set(balanced[:16]), set(balanced[16:]))
            assert Model(pair).classify(half) == (h, want)
            print(f"  {make.__name__}, with {h-1} gates: ({h},{want})")
    assert Model((((OUT0,OUT1),), ((OUT0,OUT1),))).classify(half) == (0, None)
    # Different recognition times, the same probability p, plus a negative test.
    try:
        Model((((OUT0,OUT1),), ((OUT1,OUT0),)))
    except ValueError as error:
        assert 'not equivalent' in str(error)
    else:
        raise AssertionError("accepted inequivalent machines")
    print("Bounded and inequivalent controls passed")


def extended():
    # Randomly relabel 01 and 10 branches at the root, preserving all types.
    rng = Random(932047)
    for _ in range(24):
        size = rng.randrange(1, 6)
        rows = [(1, 2), (OUT0, 3), (3, OUT1)]
        rows.extend((rng.choice([OUT0, OUT1, *range(3, 3+size)]),
                     rng.choice([OUT0, OUT1])) for _ in range(size))
        other = rows.copy()
        other[1] = (OUT0, rng.choice([OUT1, OUT0]))
        rows[2] = (other[1][1], OUT1)
        # Heads count is identical for the swapped prefixes, so histories pair directly.
        literal_counts((tuple(rows), tuple(other)), 25)
    print("24 seeded prefix swaps checked through depth 25")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("do not disable Python assertions")
    for make, n in [(first_change, 14), (block_pair, 18), (tangent_pair, 12),
                    (unequal_time, 12)]:
        print(make.__name__)
        pair = make()
        brute(pair, n)
        literal_counts(pair, 80)
    print("All four unpruned transition checks passed through depth 80")
    extended()
    examples()
    regular_checks()
    classifications()
    print("All checks passed.")

