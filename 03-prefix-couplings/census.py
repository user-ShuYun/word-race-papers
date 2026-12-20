"""Independent census of nonconstant-output stopping automata through 3 states.

Here nonconstant-output means that both terminal labels occur on some
finite input. A fair-bit extractor can have both labels but constant law.
The number of states excludes the two absorbing decisions.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product, combinations
from matcher import compile_machine, OUT0, OUT1
from classify import Model, components
from verify import literal_counts


def machines(n):
    """Enumerate all transition tables in breadth-first canonical state order."""
    found = set()
    for edges in product(range(-2, n), repeat=2*n):
        if OUT0 not in edges or OUT1 not in edges:
            continue
        rows = tuple(zip(edges[::2], edges[1::2]))
        m = compile_machine(0, lambda s,b: rows[s][b])
        if len(m) != n or m in found:
            continue
        try:
            components(m)
        except ValueError:  # not almost surely halting
            continue
        found.add(m)
    return sorted(found)


def hit_probability(machine, l, d):
    """Solve (dI - l M_1 - (d-l) M_0) f = r with exact fractions."""
    n = len(machine)
    rows = []
    for i, targets in enumerate(machine):
        row = [Q(0)]*(n+1)
        row[i] = Q(d)
        for v, weight in zip(targets, (d-l, l)):
            if v >= 0:
                row[v] -= weight
            elif v == OUT1:
                row[n] += weight
        rows.append(row)
    for i in range(n):
        pivot = next(k for k in range(i,n) if rows[k][i] != 0)
        rows[i], rows[pivot] = rows[pivot], rows[i]
        base = rows[i]
        rows[i] = [x/base[i] for x in base]
        for k in range(n):
            if k != i and rows[k][i]:
                w = rows[k][i]
                rows[k] = [a-w*b for a,b in zip(rows[k],rows[i])]
    return rows[0][-1]


def main():
    if not __debug__:
        raise RuntimeError("do not disable assertions")
    grouped = defaultdict(list)
    fair = Counter()
    for n in range(1,4):
        tables = machines(n)
        print(f"{n} transient states: {len(tables)} canonical machines")
        for m in tables:
            # A difference numerator has degree at most 6. Seven test points suffice.
            key = tuple(hit_probability(m,l,8) for l in range(1,8))
            grouped[key].append(m)
            fair[key[3]] += 1
    pairs = Counter()
    count = 0
    for group in grouped.values():
        for a,b in combinations(group,2):
            count += 1
            h,beta = Model((a,b)).classify(Q(1,2))
            pairs[h, beta] += 1
            literal_counts((a,b), 24)
    total = sum(fair.values())
    all_pairs = total*(total-1)//2
    fair_pairs = sum(n*(n-1)//2 for n in fair.values())
    print("Distinct machines:", total)
    print("Unordered distinct pairs:", all_pairs)
    print("Different laws on (0,1):", len(grouped))
    print("Unordered distinct pairs agreeing at p=1/2:", fair_pairs)
    print("Unordered distinct pairs agreeing throughout (0,1):", count)
    print("Fair-only agreements (not identical laws):", fair_pairs-count)
    print("Classification at p=1/2 for identical laws:")
    for (height,beta), total in sorted(pairs.items()):
        print(f"  h={height}, beta={beta}: {total}")
    print("All equivalence and independent type-count checks through depth 24 passed.")


if __name__ == '__main__':
    main()

