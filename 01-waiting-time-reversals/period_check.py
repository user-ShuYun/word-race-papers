"""Check the short-period calculation and the coefficient bound of Section 10.

All tests use direct tuple comparisons and exact rational arithmetic.
Every block is tested, including nonprimitive blocks. The event on the
cycle uses only the residue and the single block. The other calculation
uses the full linear words. Pure Python 3.9+, no files or network.
"""
from fractions import Fraction as Q
from itertools import product


def event(block, residue, primitive, left, right):
    """Cyclic description of the numerator of pi_D(m)."""
    D = len(block)
    if D == 1 or not primitive or left == block[-1] or right == block[residue]:
        return False
    cycle = block * 2
    # The largest nonzero digit in U - V settles the sign.
    for j in reversed(range(D - 1)):
        start = (residue - j) % D
        if block[:j] == cycle[start:start+j]:
            a = left == block[start - 1]
            b = right == block[j]
            if a != b:
                return a
    return False


def overlap(x, y, powers):
    return sum(powers[j] for j in range(1, len(x) + 1) if x[-j:] == y[:j])


def check(q, D, r):
    symbols = range(q)
    c = Q(2*q - 1, q)
    T = q**D
    lengths = [3*D + r, 4*D + r]
    powers = [q**k for k in range(max(lengths) + 2)]
    count = 0
    totals = [Q(0), Q(0)]
    target = 1 / (q * T * c * (c - Q(2,T)))
    for block in product(symbols, repeat=D):
        primitive = all(
            block != block[j:] + block[:j] for j in range(1,D))
        good = {(a,b) for a,b in product(symbols, repeat=2)
                if event(block, r, primitive, a, b)}
        count += len(good)
        for k, m in enumerate(lengths):
            w = (block*5)[:m]
            longest = next(j for j in range(m-1, 0, -1) if w[:j] == w[-j:])
            assert longest >= m-D and (longest == m-D) == primitive
            if longest > m-D:
                assert not good
                continue
            R = q**(m-D)
            As = [(x,)+w for x in symbols]
            Bs = [w+(x,) for x in symbols]
            EA = [overlap(A,A,powers) for A in As]
            EB = [overlap(B,B,powers) for B in Bs]
            for x,y in product(symbols, repeat=2):
                excess = Q(0)
                if EA[x] > EB[y]:
                    u = overlap(As[x], Bs[y], powers)
                    v = overlap(Bs[y], As[x], powers)
                    left, right = EA[x]-u, EB[y]-v
                    assert left + right > 0
                    excess = max(Q(0), Q(right, left+right) - 1/c)
                assert (excess > 0) == ((x,y) in good), (q,D,r,m,block,x,y)
                if excess:
                    assert abs(excess - target) <= Q(2, q*R)
                totals[k] += excess
    # q^(1-i) N equals the number of triples in the conditional law.
    # Thus F_{i,D} is the ordinary sum of the excesses on that event.
    pi_D = Q(count,q*q*T)
    limit = q*pi_D / (c * (c-Q(2,T)))
    assert limit == count*target
    for m, observed in zip(lengths, totals):
        assert abs(observed - limit) <= Q(2*q*T, q**(m-D))
    return count, limit, totals


def discrepancy(r,L):
    """Return truncated kappa_r as a polynomial in 1/q (twice the value).
    Products of equality indicators are stored by the partition they impose.
    The last two labels are independent end letters.
    """
    from collections import defaultdict
    labels = sorted({0,r+1,*range(1,L+2),*range(r-L,r+1)})
    index = {j:i for i,j in enumerate(labels)}
    a,b = len(labels),len(labels)+1
    unit = tuple(range(b+1))
    def merge(t,i,j):
        x,y = sorted((t[i],t[j]))
        if x == y:
            return t
        return tuple(x if z == y else z for z in t)
    def exact(t):
        return len(t)-len(set(t))
    def add(acc,t,n):
        acc[t] += n
        if acc[t] == 0:
            del acc[t]
    states = defaultdict(int,{unit:1})
    for i,k in ((a,0),(b,r+1)):
        for t,mult in list(states.items()):
            add(states,merge(t,i,index[k]),-mult)
    for j in range(L+1):
        for t,mult in list(states.items()):
            for h in range(1,j+1):
                t = merge(t,index[h],index[r-j+h])
            t1 = merge(t,a,index[r-j])
            t2 = merge(t,b,index[j+1])
            t12 = merge(t1,b,index[j+1])
            add(states,t1,-mult)
            add(states,t2,-mult)
            add(states,t12,2*mult)
    odds = defaultdict(int,{0:1,1:-2,2:1})
    for t,mult in states.items():
        odds[exact(t)] -= mult
    return [(k,m) for k,m in odds.items() if m]


def nonbinary_certificate():
    """One polynomial inequality for every q >= 3, at truncation five."""
    from math import comb
    L = 5
    K = 2*L+5
    def expanded(r):
        # Twice q^K times the truncated probability, in powers of q-3.
        poly = discrepancy(r,L)
        assert all(0 <= k <= K for k,_ in poly)
        return [sum(v * comb(K-k,j) * 3**(K-k-j)
                    for k,v in poly if K-k >= j) for j in range(K+1)]
    independent = expanded(-2)
    diffs = []
    for r in range(-1, 2*L+2):
        diffs.append([x-y for x,y in zip(expanded(r),independent)])
    # (15q-13)q^8 is twice q^15 times the l^1 error.
    error = [sum(a*comb(k,j)*3**(k-j) for k,a in ((9,15),(8,-13)) if k>=j)
             for j in range(K+1)]
    gap = [-row[1]-sum(abs(x) for i,x in enumerate(row) if i != 1)-e
           for row,e in zip(zip(*diffs),error)]
    assert gap[-1] == 0
    for j in range(K):
        assert 1000*gap[j] > 8*comb(K-1,j)*3**(K-1-j)
    print("All q >= 3: coefficients of the lower bound in q-3, constant first")
    print(*gap)
    print("Uniform dominance by the coefficient of z, gap > 1/1000.")


def main():
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    nonbinary_certificate()
    cells = triples = cases = 0
    print("q  D  sum of eligible counts over residues   nonzero residues")
    for q, maximum in [(2,9), (3,6), (4,4)]:
        for D in range(1, maximum+1):
            data = [check(q,D,r) for r in range(D)]
            eligible = sum(n for n,_,_ in data)
            print(q, f"{D:2d}", f"{eligible:26d}", f"{sum(n>0 for n,_,_ in data):20d}")
            cells += D
            triples += 2*D*q**(D+2)
            cases += 2*eligible
            if q == 2 and D == 3:
                # m = 3D + r, not n = 3D + r.
                assert [x[0] for x in data] == [0,2,2]
                for r,(_,limit,totals) in enumerate(data):
                    print("   m mod 3 =",r," L =",limit," F =",totals[0],"then",totals[1])
    print("Residue classes:", cells, "at two lengths each.")
    print("Block and endpoint triples, including nonprimitive blocks:", triples)
    print("Positive cases on the longest-border event:", cases)
    print("All event equivalences and error bounds hold in this finite range.")


if __name__ == "__main__":
    main()
