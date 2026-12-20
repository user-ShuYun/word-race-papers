"""Independent integer checks for Waiting-time reversals in word races.

Python 3.9+, no third-party packages. Do not use -O. The default range
takes seconds to minutes depending on the machine. We use a border table
on a concatenation, count both end extensions separately, compare with
direct binary-string arithmetic, and bound the constants by finite events.
"""
from fractions import Fraction
from itertools import product
from collections import Counter

def corr(x, y, q):
    """Border chain of y + sentinel + x, via the Knuth-Morris-Pratt recurrence."""
    s = y + (-1,) + x
    failure = [0] * len(s)
    for i in range(1, len(s)):
        j = failure[i-1]
        while j and s[j] != s[i]:
            j = failure[j-1]
        failure[i] = j + (s[j] == s[i])
    j, z = failure[-1], 0
    while j:
        z += q**j
        j = failure[j-1]
    return z

def triples(q, n):
    """Count all pairs at or above q/(2q-1) by enumerating length n+1 words."""
    scale = 10**25
    N, m = q**n, n-1
    count = positive = floors = 0
    dist = Counter()
    for W in product(range(q), repeat=m):
        matches = [j for j in range(m) if j == 0 or W[:j] == W[-j:]]
        X = sum(q**j for j in matches if j)
        u = q**m + X
        U = [0]*q
        V = [0]*q
        back = [[q * (a == b) for b in range(q)] for a in range(q)]
        for j in matches:
            a, b = W[-j-1], W[j]
            U[a] += q**(j+1)
            V[b] += q**(j+1)
            back[a][b] += q**(j+2)
        if q**n <= 4100:
            assert u == corr(W,W,q)
            for a in range(q):
                A = (a,) + W
                B = W + (a,)
                assert U[a] + N == corr(A,A,q)
                assert V[a] + N == corr(B,B,q)
                for b in range(q):
                    B = W + (b,)
                    assert back[a][b] == corr(B,A,q)
                    if A != B: assert u == corr(A,B,q)
        for a,b in product(range(q), repeat=2):
            if U[a] <= V[b]: continue
            v = back[a][b]
            x, y = N + U[a] - u, N + V[b] - v
            # Exact excess = difference of reduced or unreduced rationals.
            num = y*(2*q-1) - q*(x+y)
            den = (x+y)*(2*q-1)
            assert num == q*(X-U[a]) + (q-1)*(V[b]-v)
            assert x > 0 and y > 0
            if num < 0: continue
            assert X >= q and y > x
            count += 1
            dist[matches[-1]] += 1
            if num > 0:
                positive += 1
                floors += scale*num//den
    assert sum(dist.values()) == count
    return count, positive, floors, floors + positive, scale

def full(q, n):
    """All ordered pairs by base-q suffix and prefix arithmetic. Tiny reference cases."""
    N = q**n
    pw = [q**k for k in range(n+1)]
    def digit_score(i,j):
        return sum(pw[k] for k in range(1,n+1) if i%pw[k] == j//pw[n-k])
    a = [digit_score(i,i) for i in range(N)]
    count = pos = 0
    total = Fraction(0)
    for i in range(N):
        for j in range(N):
            if a[i] <= a[j]: continue
            x = a[i]-digit_score(i,j)
            y = a[j]-digit_score(j,i)
            if (q-1)*y < q*x: continue
            count += 1
            excess = Fraction(y,x+y) - Fraction(q,2*q-1)
            pos += excess > 0
            total += excess
    return count, pos, total

def period_table():
    """Check all primitive binary blocks with first letter zero, simultaneous failures."""
    expected = {
        (3,0,'010'):(2,0,2,-4), (3,2,'001'):(2,0,0,-2),
        (4,0,'0010'):(2,0,2,-8), (4,0,'0110'):(2,0,2,-8),
        (4,1,'0010'):(4,0,2,14), (4,2,'0001'):(2,0,0,-2),
        (4,2,'0011'):(2,0,0,-2), (4,3,'0100'):(2,0,2,-4),
        (4,3,'0001'):(6,0,0,26)}
    for n in range(11, 101):
        N = 2**n
        for d in [2,3,4]:
            actual = {}
            for tail in product((0,1), repeat=d-1):
                P = (0,) + tail
                if any(P == P[j:]+P[:j] for j in range(1,d)): continue
                W = (P*n)[:n-1]
                A = (1-P[-1],) + W
                B = W + (1-P[(n-1)%d],)
                U,V = corr(A,A,2)-N,corr(B,B,2)-N
                if U <= V: continue
                actual[d,n%d,''.join(map(str,P))] = (
                    U, V, corr(B,A,2), (2**d-1)*corr(W,W,2)-2**(d-1)*N)
            assert actual == {k:v for k,v in expected.items() if k[:2]==(d,n%d)}
    print("All period-table rows (and exclusions) agree for n = 11,...,100.")

def direct_kappa(q,r,L):
    """Finite enumeration of the experiment in the paper for an independent cross-check."""
    idx = sorted({0, r+1, *range(1,L+2), *range(r-L,r+1)})
    gt = lt = 0
    for s in product(range(q), repeat=len(idx)):
        p = dict(zip(idx,s))
        matches = [j for j in range(L+1)
                   if all(p[k] == p[r-j+k] for k in range(1,j+1))]
        for a,b in product(range(q),repeat=2):
            if a == p[0] or b == p[r+1]: continue
            diff = sum(q**(j+1)*((p[r-j]==a)-(p[j+1]==b)) for j in matches)
            gt += diff > 0
            lt += diff < 0
    assert gt == lt
    return Fraction(gt,q**(len(idx)+2))

# In the binary alphabet, on E_r, alpha and beta are forced.
# Mismatch at a match j is a single affine relation on four fair bits.
# Evaluate the union of these events by inclusion-exclusion, using
# elementary row reduction to count the solutions of each system.
# The low bit encodes the constant in every affine relation. 
def constraints(r,L):
    """List necessary affine bit equalities for a discrepancy at j, given E."""
    labels = {}
    def bit(i):
        return 1 << labels.setdefault(i, len(labels)+1)
    def left(j):
        return bit(r-j) if r is not None else bit(('end',j))
    def right(j):
        return bit(j+1) if r is not None else bit(('start',j))
    alpha_beta = (bit(0)^bit(r+1)) if r is not None else (bit('a')^bit('b'))
    return [[left(j-1-i)^right(i) for i in range(j)]+
            [1^left(j)^right(j)^alpha_beta] for j in range(L+1)]

def add(basis,eqns):
    sol=basis.copy()
    for x in eqns:
        while x>1:
            lead=x.bit_length()
            if lead not in sol:
                sol[lead]=x
                break
            x ^= sol[lead]
        if x==1: return None
    return sol

def interval(r,L):
    rules=constraints(r,L)
    def union(j,base):
        count=0
        for i in range(j-1,-1,-1):
            both=add(base,rules[i])
            if both is None:continue
            if len(both)==len(base):
                return 1<<(2*L+4-len(base))
            count+=(1<<(2*L+4-len(both)))-union(i,both)
        return count
    # conditional probability that the two weights differ, divided by 8:
    # P(E)=1/4 and the two strict comparisons have identical probabilities.
    prob=Fraction(union(L+1,{}),2**(2*L+7))
    return prob, prob+Fraction(1,2**(L+3))

def circle_certificate(values, err):
    """Lower bound for |B_2| on the full unit circle by rational points.

    For a real polynomial, reflection and a sign reduce the parameter
    z = (1 + i t)/(1 - i t) to 0 <= t <= 1. All comparisons use integers.
    """
    from math import lcm
    assert err < Fraction(2,10**9)
    slope = sum(j*abs(a) for j,a in enumerate(values))
    assert slope < Fraction(343,1000)
    common = lcm(*(a.denominator for a in values))
    poly = [int(a*common) for a in values]
    grid = 512
    for j in range(grid+1):
        den = grid**2+j**2
        for sign in (-1,1):
            x = sign*(grid**2-j**2)
            y = sign*2*j*grid
            assert x*x+y*y == den*den
            u,v,w = poly[-1],0,1
            for a in reversed(poly[:-1]):
                w *= den
                u,v = x*u-y*v+w*a, x*v+y*u
            # (u+iv)/(w*common) is the exact value of the polynomial.
            assert (u*u+v*v)*10**8 > (78*w*common)**2
            if j == 0:
                assert v == 0 and sign*u < 0
            else:
                assert sign*v < 0
    assert Fraction(78,10000)-slope/grid-err > Fraction(7,1000)
    assert sum(map(abs,values))+err < Fraction(106,1000)
    print("Unit circle: 2 x 513 rational grid points, minimum modulus > 0.0078 on the truncated grid.")
    print("Winding check: opposite real endpoints and reversed imaginary signs at all nonreal nodes.")
    print("Every |z| = 1: 0.007 < |B_2(z)| < 0.106, including truncation and interpolation errors.")



def binary_moments(L=32):
    """Certified coefficients, including every omitted r.

    For r >= 2 the truncation through floor((r-2)/2) has the same
    law as for independent ends.  Both sequences increase to their
    limiting probabilities, with errors <= 2^(-3-floor((r-2)/2)).
    """
    e = Fraction(1, 1 << (L+3))
    scale = Fraction(8,9)
    center = interval(-2,L)[0]
    # The difference of two errors in [0,e] has absolute value <= e.
    values = [scale*(interval(r,L)[0]-center) for r in range(-1,2*L+2)]
    # The sum of the absolute tail starting at r = 2L+2 is <= 4*e.
    err = scale*(len(values)+4)*e
    valsum = sum(values)
    assert Fraction(-7939320,10**8) < valsum-err <= valsum+err < Fraction(-7939318,10**8)
    print(f"Binary moment certificates through j={L}, stored shifts -1 through {2*L+1}.")
    def bound(tag,x,y,places=10):
        unit = 10**places
        fn = lambda k: ('-' if k<0 else '') + f'{abs(k)//unit}.{abs(k)%unit:0{places}d}'
        print(tag,fn(int(x*unit//1)),'..',fn(int(-((-y*unit)//1))))
    bound("Leading coefficient a2",scale*center,scale*(center+e),12)
    bound("L1 error up to",0,err,12)
    bound("Signed mean coefficient",valsum-err,valsum+err)
    alternating = sum(values[::2])-sum(values[1::2])
    bound("B_2(-1)",alternating-err,alternating+err)
    assert Fraction(4524,10**5) < alternating-err < alternating+err < Fraction(4525,10**5)
    circle_certificate(values, err)
    total = sum(map(abs,values))
    bound("Absolute mean coefficient",total-err,total+err)
    # Orthogonal shift and the triangle inequality bound the inner products.
    product_error = 2*max(map(abs,values))*err + err**2
    def product(h):
        return sum(x*y for x,y in zip(values, values[h:]))
    var = product(0)
    assert var>product_error
    bound("pi^2 times variance coefficient",var-product_error,var+product_error)
    for h,low,high in [(1,169,171),(2,414,416)]:
        cross=product(h)
        a=(cross-product_error)/(var+product_error)
        b=(cross+product_error)/(var-product_error)
        assert Fraction(low,1000)<a<b<Fraction(high,1000)
        bound("Limiting correlation, lag "+str(h),a,b,8)

def main():
    if not __debug__: raise SystemExit("Run without -O.")
    period_table()
    for L in range(5):
        for r in range(-2,2*L+4):
            assert interval(r,L)[0] == direct_kappa(2,r,L), (r,L)
    print("Binary truncated probabilities agree with direct counting in 50 cases.")
    print("Certified enclosures for binary kappa (fraction endpoints)")
    vals={}
    for r in [-2,-1,0,1,2]:
        lo,hi=interval(r,22)
        vals[r]=lo,hi
        print(f"{r:3}  {lo} .. {hi}   ({float(lo):.9f} .. {float(hi):.9f}, rounded)")
    assert vals[-1][0]>vals[-2][1]>vals[-2][0]>vals[0][1]
    lo,hi=vals[-2]
    print("Binary linear coefficient",lo*8/9,"..",hi*8/9)
    binary_moments()
    print(" q  n  # >= p0   # > p0     total excess rounded to 9 digits")
    for q, maxn, tiny in [(2,18,9),(3,10,5),(4,8,4)]:
        for n in range(2,maxn+1):
            count,pos,lo,hi,scale = triples(q,n)
            if n<=tiny:
                a,b,s = full(q,n)
                assert (a,b)==(count,pos) and lo <= s*scale <= hi
            # Round both rational endpoints to the nearest decimal unit.
            low,high = [(2*z*10**9+scale)//(2*scale) for z in [lo,hi]]
            assert low==high
            print(f"{q:2} {n:2}  {count:7}  {pos:7}    {low//10**9}.{low%10**9:09}")
    print("15 small all-pairs comparisons and all finite checks passed.")

if __name__ == "__main__":
    main()
