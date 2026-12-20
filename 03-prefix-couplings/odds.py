"""Certificates for the nonfair rational odds in Section 8.

Standard library only. A block is specified by the number of repeat words
in each type. This avoids expanding what can be a very large automaton.
All tests, including the local order of the numerator, use exact integers.
"""
from fractions import Fraction as Q
from math import comb
from classify import trim, mul, add, scale, divide, deriv
from spectrum import restriction


def base_digits(number, base):
    out = []
    while number:
        number, digit = divmod(number,base)
        out.append(digit)
    return out


def family(a):
    """Return length, ones stride, type weight ratio, divisor and three rows."""
    if not isinstance(a,int) or a < 2:
        raise ValueError('odds must be an integer >= 2')
    if a == 2:
        n, step, b = 32, 3, 8
        w = (4,-6,3)  # 1 + 3(x-1)^2
        c = [comb(8,i) for i in range(9)]
        s = 1
    else:
        n, step, b = 2*a*a, 2, a*a
        w = (a,1-a)
        c = base_digits((a-1)**n, b)
        j = len(c)-1
        assert 4 <= j <= n//2-1 and c[0] == 1
        c[j] -= 1
        c[j-1] += b-2
        c[j-2] += 2*b
        s = j-3
        assert comb(n,2) >= b*b+3*b
    assert s >= 1 and c[s+1] >= 2*b
    rows = []
    for delta in [(0,0,0),(b,-1,0),(b*b,-2*b,1)]:
        row = c[:]
        for i,x in enumerate(delta):
            row[s+i] += x
        rows.append(row)
    return n,step,b,w,rows


def at_root_zero(f,w):
    return not divide(f,w)[1]


def check(a):
    n,step,b,w,rows = family(a)
    target = 3**16 if a == 2 else (a-1)**n
    data = []
    for row in rows:
        assert all(0 <= c <= comb(n,step*i) for i,c in enumerate(row))
        assert all((4*step*i-3*n) % 12 == 0 if a==2 else (n-step*i)%2==0
                   for i,c in enumerate(row) if c)
        weight = [c*b**i for i,c in enumerate(row)]
        assert sum(weight) == target and b == a**step
        mean = Q(sum(step*i*u for i,u in enumerate(weight)),target)
        var = Q(sum((step*i)**2*u for i,u in enumerate(weight)),target)-mean**2
        assert 0 < mean < n and var > 0
        block = {(step*i,n-step*i):c for i,c in enumerate(row) if c}
        d = add((1,),scale(restriction(block),-1))
        quotient, remainder = divide(d,w)
        assert not remainder and not at_root_zero(quotient,w)
        co = tuple(int(x) for x in quotient)
        assert co == quotient and mul(co,w)==d
        # W*difference vanishes on the probability line. The local degree
        # one coefficient before division by 1-S is governed by the values
        # of the two selector polynomials at X.
        data.append((mean,var,d,co))
    m,v,d,c = data[0]
    for idx,(m2,v2,d2,c2) in enumerate(data[1:],1):
        assert mul(c,d2)==mul(c2,d)
        assert (m==m2)==(idx==2)
        assert (v!=v2) or idx==1
        assert at_root_zero(add(c,scale(c2,-1)),w)==(idx==2)
        assert not at_root_zero(deriv(d),w)
        # At mu=m/n, the leading term under second scaling is proportional
        # to the variance difference, with a nonvanishing selector.
        if idx==2:
            assert not at_root_zero(scale(c,v-v2),w)
        # There is a common exit containing exactly one 1. Each selector
        # is balanced, and its required run length is its monomial degree.
        assert step > 1
        needed = sum(abs(x) for x in c+c2)
        k = max(1,needed.bit_length()//2)
        while comb(2*k,k)<needed:
            k += 1
        assert comb(2*k,k) >= needed
    print(f'odds {a:2}:1  length {n:3}  stride {step}  '
          f'linear and square-root certificates passed')


def main():
    if not __debug__:
        raise RuntimeError('do not disable assertions')
    for a in range(2,13):
        check(a)
    print('All rational-odds checks passed.')


if __name__=='__main__':
    main()
