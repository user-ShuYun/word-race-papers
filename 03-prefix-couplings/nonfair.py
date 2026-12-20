"""An independent positive-exponent test at nonfair rational biases.

This uses the last subsection of Section 8. It shares Model's polynomials
and component DAG with classify.py but neither isolates a real root nor
calls its order tests. Python standard library only.
"""
from fractions import Fraction as Q
from math import comb
from classify import ray


def sign3(a, b):
    """Exact sign of a+b*sqrt(3), for rational a,b."""
    if not b:
        return (a>0)-(a<0)
    if b < 0:
        return -sign3(-a,-b)
    if a >= 0:
        return 1
    return (3*b*b > a*a)-(3*b*b < a*a)


def compare_radius(poly, a):
    """Compare radius of a*M1+M0 with sqrt(3) or a-1.

    Leading powers of z due to zero eigenvalues can be omitted.
    The return value is -1, 0 or 1 in increasing order of radius.
    """
    f = ray(poly,a,1)
    d = len(f)-1
    constant = None
    for k in range(d+1):
        x = y = 0
        for i in range(k,d+1):
            coeff = f[d-i]*comb(i,k)
            j = i-k
            if a == 2:
                if j % 2:
                    y += coeff*3**(j//2)
                else:
                    x += coeff*3**(j//2)
            else:
                x += coeff*(a-1)**j
        sign = sign3(x,y)
        if sign < 0:
            return 1
        if k == 0:
            constant = sign
    return -constant


def times(u,v):
    """Multiply coordinate pairs representing x+y*sqrt(-3)."""
    x,y = u
    z,w = v
    return x*z-3*y*w,x*w+y*z


def evaluate_terms(poly,a):
    """Yield monomial values at the candidate, with common denominator removed."""
    if a == 2:
        x,y,d = (3,1),(0,-1),3
    else:
        x,y,d = (a,0),(-1,0),a-1
    m = max(i+j for i,j in poly)
    xp = [(1,0)]
    yp = [(1,0)]
    dp = [1]
    for _ in range(m):
        xp.append(times(xp[-1],x))
        yp.append(times(yp[-1],y))
        dp.append(dp[-1]*d)
    for (i,j),c in poly.items():
        u,v = times(xp[i],yp[j])
        h = c*dp[m-i-j]
        yield i,j,u*h,v*h


def slope(terms):
    """Return None off the pole. At a pole, phase conjugacy removes all phases."""
    if sum(u for i,j,u,v in terms) or sum(v for i,j,u,v in terms):
        return None
    x = sum(i*u for i,j,u,v in terms)
    y = sum(j*u for i,j,u,v in terms)
    assert x+y and not any(v for i,j,u,v in terms)
    return Q(x,x+y)


def survives(terms, bound, mu=None):
    """Truncated bivariate expansion using direct binomial coefficients."""
    if bound < 0:
        return False
    for degree in range(bound+1):
        for k in range(degree+1):
            j = degree-k
            if mu is not None and k+2*j > bound:
                continue
            x = y = 0
            for u,v,s,t in terms:
                if u+v < degree:
                    continue
                if mu is None:
                    c = comb(u,k)*comb(v,j)
                else:
                    left,right = mu.denominator-mu.numerator,-mu.numerator
                    # Choose k slope increments, then j equal radial increments.
                    c = comb(u+v-k,j)*sum(
                        comb(u,z)*comb(v,k-z)*left**z*right**(k-z)
                        for z in range(max(0,k-v),min(u,k)+1))
                x += s*c
                y += t*c
            if x or y:
                return True
    return False


def exponent(model, p):
    """Given an equivalence-checked Model, return beta or None if acyclic."""
    if not isinstance(p,Q) or not 0 < p < 1 or p == Q(1,2):
        raise ValueError('p must be a nonfair Fraction strictly between zero and one')
    if len(model.den) == 1:
        return None
    a,r = p.numerator,p.denominator-p.numerator
    swap = a < r
    if swap:
        a,r = r,a
    if r != 1 or not model.R:
        return 0

    def orient(f):
        return {(j,i):v for (i,j),v in f.items()} if swap else f

    height = 0
    slopes = []
    for factors,succ in model.parts:
        dp = [0]*len(factors)
        for j in reversed(range(len(factors))):
            poly = orient(factors[j])
            comp = compare_radius(poly,a)
            if comp > 0:
                return 0
            dp[j] = max((dp[k] for k in succ[j]),default=0)
            if comp == 0:
                dp[j] += 1
                mu = slope(list(evaluate_terms(poly,a)))
                if mu is not None:
                    slopes.append(mu)
        height = max(height,dp[0])
    count = len(slopes)
    if count <= height:
        return 0
    terms = list(evaluate_terms(orient(model.R),a))
    if survives(terms,count-height-1):
        return 1
    for mu in set(slopes):
        same = slopes.count(mu)
        if same > height and survives(terms,count+same-2*height-1,mu):
            return Q(1,2)
    return 0
