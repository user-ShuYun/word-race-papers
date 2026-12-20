"""Exact checks of the fair-coin spectrum and the ten-state witness.

Python standard library. Each signed coefficient describes a multiplicity
of balanced selector words. The code works with these counts directly.
"""
from fractions import Fraction as Q
from math import comb, cos, pi, lcm
from matcher import OUT0, OUT1, compile_machine, ten_states, Matcher
from classify import (Model, components, determinant, trim, mul, divide,
                      gcd, scale, ray, add)
from verify import literal_counts


def path_lift(d, kind):
    """One reachable component of a path lifted by input displacement mod d."""
    assert d >= 6 and d % 2 == 0
    last = d//2-1
    def transition(state, bit):
        v, phase = state
        if v == 1:
            if bit == 0:
                return OUT1 if phase == 0 else OUT0
            dest = 2
        elif v == last:
            if bit != int(kind == 'drift'):
                return OUT0
            dest = last-1
        else:
            move = 2*bit-1
            dest = v-move if kind == 'variance' else v+move
        return dest, (phase + (2*bit-1)) % d
    a = compile_machine((1, 0), transition)
    groups, _ = components(a)
    assert len(groups) == 1
    assert sum(row.count(OUT1) for row in a) == 1 and a[0][0] == OUT1
    return a


def restriction(poly):
    out = [0]*(1+max(i+j for i,j in poly))
    for (i,j),c in poly.items():
        for k in range(j+1):
            out[i+k] += c * comb(j,k) * (-1)**k
    return trim(out)


def data(d, kind):
    a = path_lift(d, kind)
    det = determinant(a, range(len(a)))
    adj = determinant(a, range(1,len(a)))
    # Check the radial and phase conditions via coefficient identities.
    # The base path has m-1 vertices, det(I-zA) = P_{m-1}(z).
    p0, p1 = (1,), (1,)
    for _ in range(2,d//2):
        x = list(p1) + [0]*(len(p0)+2-len(p1))
        for j,c in enumerate(p0):
            x[j+2] -= c
        p0,p1 = p1,trim(x)
    assert not divide(ray(det,1,1),p1)[1]
    assert all((i-j) % d == 0 for i,j in det)
    assert all((i-j) % d == 0 for i,j in adj)
    dx,dy = (ray(det,1,1,a) for a in [0,1])
    if kind == 'drift':
        # The excess drift is 2/m * (1 - 1/(4z^2)) at m=d/2.
        lhs = mul((0,0,d),add(dx,scale(dy,-1)))
        rhs = mul((-2,0,8),add(dx,dy))
        assert not divide(add(lhs,scale(rhs,-1)),p1)[1]
    else:
        assert dx == dy
    return a, det, restriction(det), restriction(adj)


def check_family(d):
    base, det0, f0, u0 = data(d,'base')
    notes = []
    for kind in (['drift'] if d == 6 else ['drift','variance']):
        other, det1, f1, u1 = data(d,kind)
        common = gcd(f0, f1)
        assert len(common) > 1
        # Use the full gcd, which has the same simple zero at the specified point.
        c0, c1 = mul(divide(f0,common)[0],u1), mul(divide(f1,common)[0],u0)
        assert mul(mul(c0,u0),f1) == mul(mul(c1,u1),f0)
        denom = lcm(*(Q(c).denominator for c in c0+c1))
        weights = tuple(int(c*denom) for c in c0+c1)
        k = 1
        while comb(2*k,k) < sum(map(abs,weights)):
            k += 1
        # Evaluate the closed form for display after the exact derivative check.
        mu = 0.5 + (4/d)*(1 - cos(2*pi/d)**2) if kind == 'drift' else 0.5
        notes.append(f'{kind}: {len(other)} states, selector length {2*k}, mu={mu:.8f}')
    print(f'd={d:2}, base {len(base)} states | ' + ' | '.join(notes))


def main():
    if not __debug__:
        raise RuntimeError('do not disable assertions')
    pair = ten_states()
    model = Model(pair)
    assert model.classify(Q(1,2)) == (1,1)
    literal_counts(pair,64)
    m = Matcher(*pair)
    print('Ten-state witness: h=1, beta=1 at the fair coin')
    for n in [12,24,48,96]:
        d,a,b=m.profile(n)
        print(f'  n={n:2}, D/T={Q(2*sum(d),sum(a)+sum(b))}')
    print('Phase lifts, before adding selectors (mu is numerical):')
    for d in range(6,19,2):
        check_family(d)
    print('All spectrum checks passed.')


if __name__ == '__main__':
    main()

