"""Exact checks of the asymptotic cutoff ratio in Section 9 of the supplement.

No floating point, network, external files or third-party packages.
Interval endpoints in I are integers in units 1 / 2**76. Each product
and quotient is rounded outwards. All radii in the proof are normalized
to letter weights 1-p, p. CPython 3.9+ with assertions enabled.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache

BITS = 76
S = 1 << BITS


class I:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        assert lo <= hi
        self.lo = lo
        self.hi = hi

    def __add__(self, b):
        if isinstance(b, int):
            return I(self.lo+b*S, self.hi+b*S)
        return I(self.lo+b.lo, self.hi+b.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return -self + b

    def __mul__(self, b):
        if isinstance(b, int):
            return I(self.lo*b, self.hi*b) if b >= 0 else I(self.hi*b, self.lo*b)
        ends = (self.lo*b.lo, self.lo*b.hi, self.hi*b.lo, self.hi*b.hi)
        return I(min(ends)//S, -(-max(ends)//S))

    __rmul__ = __mul__

    def __truediv__(self, b):
        if isinstance(b, int):
            assert b > 0
            return I(self.lo//b, -(-self.hi//b))
        assert b.lo > 0
        # Enclose the reciprocal first, then use an outward product.
        return self*I(S*S//b.hi, -(-S*S//b.lo))

    def meet(self, other):
        return I(max(self.lo, other.lo), min(self.hi, other.hi))


def point(a, b=1):
    assert b > 0
    return I(a*S//b, -(-a*S//b))


def determinant():
    """Check det(I-M(x,y)) from the nine state graph by subset expansion."""
    dest = ((1,2),(1,3),(4,2),(5,2),(6,3),(6,7),(8,3),(5,-1),(1,-1))
    rows = {0:Counter({(0,0):1})}
    for i,(a,b) in enumerate(dest):
        new = {}
        for mask,poly in rows.items():
            for col,dx,dy,c in ((i,0,0,1),(a,0,1,-1),(b,1,0,-1)):
                if col < 0 or (mask >> col) & 1:
                    continue
                sign = -c if bin(mask>>(col+1)).count("1")%2 else c
                acc = new.setdefault(mask | (1<<col), Counter())
                for (j,k),v in poly.items():
                    acc[j+dx,k+dy] += sign*v
        rows = new
    got = {m:c for m,c in rows[511].items() if c}
    # (1-x-y)(1+x y^3)+x^2 y^2 (x+y)-x^3 y^4 (1-y)
    expected = {(0,0):1, (1,0):-1, (0,1):-1, (1,3):1, (1,4):-1,
                (3,2):1, (3,4):-1, (3,5):1}
    assert got == expected,got
    print("Nine-state determinant verified from the directed edges.")


@lru_cache(None)
def root(p):
    """For integer p denoting p/S, enclose u by integer sign bisection."""
    q = S-p
    def F(u):
        return (u-S)*(u**7+p*q**3*u**3) + p*p*q*q*(S*u**3-p*q*q*(u-q))
    lo,hi = 9*S//10, S
    assert F(lo)<0<=F(hi)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if F(mid) < 0:
            lo = mid
        else:
            hi = mid
    return I(lo,hi)


def terms(p,u):
    q = 1-p
    w = p*q
    k = w*w
    kp = 2*w*(1-2*p)
    v = w*q
    vp = q*(q-2*p)
    R = v*q
    Rp = q*q*(q-3*p)
    U = u*u
    W = U*u
    N = W-v*(u-q)
    T = W*(U*U+R)
    Np,Nu = -vp*(u-q)-v, 3*U-v
    Tp,Tu = Rp*W, 7*W*W+3*R*U
    Fp = (u-1)*Tp+kp*N+k*Np
    Fu = W*W*(8*u-7)+R*U*(4*u-3)+k*Nu
    der = -Fp/Fu
    return (der,Fu,N,T,Np,Nu,Tp,Tu,w,k,kp,vp,R,Rp,U,W)


def log_factor(z):
    """L(z)=-log(1-z)/z and its derivative, regular at zero."""
    assert 0<=z.lo and 10*z.hi<=S+10
    A = B = I(0,0)
    for j in reversed(range(16)):
        A = A*z+point(1,j+1)
        B = B*z+point(j+1,j+2)
    tail = I(0,point(2,10**16).hi)
    return A+tail, B+tail


def info(p):
    """Return enclosures of f(center), f, f', and V/(p(1-p))."""
    c = (p.lo+p.hi)//2
    reach = I(p.lo-c,p.hi-c)
    uc = root(c)
    pc = I(c,c)
    _,_,Nc,Tc,*_ = terms(pc,uc)
    fc = Nc/Tc*log_factor(1-uc)[0]
    u = I(9*S//10,S)
    for _ in range(5):
        du = terms(p,u)[0]
        u = u.meet(uc+reach*du)
    du,Fu,N,T,Np,Nu,Tp,Tu,w,k,kp,vp,R,Rp,U,W = terms(p,u)
    q = 1-p
    kpp = 2*(1-2*p)*(1-2*p)-4*w
    Npp = -2*(p-2*q)*(u-q)-2*vp
    Tpp = 6*q*(p-q)*W
    Fpp = (u-1)*Tpp+kpp*N+2*kp*Np+k*Npp
    Fpu = Tp+(u-1)*3*Rp*U+kp*Nu-k*vp
    Fuu = W*U*(56*u-42)+R*u*(12*u-6)+6*k*u
    ddu = -(Fpp+2*Fpu*du+Fuu*du*du)/Fu
    V = 1+(1-2*p)*du/u+w*(ddu/u-du*du/U)
    G = N/T
    Gp = (Np+Nu*du-G*(Tp+Tu*du))/T
    L,Lp = log_factor(1-u)
    f = G*L
    fp = Gp*L-G*Lp*du
    return fc, f, fp, V


def show(x,n=12):
    def value(a):
        return f"{a//10**n}.{a%10**n:0{n}d}"
    assert x.lo>=0
    return "["+value(x.lo*10**n//S)+", "+value(-(-x.hi*10**n//S))+"]"


def verify():
    lo = point(11241334,10**7)
    hi = point(11241335,10**7)
    grid = [(j,7) for j in range(128)]
    counts = Counter()
    vmax = S
    upper = 0
    while grid:
        j,d = grid.pop()
        assert d <= 36
        h = S >> (d+1)
        p = I(2*j*h,2*(j+1)*h)
        a0,a,da,V = info(p)
        b0,b,db,W = info(1-p)
        derivative = (da*b+a*db)/(b*b)
        ratio = a0/b0+I(-h,h)*derivative
        if ratio.hi<hi.lo and min(V.lo,W.lo)>S//2:
            counts[d] += 1
            upper = max(upper,ratio.hi)
            vmax = min(vmax,V.lo,W.lo)
        else:
            grid.extend([(2*j,d+1),(2*j+1,d+1)])
    assert sum(Fraction(m,2**j) for j,m in counts.items())==1
    print("Accepted intervals by dyadic depth:",sorted(counts.items()))
    print("Total number of accepted intervals:",sum(counts.values()))
    assert 100*vmax > 72*S
    print("Lower bound for V/(p(1-p)) at least",show(I(vmax,vmax))[1:15])
    print("An upper bound for the maximum is",show(I(upper,upper)).split(", ")[1][:-1])
    # Enclose the ratio throughout the rounding interval around 7403/10000.
    P = point(7403,10000)
    true_value = info(P)[1]/info(1-P)[1]
    assert true_value.lo>lo.hi
    assert 10**12*true_value.lo > 1124133428462*S
    assert 10**12*true_value.hi < 1124133428463*S
    print("At p = 7403/10000:",show(true_value))
    print("The asymptotic ratio lies strictly between 1.1241334 and 1.1241335.")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O or -OO.")
    determinant()
    verify()

