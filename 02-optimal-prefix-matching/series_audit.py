"""Independent two-variable power series audit of the finite-part proof.

Use x for a one, y for a zero. Let U and V mark the two self overlaps
and S and T their cross overlaps v->w, w->v. A match of length l-j is
weighted by the removed prefix. Set f=U-S, g=V-T and use m_v,m_w for
the two target monomials. Cutting at the first completed target gives
A=g/D, B_original=f/D, where
D=(1-x-y)(UV-ST)+m_v*g+m_w*f.
The matched second side B is B_original(y,x). Within each homogeneous
degree m, coefficients of x^k y^(m-k) count the preceding histories.
We compare this calculation with the prefix-automaton implementation.

This is a finite test, not an estimate for unbounded degree or input length.
"""
from fractions import Fraction
from itertools import product
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
from math import comb
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
import finite_parts as fp

# Represent a monomial by its total degree and exponent of x.
def plus(a,b,sign=1):
    c=a.copy()
    for k,m in b.items():
        c[k]=c.get(k,0)+sign*m
        if not c[k]:del c[k]
    return c
def mul(a,b):
    c=defaultdict(int)
    for (j,k),m in a.items():
        for (u,v),r in b.items():c[j+u,k+v]+=m*r
    return {k:m for k,m in c.items() if m}
def star(g):
    return {(j,j-k):m for (j,k),m in g.items()}
def unit(pair):return {pair:1}

def overlap(a,b):
    return tuple((j,a[:j].count('1')) for j in range(len(a)) if b.startswith(a[j:]))
@lru_cache(None)
def evaluation(poly,n):
    # Coefficients of degree n-1 in p=t/(1+t), after clearing the denominator.
    h=[0]*n
    for j,k in poly:
        for u in range(n-j):h[u+k]+=comb(n-1-j,u)
    return tuple(h)
def odd(sig):
    l,c,U,S,V,T=sig
    def norm(A,B):
        f=[x-y for x,y in zip(evaluation(A,l),evaluation(B,l))]
        return [sum(f[i]*f[i+d] for i in range(l-d)) for d in range(l)]
    return norm(U,S)==norm(V,T)
def data(sig):
    l,c,U,S,V,T=sig
    U,S,V,T=({k:1 for k in w} for w in [U,S,V,T])
    f=plus(U,S,-1);g=plus(V,T,-1)
    D=mul({(0,0):1,(1,0):-1,(1,1):-1},plus(mul(U,V),mul(S,T),-1))
    D=plus(plus(D,mul(unit((l,c)),g)),mul(unit((l,l-c)),f))
    assert D[0,0]==1
    return f,g,D

def series(num,D,N):
    bydegree=defaultdict(list)
    for (j,q),a in D.items():
        if j:bydegree[j].append((q,a))
    rows=[]
    for n in range(N+1):
        nxt=[num.get((n,k),0) for k in range(n+1)]
        for j,terms in bydegree.items():
            if j>n:continue
            for d,a in terms:
                for k,h in enumerate(rows[n-j]):nxt[k+d]-=a*h
        assert min(nxt)>=0 and sum(nxt)<=1<<n
        yield nxt
        rows.append(nxt)
def signatures(n):
    # A signature records total counts and all four weighted overlaps.
    # The two counts sum to n. Full pairs with the same signature give
    # exactly the same formal power series in the two letter weights.
    stats={}
    groups=defaultdict(list)
    for w in map(''.join,product("01",repeat=n)):
        groups[w.count("1")].append(w)
    U={w:overlap(w,w) for g in groups.values() for w in g}
    for i,g in groups.items():
        for v in g:
            for w in groups[n-i]:
                if v==w: continue
                sig=(n,i,U[v],overlap(v,w),U[w],overlap(w,v))
                if sig not in stats:stats[sig]=[0,(v,w)]
                stats[sig][0]+=1
    return stats
def audit(sig,pair,N,recheck_through=10):
    v,w=pair
    f,g,D=data(sig)
    # Formal equality can be settled by cross multiplication.
    identical=mul(g,star(D))==mul(star(f),D)
    A=series(g,D,N)
    B=series(f,D,N)
    left=fp.Preceding(v,w).rows(); right=fp.Preceding(fp.flip(w),fp.flip(v)).rows()
    h=[]
    high=Fraction(0)
    arg=None
    mixed=0
    for n,(a,b0) in enumerate(zip(A,B)):
        b=b0[::-1]
        if n<=recheck_through:
            assert next(left)==a and next(right)==b,(v,w,n)
        if identical:assert a==b
        else:
            assert a[0]==b[0]==a[-1]==b[-1]==1,(pair,n)
            h=[u-v0+s+t for u,v0,s,t in zip(a,b,[0]+h,h+[0])]
            assert h[0]==h[-1]==0
            if n<2:continue
            if min(a[1:n]+b[1:n])<2:
                mixed=max(n,mixed);continue
            for k in range(1,n):
                den=n*(b[k] if h[k]>0 else a[k])
                if abs(h[k])*high.denominator>den*high.numerator:
                    high=Fraction(abs(h[k]),den)
                    arg=(v,w,n,k)
    return identical,high,arg,mixed
def main():
    N=64
    totals=[0]*6
    short=direct=exceptional=0
    highest=Fraction(0);worst=None;last=0
    print(' l   eligible   signatures   equal types   other pairs   other signatures')
    for n in range(1,13):
        row=[n,0,0,0,0,0]
        for sig,(ct,pair) in signatures(n).items():
            good=odd(sig)
            assert fp.criteria(*pair)==(good,True)
            if not good:continue
            row[1]+=ct;row[2]+=1
            f,g,D=data(sig)
            same=mul(g,star(D))==mul(star(f),D)
            l,c,U,S,V,T=sig
            R=max((l-j for group in (U,S,V,T) for j,k in group if j),default=0)
            if n>3*R+1:
                short+=ct
                # The two alternatives in the lemma on individual records.
                reflected=U==tuple((j,j-k)for j,k in V) and S==tuple((j,j-k)for j,k in T)
                q=plus({r:1 for r in U},{r:1 for r in T})
                exceptional_test=(f==g and q==star(q))
                assert same==(reflected or exceptional_test)
                direct+=ct*reflected
                exceptional+=ct*(same and not reflected)
            ident,high,arg,small=audit(sig,pair,12 if same else N)
            if ident:row[3]+=ct
            else:row[4]+=ct;row[5]+=1
            if high>highest:highest=high;worst=arg
            last=max(last,small)
        print('%2d%11d%13d%14d%14d%19d'%tuple(row),flush=True)
        totals=[a+b for a,b in zip(totals,row)]
    assert totals[1:]==[775854,7662,249718,526136,5252]
    print("Eligible short-overlap pairs, reflected, other individual:",short,direct,exceptional)
    assert totals[3]+totals[4]==totals[1]
    assert last<=3 and 2*highest<1
    print("Totals:",*totals[1:])
    print("Minimal mixed count below 2, last observed degree (0 for none):",last)
    print("Largest directed ratio on rows with all mixed counts at least two:",highest,"at",worst)
    print("All eligible overlap signatures checked against automata through preceding length 10.")
    print("Nonidentical series checked through preceding length",N)
    print("These measurements give no bound for greater lengths.")
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O.')
    main()
