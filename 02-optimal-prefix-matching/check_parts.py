"""Exact checks for finite partitions in Penney word races.

Only the Python 3.9+ standard library is required. No file access or web
access is used. Each part is specified by counts of records of each type.
One can enumerate them lexicographically within each type.

First, verify the two interval inequalities on all required lengths.
Next, count the exceptional short cases and the length-eight example.
Finally, construct actual pairs of balanced finite supersets extending a
prescribed initial segment, checking the full polynomial identity, and
test a family outside the terminal-replacement class. Check the
rare-letter generating functions against an independent digit automaton.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb
from collections import defaultdict

def h(L):
    return {5:F(1,10),6:F(1,25)}.get(L,F(6,11*(L-2)**2))

def cheb(d,x):
    s,t=F(1),x
    for i in range(d):
        s,t=t,2*x*t-s
    return s

def bisection(good,a=F(0),b=F(1,2),depth=0):
    if good(a,b):
        return 1, depth
    if depth>20: raise ValueError(a,b)
    c=(a+b)/2
    i,d1=bisection(good,a,c,depth+1)
    j,d2=bisection(good,c,b,depth+1)
    return i+j,max(d1,d2)

def row(L):
    r=h(L)
    w=1-r
    assert (L-4)**2*2*r < F(2)
    assert w**(L-1)>F(1,2)
    def mass(a,b):
        return b**2*(1-a)**(L-2)+b**(L-2)*(1-a)**2 < r*w**(L-1)
    t,dm=bisection(mass)
    @lru_cache(None)
    def cb(a,b):
        u=(1-a)/w
        return b*(1-a)/w**2 * ((1-u**(L-2))/(1-u) if u!=1 else L-2)
    D=0
    for d in range(L%2,L-3,2):
        T=cheb(d,w)
        assert T>0
        def good(a,b):
            v=(b/(1-b))**d
            return cb(a,b) < max(T,(1-v)/(1+v))
        n,z=bisection(good)
        D=max(D,z)
        t+=n
    return t,dm,D

def intervals():
    print("Lengths   total accepted intervals   max depth (mass, angle)")
    for a,b,mx,my in [(5,8,7,4),(9,15,7,4),(16,23,8,5),(24,31,9,6)]:
        counts,mass,angle=zip(*(row(l) for l in range(a,b+1)))
        assert (max(mass),max(angle)) == (mx,my)
        print(f" {a:2}..{b:2}  {sum(counts):18d}               {mx}, {my}")

def comp(s):
    return s.translate(str.maketrans("01","10"))

def legal(u,x,y):
    z=(u+x)[:-1]
    return x not in z and y not in z

def overlap(x,y):
    return [i for i in range(1,len(x)) if x[-i:]==y[:i]]

def small():
    W=[x for x in map(''.join,product("01",repeat=4)) if x.count("1")==2]
    def value(x,y):
        return sum(2**k for k in overlap(x,y))
    pairs=[]
    for x,y in product(W,repeat=2):
        if x>=y or comp(x)==y: continue
        if value(x,x)-value(x,y)==value(y,y)-value(y,x):
            assert all(legal(u,x,y)==legal(u,y,x) for i in range(4)
                       for u in map(''.join,product('01',repeat=i)))
            pairs.append((x,y))
    assert pairs==[("0101","0110"),("1001","1010")]
    print("Balanced fair pairs of length four, up to order, excluding complements:",pairs)

def counts(x,y,N):
    """Independent dictionary recurrence for preceding histories up to N."""
    prefixes={v[:j] for v in (x,y) for j in range(len(x))}
    children={}
    for state in prefixes:
        for bit in "01":
            word=state+bit
            if word not in (x,y):
                children[state,bit]=max((s for s in prefixes if word.endswith(s)),key=len)
    final={s for s in prefixes if legal(s,x,y)}
    live={("",0):1}
    rows=[]
    for n in range(N+1):
        out=[0]*(n+1)
        new=defaultdict(int)
        for (state,k),w in live.items():
            if state in final:
                out[k]+=w
            for c in "01":
                if (state,c) in children:
                    new[children[state,c],k+int(c)]+=w
        rows.append(out)
        live=new
        if n<=8:
            ref=[0]*(n+1)
            for u in map("".join,product("01",repeat=n)):
                if legal(u,x,y): ref[u.count("1")]+=1
            assert out==ref
    return rows

def advance(v):
    """Multiply the coefficient vector by 1+t."""
    return [a+b for a,b in zip(v+[0],[0]+v)]

def signed(A,B):
    H=[]
    for a,b in zip(A,B):
        prev=advance(H[-1]) if H else [0]
        H.append([x+y-z for x,y,z in zip(prev,a,b)])
    return H

def check_selection(A,B,H,N):
    """Choose a fast admissible ramp separately for this finite example.

    The proof uses a slower ramp. Here every candidate step is checked
    directly and exactly. Each certificate is the union through N and
    the indicated number of new records above N. Verify again by direct
    homogeneous binomial expansion, without the carry recurrence.
    """
    prev=H[N]
    signed_rows=[[x-y for x,y in zip(a,b)] for a,b in zip(A[:N+1],B[:N+1])]
    totals=[sum(map(sum,A[:N+1])),sum(map(sum,B[:N+1]))]
    scale=10**6
    i=0
    M=N
    for n in range(N+1,len(A)):
        fwd=advance(prev)
        def choice(u):
            y=[(2*(scale-u)*z+scale)//(2*scale) for z in H[n]]
            z=[a-b for a,b in zip(y,fwd)]
            if all(-b<=w<=a for a,b,w in zip(A[n],B[n],z)):
                return y,z
            return None
        assert choice(i) is not None
        lo,hi=i,scale+1
        while lo+1<hi:
            j=(lo+hi)//2
            if choice(j) is None: hi=j
            else: lo=j
        i=lo
        prev,used=choice(i)
        signed_rows.append(used)
        totals[0]+=sum(max(w,0) for w in used)
        totals[1]+=sum(max(-w,0) for w in used)
        if i==scale or not any(prev):
            M=n
            break
    assert M>N and not any(prev)
    identity=[0]*(M+1)
    for n,w in enumerate(signed_rows):
        expansion=[comb(M-n,j) for j in range(M-n+1)]
        for k,c in enumerate(w):
            if c:
                for j,b in enumerate(expansion):
                    identity[k+j]+=c*b
    assert not any(identity)
    return M,totals

def examples():
    x,y="10001","01011"
    assert legal("100",x,y) and not legal("100",y,x)
    A=counts(x,y,230)
    B=counts(comp(y),comp(x),230)
    H=signed(A,B)
    assert A[3][2]==3 and B[3][2]==2
    assert H[3]==[0,0,1,0]
    assert legal("011",x,y) and all(legal(u,comp(y),comp(x)) for u in ("0101","0111"))
    print("Example 10001 versus 01011. Balanced supersets use actual records.")
    print("initial depth, final depth, records on A, records on B (depths include target)")
    for N in (3,10,20,40,80,120):
        M,sizes=check_selection(A,B,H,N)
        print(N+len(x),M+len(x),*sizes)
    for m in range(2,101):
        x="10"+"1"*(m-2)+"0"*m+"1"
        y="01"+"0"*(m-1)+"1"*m
        assert [overlap(a,b) for a in (x,y) for b in (x,y)]==[[1],[2],[1],[]]
        assert x.count("1")==y.count("0")==m
        u=x[:-2]
        assert legal(u,x,y) and not legal(u,y,x)
    print("99 members of the displayed overlap family passed.")

def digit_lists(d, N):
    """Count digits by the length of the final run of zeros.

    This construction is independent of the binary prefix automata.
    A list of j digits of sum <= i contributes to b(i,j).
    """
    table=[[0]*(n+1) for n in range(N+1)]
    live={(0,0):1}
    for j in range(N+1):
        byweight=[0]*(N+1-j)
        new=defaultdict(int)
        for (tail,k),cnt in live.items():
            byweight[k]+=cnt
            for a in range(min(d+1,N-j-k)):
                if a==1 and tail==d-1:
                    continue
                t=min(d-1,tail+1) if a==0 else 0
                new[t,k+a]+=cnt
        total=0
        for i,v in enumerate(byweight):
            total+=v
            table[i+j][i]=total
        live=new
    return table

def axes():
    N=50
    checked=0
    for d in range(1,13):
        x='1'+'0'*(d+1)
        digits=digit_lists(d,N)
        for m in sorted({1,d}):
            y='1'*m+'0'+'1'*(d+1-m)
            A=counts(x,y,N)
            B=counts(comp(y),comp(x),N)
            assert A==counts(y,x,N)
            assert B==digits==[r[::-1] for r in A]
            if d==1: assert all(v==1 for r in B for v in r)
            if d>=2: assert all(v>=2 for r in B for v in r[1:-1])
            H=signed(A,B)
            @lru_cache(None)
            def P(i,j):
                if min(i,j)<0: return 0
                return sum(A[u+v][u]*B[i+j-u-v][i-u]
                           for u in range(i+1) for v in range(j+1))
            for n in range(N+1):
                for i in range(n+1):
                    j=n-i
                    assert H[n][i]==P(i-1,j-d)-P(i-d,j-1)
            checked+=1
    print(f"Digit lists and signed convolutions agree in {checked} cases through preceding length {N}.")

    total=fair=0
    for L in range(3,17):
        for i,j in product(range(L),repeat=2):
            x='0'*i+'1'+'0'*(L-1-i)
            y='1'*j+'0'+'1'*(L-1-j)
            def score(u,v):
                return sum(1<<a for a in overlap(u,u))-sum(1<<a for a in overlap(u,v))
            total+=1
            if score(x,y)!=score(y,x):continue
            fair+=1
            if i==j:continue
            if 0<i<L-1 and 0<j<L-1:
                assert not overlap(x,y) and not overlap(y,x)
                assert overlap(x,x)==overlap(y,y)
            else:
                assert (i==0 and j in (1,L-2)) or (j==0 and i in (1,L-2))
    print(f"Rare-letter cases at lengths 3 through 16: {fair} fair pairs out of {total} in the chosen orientation.")

if __name__=="__main__":
    if not __debug__: raise SystemExit("Run without -O.")
    intervals()
    small()
    examples()
    axes()
