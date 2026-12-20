"""Exact boundary constants for word-race symmetries. Python 3.9+, standard library.

Subscripts in the output follow the supplement. R records the boundary
agreement event, D and E record the two possible count constraints, E0
requires the second shift to be zero, and J is the reflected overlap test.
The columns F and F_without_J refer to events defining leading constants.
X denotes the exceptional layer for single records. Run without -O.

Four independent fair bit strings of length r determine the proper-overlap
tables through length r. For each prefix pair the two ending strings have the
same law. A trie groups endings according to their longest matching prefix.
"""
from collections import Counter
from itertools import product
from fractions import Fraction
from functools import lru_cache
from math import isqrt,comb

NAMES=['R','D','E','E0','J','J_outside_R','J_inside_R','E0_without_J','F','F_without_J',
       'DE_even','DE_odd','D_not_E0_even','D_not_E0_odd']

def tables(r):
    # Each node is an integer with a sentinel leading one.
    bits=r+3
    z=1<<bits
    one=[0]*(2<<r)
    a=[(0,0,0,0)]*(2<<r)
    for node in range(2,2<<r):
        k=node.bit_length()-1
        one[node]=one[node>>1]+(node&1)
        j=one[node];b=k*(k+1)//2
        a[node]=((1+z)**k*z**(r-j),(1+z)**k*z**(r-k+j),1<<(b+j),1<<(b+k-j))
    return a

def law(x,y,r,tab):
    # A node represents a distinct finite prefix of x or y.
    labels={1:0}
    for j in range(r-1,-1,-1):
        a,b=x>>j,y>>j
        labels[a]=1+(a==b)*2
        if b!=a:labels[b]=2
    counts={v:1<<(r+1-v.bit_length()) for v in labels}
    rows={1:(0,0,0,0,0,0)}
    for v,c in labels.items():
        if v==1:continue
        j=v.bit_length()-2
        while True:
            u=(1<<j)|(v&((1<<j)-1))
            if u in labels:break
            j-=1
        counts[u]-=counts[v]
        z,m,A,B,C,D=rows[u]
        f,g,a,b=tab[v]
        if c==1:rows[v]=(z+f,m+g,A+a,B,C+b,D)
        if c==2:rows[v]=(z-f,m-g,A,B+a,C,D+b)
        if c==3:rows[v]=(z,m,A+a,B+a,C+b,D+b)
    return [(*rows[v],w) for v,w in counts.items() if w]

def direct(x,y,r,tab):
    rows=Counter()
    for v in range(1<<r):
        z=m=A=B=C=D=0
        for k in range(1,r+1):
            node=(1<<k)|(v&((1<<k)-1))
            f,g,a,b=tab[node]
            if node==x>>(r-k):
                z+=f;m+=g;A+=a;C+=b
            if node==y>>(r-k):
                z-=f;m-=g;B+=a;D+=b
        rows[(z,m,A,B,C,D)]+=1
    return [(*row,w)for row,w in rows.items()]

def at(z,bits):
    if not z:return None,None
    i=((z&-z).bit_length()-1)//bits
    return z>>(i*bits),i

def compute(rows,r):
    # Encode bounded Laurent coefficients in base 2^(r+3).
    # F of an ending string is its first code, F(t^-1) its second.
    simple=Counter();norm=Counter();mix=Counter();bivar=Counter()
    ready=[]
    for z,m,A,B,C,D,w in rows:
        j,a=at(z,r+3);h,b=at(m,r+3)
        simple[z]+=w
        bivar[(A,B)]+=w
        if z:
            norm[j]+=w
            mix[(j,a%2)]+=w
        ready.append((z,m,C,D,j,h,a,b,w))
    R=simple[0]**2
    Y=Z=Z0=I=Ir=D0=D1=U0=U1=0
    for z,m,c,d,j,h,a,b,w in ready:
        ja=w*bivar[d,c]
        I+=ja
        if not z:
            Ir+=ja
            continue
        dz=w*norm[-j]
        ez=w*norm[-h]
        ez0=w*simple[-m]
        Y+=dz;Z+=ez;Z0+=ez0
        d0=w*mix[-j,a%2]
        d1=dz-d0
        if j==h:
            if (a+b)%2:
                D1+=dz;d1-=ez0
            else:
                D0+=dz;d0-=ez0
        U0+=d0;U1+=d1
    return (R,Y,Z,Z0,I,I-Ir,Ir,Z0-(I-Ir),R+Z0,R+Z0-I,D0,D1,U0,U1)

def slow(rows,r):
    total=Counter()
    for u,v in product(rows,repeat=2):
        z,m,A,B,C,D,w=u
        x,y,H,K,P,Q,l=v
        j,a=at(z,r+3);g,b=at(x,r+3);h,c=at(y,r+3)
        R=z==x==0
        Y=bool(z and x and j==-g)
        Z=bool(z and y and j==-h)
        Z0=bool(z and z==-y)
        I=(A==Q and B==P)
        assert not I or R or Z0
        DE=Y and Z
        U=Y and not Z0
        tests=[R,Y,Z,Z0,I,I and not R,I and R,Z0 and not I,R or Z0,(R or Z0) and not I,
               DE and (b+c)%2==0, DE and (b+c)%2!=0,
               U and (a+b)%2==0,U and (a+b)%2!=0]
        for j,t in enumerate(tests):
            if t:total[j]+=w*l
    return tuple(total[i] for i in range(len(NAMES)))


@lru_cache(maxsize=None)
def monomial_list(mask):
    # A set of monomials x^(-a) y^(a-k), encoded by the bits at k(k+1)/2+a.
    out=[]
    while mask:
        b=mask&-mask
        j=b.bit_length()-1
        k=(isqrt(1+8*j)-1)//2
        a=j-(k*(k+1)//2)
        out.append((k,a))
        mask-=b
    return tuple(out)
def exc(rows):
    # Test the two shift equations using multiplicities of monomials, with independent x,y.
    # The first-degree necessary identity is lambda(V* - U) = T-S*.
    # If V* - U is nonzero, the shift is fixed by the first monomials
    # after cancelling common terms on each side of the two differences.
    ans=[0,0]
    for _,_,u,s,us,ss,a in rows:
        for _,_,t,v,ts,vs,b in rows:
            if u==vs or ss==t:continue
            M=monomial_list(u^vs)
            K=monomial_list(ss^t)
            if len(M)!=len(K) or M[0][0]!=K[0][0]:continue
            shift=M[0][1]-K[0][1]
            def join(first,second):
                return sorted([(k,j-shift) for k,j in monomial_list(first)]+list(monomial_list(second)))
            h=join(u,t)
            if h==join(s,v) and h==join(ts,us):
                ans[shift%2]+=a*b
    return ans

# Independent small-depth audit. Rebuild all suffix comparisons without a trie
# or integer evaluation of Laurent polynomials. The reflected exponent is -j.
def independent(a,b,r):
    def symbol(n):return format(n,'0%db'%r)
    alpha,beta=symbol(a),symbol(b)
    def record(w):
        w=symbol(w)
        def profile(s):
            return {(k,s[:k].count("1")) for k in range(1,r+1) if w.endswith(s[:k])}
        U,S=profile(alpha),profile(beta)
        z=Counter()
        for sign,poly in [(1,U),(-1,S)]:
            for k,j in poly:
                for p in range(k+1):z[p-j]+=sign*comb(k,p)
        return U,S,{i:c for i,c in z.items() if c}
    options=[record(s) for s in range(1<<r)]
    value=[0]*(len(NAMES)+2)
    def dual(w):return {(k,k-j) for k,j in w}
    for (u,s,L),(t,v,Y) in product(options,repeat=2):
        M={i:-c for i,c in Y.items()}
        def translate(P,Q):
            if not P or not Q:return None
            shift=min(Q)-min(P)
            return shift if {key+shift:val for key,val in P.items()}==Q else None
        d=translate(L,M)
        e=translate(L,{-i:c for i,c in M.items()})
        R=not L and not M
        J=u==dual(v) and s==dual(t)
        D=d is not None
        E=e is not None
        E0=e==0
        hits=[R,D,E,E0,J,J and not R,J and R,E0 and not J,R or E0,(R or E0) and not J,
              D and E and (d+e)%2==0,D and E and (d+e)%2==1,
              D and not E0 and d%2==0,D and not E0 and d%2==1]
        for i,yes in enumerate(hits):
            if yes:value[i]+=1
        if not J:
            for q in range(-r,r+1):
                def pair(P,Q):
                    return sorted([(k,j-q)for k,j in P]+list(Q))
                if pair(u,t)==pair(s,v)==pair(dual(t),dual(u)):
                    value[-2+q%2]+=1
    return value

def run(r):
    tab=tables(r)
    start=1<<r
    res=[0]*len(NAMES)
    other=[0,0]
    for u in range(start,start+start//2):
        # Simultaneously complementing the four blocks preserves all events,
        # negating every prescribed shift and leaving parity unchanged.
        for v in range(start,2*start):
            rows=law(u,v,r,tab)
            stats=compute(rows,r)
            if r<=8:
                xx=exc(rows)
                other[0]+=2*xx[0];other[1]+=2*xx[1]
            if r<=5:
                assert sorted(rows)==sorted(direct(u,v,r,tab))
                assert stats==slow(rows,r)
            if r<=4:
                assert independent(u-start,v-start,r)==list(stats)+xx
            assert sum(c[-1] for c in rows)==start and min(c[-1] for c in rows)>0
            for j,b in enumerate(stats):res[j]+=2*b
    print(r,*res,*(other if r<=8 else ()),flush=True)
    return res,other

def main():
    if not __debug__:raise SystemExit("Keep assertions enabled.")
    print("k",*NAMES,'X_even X_odd (last two columns only through k=8)')
    for r in range(1,12):
        row,x=run(r)
        if r==8:
            assert x==[27225936,183786960]
            assert x[1]-x[0]>2*(1<<26)
    info=dict(zip(NAMES,row))
    assert info['R']+info['E0']==info['F']
    assert info['F']-info['J']==info['F_without_J']
    assert info['E0']-info['J_outside_R']==info['E0_without_J']
    margin=1<<35
    for key in ['DE_','D_not_E0_']:
        assert info[key+'odd']-info[key+'even']>2*margin
    assert info['D']+info['E']>2*margin
    for A,B,lo,hi in [('F_without_J','F',736,739),('E0_without_J','E0',411,422)]:
        z,f=info[A],info[B]
        assert f>margin
        loss=Fraction(384,7*2**18)+Fraction(44,3*4**11)
        radius=loss/((1-Fraction(4,2**11))*Fraction(f,2**44))
        left,right=Fraction(z,f)-radius,Fraction(z,f)+radius
        assert Fraction(lo,1000)<left and right<Fraction(hi,1000)
        print(A,'limit between',left,'and',right)
    print('All six parity coefficients compared in pairs. Both fraction bounds passed.')

if __name__=='__main__':main()

