"""Produce successive finite parts of a binary word race.

Run with no arguments for a small example, or use --help.  All operations
are on integers or fractions.  No file or network access is required.
The output for the second side uses complemented records, so that both
sides are evaluated under the same bias.  Complement again to undo this
convention.  A cutoff is an observed stopping depth, not a complexity
bound in the input length.
"""
from argparse import ArgumentParser
from fractions import Fraction
from math import comb
import json


def flip(w):
    return w.translate(str.maketrans("01", "10"))


def validate(v, w):
    if not v or set(v+w) - set("01") or len(v) != len(w) or v == w:
        raise ValueError("Use distinct nonempty binary words of equal length.")


def polynomial(v, w, reflect=False):
    """Signed shifts, directly expanded in p with q=1-p."""
    n = len(v)
    f = [0]*n
    for j in range(n):
        sign = int(v.startswith(v[j:])) - int(w.startswith(v[j:]))
        a = v[:j].count("0" if reflect else "1")
        if sign:
            for i in range(j-a+1):
                f[i+a] += sign*(-1)**i*comb(j-a, i)
    return f


def multiply(f, g):
    h = [0]*(len(f)+len(g)-1)
    for i, a in enumerate(f):
        for j, b in enumerate(g):
            h[i+j] += a*b
    return h


def criteria(v, w):
    validate(v, w)
    def norm(x, y):
        return multiply(polynomial(x, y), polynomial(x, y, True))
    return norm(v, w) == norm(w, v), v.count("1") == w.count("0")


class Preceding:
    """Count histories preceding the first occurrence of x before y."""
    def __init__(self, x, y):
        self.target = x
        states = {s[:j] for s in (x,y) for j in range(len(s))}
        self.good = {s for s in states if x not in (s+x)[:-1]
                     and y not in (s+x)[:-1]}
        self.edges = {}
        for state in states:
            self.edges[state] = []
            for letter in "01":
                h = state+letter
                if h not in (x,y):
                    nxt = max((s for s in states if h.endswith(s)), key=len)
                    self.edges[state].append((int(letter),nxt))
        self.index = None

    def rows(self):
        live = {"":[1]}
        n = 0
        while True:
            row = [0]*(n+1)
            new = {}
            for state, freq in live.items():
                if state in self.good:
                    for k, a in enumerate(freq):
                        row[k] += a
                for q, nxt in self.edges[state]:
                    z = new.setdefault(nxt,[0]*(n+2))
                    for k,a in enumerate(freq):
                        z[k+q] += a
            yield row
            n,live = n+1,new

    def record(self, n, k, rank):
        """Lexicographic record of zero-based rank in type (n,k)."""
        if self.index is None:
            self.index = [{s:[int(s in self.good)] for s in self.edges}]
        while len(self.index) <= n:
            j = len(self.index)
            table = {}
            for state, edges in self.edges.items():
                r = table[state] = [0]*(j+1)
                for q, nxt in edges:
                    for i, count in enumerate(self.index[-1][nxt]):
                        r[i+q] += count
            self.index.append(table)
        if not (0 <= k <= n and 0 <= rank < self.index[n][""][k]):
            raise IndexError("No record of this type and rank.")
        state, prefix = "", []
        for j in range(n-1,-1,-1):
            for q, nxt in self.edges[state]:
                cnt = self.index[j][nxt][k-q] if 0 <= k-q <= j else 0
                if rank < cnt:
                    prefix.append(str(q))
                    k -= q
                    state = nxt
                    break
                rank -= cnt
        assert rank == k == 0 and state in self.good
        return "".join(prefix)+self.target


def advance(row):
    return [a+b for a,b in zip(row+[0],[0]+row)]


def step(s, A, B, H):
    """Largest permitted new scale.  Return None for a restart."""
    a0,b0 = s.numerator,s.denominator
    u,v = 1,1
    for a,b,h in zip(A[1:-1], B[1:-1], H[1:-1]):
        if min(a,b) < 2:
            return None
        if h == 0:
            continue
        if h < 0:
            a,b,h = b,a,-h
        # After orienting the inequality the upper bound is active.
        top = 2*a0*h + 2*((b0-a0)*a+a0*b) - 3*b0
        bot = 2*b0*h
        if top*v < u*bot:
            u,v = top,bot
    ans = Fraction(u,v)
    assert s < ans <= 1
    return ans


def selected(a,b,z):
    assert -b <= z <= a
    return max(z,0),max(-z,0)


def verify(group):
    """Expand the selected masses as polynomials in p, independently.

    A row (n,k,l,r) means ranks [l,r) of histories with k ones and
    length n before the terminal target.  Terminal weights cancel.
    """
    top = max((n for side in group for n,k,l,r in side), default=0)
    diff = [0]*(top+1)
    factors = [[(-1)**j*comb(m,j) for j in range(m+1)] for m in range(top+1)]
    for sign,side in zip((1,-1),group):
        for n,k,l,r in side:
            assert 0 <= k <= n and 0 <= l < r
            for j,c in enumerate(factors[n-k]):
                diff[k+j] += sign*(r-l)*c
    assert not any(diff)


def difference(new, old):
    pair = [],[]
    for n, row in enumerate(new):
        for k, entry in enumerate(row):
            earlier = old[n][k] if n < len(old) else (0,0)
            for side, lo, hi in zip(pair,earlier,entry):
                assert lo <= hi
                if lo < hi:
                    side.append((n,k,lo,hi))
    verify(pair)
    return pair

def groups(first,second,through,stages,limit=0):
    """Generate finite parts in order.  Lengths include the terminal word."""
    target = len(first.target)
    if through < target or stages < 1:
        raise ValueError("Bad initial length or number of stages.")
    if not (0 <= limit) or (0 < limit < through):
        raise ValueError("The optional limit must cover the initial records.")
    all_rows, old, chosen = [],[],[]
    H, residual, s, done = [], [], Fraction(0), 0
    for n,(A,B) in enumerate(zip(first.rows(), second.rows())):
        if limit and n+target > limit:
            raise RuntimeError("User cutoff reached. Increase --limit or set it to 0.")
        H = [a-b+v for a,b,v in zip(A,B,advance(H))]
        assert H[0] == H[-1] == 0
        all_rows.append(list(zip(A,B)))
        close = not any(H)
        if n+target <= through:
            residual = H
            if n+target < through or not close:
                continue
        if not close:
            new_s = step(s,A,B,H)
            if new_s is None:
                chosen = []
                s = Fraction(0)
                residual = H
                continue
            if not chosen:
                chosen = all_rows[:-1]
            s = new_s
            top,bot = s.numerator,s.denominator
            r = [x - (2*top*x+bot)//(2*bot) for x in H]
            chosen.append([selected(a,b,x-y) for a,b,x,y
                           in zip(A,B,r,advance(residual))])
            residual = r
            if s < 1 and any(residual):
                continue
        else:
            chosen = all_rows[:]
        assert close or not any(residual)
        group = difference(chosen,old)
        if group[0]:
            yield through,n+target,group
            done += 1
            if done == stages:
                return
        if target == 1:
            return
        old,chosen = chosen,[]
        through = n+target+1
        s = Fraction(0)


def size(types):
    return sum(r-l for n,k,l,r in types)


def realize(domain, types):
    for n,k,l,r in types:
        for rank in range(l,r):
            yield domain.record(n,k,rank)


def suite():
    """Audit every positive instance through length seven.

    Recover each record by unranking in the first two stages.  Check
    admissibility, lack of repetitions and the mandatory full sublists
    by direct string tests.  Also check the type-polynomial identity.
    """
    from itertools import product
    num=odd_total=accepted=stages=records=high=0
    for n in range(1,8):
        words=list(map("".join,product("01", repeat=n)))
        for v,w in product(words,repeat=2):
            if v==w:
                continue
            num+=1
            odd,balanced=criteria(v,w)
            odd_total+=odd
            if not odd or not balanced:
                continue
            accepted+=1
            X,Y=Preceding(v,w),Preceding(flip(w),flip(v))
            seen=[set(),set()]
            count=0
            for start,end,pair in groups(X,Y,n+2,2,60):
                count+=1
                stages+=1
                high=max(high,end)
                for domain,x,y,types,pool in zip((X,Y),(v,flip(w)),(w,flip(v)),pair,seen):
                    for m,k,l,r in types:
                        ordered = []
                        for u in map(''.join,product('01',repeat=m)):
                            if u.count('1') != k:
                                continue
                            z=u+x
                            if x not in z[:-1] and y not in z[:-1]:
                                ordered.append(z)
                        assert list(realize(domain,[(m,k,l,r)])) == ordered[l:r]
                    for rec in realize(domain,types):
                        assert rec.endswith(x) and x not in rec[:-1] and y not in rec[:-1]
                        assert rec not in pool and len(rec)<=end
                        pool.add(rec)
                        records+=1
                    for k in range(start-n+1):
                        for u in map("".join,product("01", repeat=k)):
                            z=u+x
                            assert (z in pool)==(x not in z[:-1] and y not in z[:-1])
            assert count == (1 if n==1 else 2)
    print(f"Ordered pairs {num}. Odd {odd_total}. Odd and balanced {accepted}.")
    print(f"Verified {stages} parts and {records} record occurrences. Maximum closing length {high}.")
    assert (num,odd_total)==(21590,4182)


def demo():
    p = ArgumentParser(description=__doc__)
    p.add_argument("v", nargs="?", default="10001")
    p.add_argument("w", nargs="?", default="01011")
    p.add_argument("--through", type=int, help="minimum first cutoff including target")
    p.add_argument("--stages", type=int, default=1)
    p.add_argument("--limit", type=int, default=512,
                   help="optional resource limit on terminal length (0 for none)")
    p.add_argument("--json", action="store_true", help="output complete type certificates")
    p.add_argument("--list", type=int, default=0, metavar="MAX",
                   help="also print all records when the total is at most MAX")
    p.add_argument("--test",action="store_true",help="exhaustive verification through length seven")
    opts = p.parse_args()
    if opts.test:
        return suite()
    v,w = opts.v,opts.w
    odd,balanced = criteria(v,w)
    report = {"v":v,"w":w,"odd":odd,"complementary_counts":balanced,"parts":[]}
    if not opts.json:
        print(f"{v} versus {w}: odd symmetry = {odd}, complementary counts = {balanced}")
    if odd and balanced:
        A,B = Preceding(v,w),Preceding(flip(w),flip(v))
        first = opts.through if opts.through is not None else max(8,len(v))
        for i,(start,end,pair) in enumerate(groups(A,B,first,opts.stages,opts.limit),1):
            a,b = map(size,pair)
            if opts.json:
                report["parts"].append({"through":start,"end":end,
                                        "A":pair[0],"complemented_B":pair[1]})
            else:
                print(f"Part {i}, through {start}, closed by {end}. Records: {a}, {b}. Polynomial verified.")
                if a+b <= opts.list:
                    print("A:", *realize(A,pair[0]))
                    print("B (complemented):",*realize(B,pair[1]))
    elif not opts.json:
        print("No fixed finite-part matching for every bias.")
    if opts.json:
        print(json.dumps(report,indent=1))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    demo()
