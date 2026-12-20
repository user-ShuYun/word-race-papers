"""Cross-check the shortcut against the general test on tables and polynomial data."""
from fractions import Fraction as Q
from itertools import product as tuples
from types import SimpleNamespace
from classify import Model, product, divide
from matcher import (OUT0, OUT1, compile_machine, first_change, unequal_time,
                     block_pair, ten_states, tangent_pair)
from nonfair import exponent
from odds import family
from spectrum import restriction
from verify import literal_counts


def small_pair():
    """A small instance at p=2/3 with repeat lengths 4 and 8."""
    selectors = {}
    pool = (''.join(w) for w in tuples('01',repeat=8) if w.count('1')==4)
    for index,coeffs in enumerate([(0,1),(0,-2,4,-4,-4,8,-3)]):
        for j,c in enumerate(coeffs):
            for _ in range(abs(c)):
                selectors[next(pool)] = index,j,int(c < 0)
    loops = [{'0000','1110'},{'00000000'}]
    loops[1].update([''.join(w) for w in tuples('01',repeat=8)
                     if w.count('1')==3][:10])

    def build(side):
        def step(state,bit):
            branch,j,prefix = state
            if branch is None:
                prefix += str(bit)
                if len(prefix)<8:
                    return None,0,prefix
                if prefix not in selectors:
                    return OUT0
                i,j,sign = selectors[prefix]
                return (i,j,'') if sign==side else OUT0
            if j:
                return (branch,j-1,'') if bit else OUT0
            prefix += str(bit)
            if prefix in loops[branch]:
                return branch,0,''
            if len(prefix) == 8:
                return OUT1 if prefix=='11111111' else OUT0
            return branch,0,prefix
        return compile_machine((None,0,''),step)
    return build(0),build(1)


def compressed(a,index):
    """The exact section-8 determinants, without materializing block trees.

    Each machine can share the two repeat subgraphs over all selectors,
    with unsuccessful branches returning zero immediately. Here all four
    sign/branch combinations occur. The acyclic prefix and suffix trees
    contribute only determinants 1. Strip the common nonzero monomial from R.
    """
    n,step,b,w,rows = family(a)
    den,polys = [],[]
    for row in [rows[0],rows[index]]:
        d = {(0,0):1}
        d.update({(step*i,n-step*i):-c for i,c in enumerate(row) if c})
        co,r = divide(restriction(d),w)
        assert not r and min(co)<0<max(co)
        polys.append({(j,0):int(c) for j,c in enumerate(co) if c})
        den.append(d)
    num = product(polys[0],den[1])
    for k,v in product(polys[1],den[0]).items():
        num[k] = num.get(k,0)-v
    # Divide by 1-x-y using the same recurrence as a formal power series.
    quotient = {}
    for d in range(2*n+1):
        for i in range(d+1):
            j = d-i
            c = num.get((i,j),0)+quotient.get((i-1,j),0)+quotient.get((i,j-1),0)
            if c:
                assert d<2*n
                quotient[i,j] = c
    common = product(*den)
    dag = ([{(0,0):1}]+den, [{1,2},set(),set()])
    return SimpleNamespace(parts=[dag,dag],den=product(common,common),
                           R=product(quotient,common))


def check():
    if not __debug__:
        raise RuntimeError('do not disable assertions')
    tests = [Q(j,k) for k in range(3,10) for j in range(1,k)
             if Q(j,k).denominator==k]
    checks = 0
    for make in (unequal_time,first_change,ten_states,block_pair,tangent_pair,small_pair):
        pair = make()
        if make==small_pair:
            literal_counts(pair,36)
        for swapped in (False,True):
            tables = tuple(tuple(row[::-1] for row in m) for m in pair) if swapped else pair
            model = Model(tables)
            for p in tests:
                result = exponent(model,p)
                assert result==model.classify(p)[1]
                checks += 1
            if make in (small_pair,tangent_pair):
                p = Q(2,3) if make==small_pair else Q(3,4)
                assert exponent(model,1-p if swapped else p)==1
        print(f'{make.__name__:14} sizes {tuple(map(len,pair))}, both orientations passed')
    print(f'{checks} comparisons from transition tables at {len(tests)} distinct biases')
    for a in (2,3):
        for index,expected in [(1,1),(2,Q(1,2))]:
            model = compressed(a,index)
            p = Q(a,a+1)
            assert exponent(model,p)==expected
            assert Model.classify(model,p)==(1,expected)
            print(f'Polynomial data at p={p} passed for beta={expected}')
    acyclic = Model((((OUT0,OUT1),),)*2)
    assert exponent(acyclic,Q(2,3)) is None
    print('All nonfair shortcut checks passed.')


if __name__=='__main__':
    check()
