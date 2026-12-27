from four import four,full
from empty import empty
from two import two
from tests import tests
from witness import witness
from moments import s,p
from itertools import product
from sympy import binomial, Rational, gcd_list
from moments import L, V

def verify():
    assert any(full.subs({s:0,p:0}))
    for j in range(4):
        for i in range(8-2*j):
            assert L(s**i*p**j)==sum(binomial(i,k)*Rational(4**j,(2*k+2*j+1)*(2*i-2*k+2*j+1)) for k in range(i+1))
    for m in (0,1):
        assert gcd_list(list(full.subs(p,m*s*s)))==1
    # Exhaust all node counts under 48 after the elementary rank bounds.
    cases=[]
    for c,a,b,g in product(range(2),range(12),range(12),range(6)):
        if c+4*(a+b+2*g)>=48 or c+a+b+g<6 or g<2 or min(a,b)+g<4:continue
        if min(a,b)+g==4 and min(a,b)>0:continue
        assert (g,min(a,b),max(a,b)) in {
            (2,3,3),(2,3,4),(3,2,2),(3,2,3),(4,0,1),(4,0,2),(4,0,3),
            (4,1,1),(4,1,2),(5,0,0),(5,0,1)}
        cases.append(f'{c}{a}{b}{g}')
    print('After ranks and four-point gcd:',*cases)
    for m in (0,1):
        four(m)
        empty(m)
        tests(m)
    two()
    witness()
    print('All degree-15 checks passed.')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    verify()

