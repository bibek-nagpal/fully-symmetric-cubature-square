from sympy import Matrix, Rational, symbols, expand, factor, Poly, groebner, QQ
from functools import lru_cache
from math import comb
@lru_cache(None)
def L(n,j):
    return sum(Rational(4**j*comb(n-2*j,l),(2*l+2*j+1)*(2*(n-2*j-l)+2*j+1)) for l in range(n-2*j+1))
# monomial s^(d-2floor(d/2)) A^(floor(d/2)-i) B^i
@lru_cache(None)
def weighted(d,i):
    a=d//2-i
    return sum((-1)**l*comb(a,l)*L(d,i+l) for l in range(a+1))
def mon(t):
    return [(d,i) for d in range(t+1) for i in range(d//2+1)]
def mats(t):
    X=symbols('x:'+str(t+1));Y=symbols('y:'+str(t+2))
    blocks={}
    for a,b in [(0,0),(1,0),(0,1),(1,1)]:
        k=t-a-b
        v=mon(k)
        u=[(k+1,i) for i in range((k+1)//2+1)]
        def z(f,g):
            d,i=f;e,j=g
            n=d+e+2*(a+b)
            row=X if n==2*t+1 else Y if n==2*t+2 else None
            return sum(row[i+j+b+h] if row else weighted(n,i+j+b+h) for h in range(1+(d%2)*(e%2)))
        def mat(l,r):return Matrix([[z(i,j) for j in r] for i in l])
        H=mat(u,v)
        blocks[str(a)+str(b)]=(mat(u,u)-H*mat(v,v).inv()*H.T).applyfunc(expand)
    return X,Y,blocks
if __name__=='__main__':
    X,Y,R=mats(4)
    for name,B in R.items():print(name,B.shape, B[0,0])
