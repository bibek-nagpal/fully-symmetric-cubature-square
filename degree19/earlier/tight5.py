from extend import *
from sympy import resultant,gcd,rem,cancel
x,y,u,v=symbols('x y u v')
def kernel(t):
    V=mon(t)
    def elt(i,j):
        d,a=i;e,b=j
        return sum(weighted(d+e,a+b+h) for h in range(1+(d%2)*(e%2)))
    M=Matrix([[elt(i,j) for j in V] for i in V]).inv()
    def P(m,z):return Matrix([z**d if j==m*(d//2) and not(d<2 and j) else 0 for d,j in V])
    def K(m,n):return expand((P(m,x).T*M*P(n,y))[0])
    return K
def tight(t):
    K=kernel(t)
    for m,n in [(0,0),(0,1),(1,1)]:
        a=K(m,m).subs(y,0)
        b=K(n,n).subs(x,0)
        assert Poly(gcd(a,resultant(b,K(m,n),y)),x).degree()==0
    print(t,'center + two specials excluded')
    for m in (0,1):
        q=x*x-u*x+v
        def reduce(z):return Poly(z,x,domain=QQ[u,v,y]).rem(Poly(q,x,domain=QQ[u,v,y])).as_expr()
        f=reduce(K(m,m).subs(y,u-x))
        assert not f.has(x)
        for n in range(m,2):
            z=reduce(K(m,n))
            a=z.coeff(x,0); b=z.coeff(x,1)
            # any other pair needs 2 distinct common roots
            C=Matrix(t,t,lambda i,j:0)
            for i in range(t+1):
                for j in range(i):
                    c=a.coeff(y,i)*b.coeff(y,j)-a.coeff(y,j)*b.coeff(y,i)
                    for k in range(i-j): C[i-1-k,j+k]+=c
            from itertools import combinations
            eq=[f]
            # For 1+3 we need one more same-type point and one opposite, handled separately.
            for i,j in [(0,0),(0,1),(1,1),(1,2)]:
                eq.append(C.minor_submatrix(i,j).det(method='domain-ge'))
            G=groebner(eq,u,v,domain=QQ,order='grevlex')
            assert len(G)==1 and G.polys[0].is_one
            print(m,n,'excluded')
if __name__=='__main__':tight(5)

