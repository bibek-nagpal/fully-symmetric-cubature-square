from extend import *
from sympy import gcd_list
x,y=symbols('x y')
def blk(t,a,b):
    k=t-a-b
    base=mon(k)
    top=[(k+1,i) for i in range((k+1)//2+1)]
    def entry(z,w):
        d,i=z;e,j=w
        return sum(weighted(d+e+2*a+2*b,i+j+b+l) for l in range(1+(d%2)*(e%2)))
    inv=Matrix([[entry(i,j) for j in base] for i in base]).inv()
    E=Matrix([[entry(i,j) for j in base] for i in top])
    def spec(L,m,v):return Matrix([v**d if j==m*(d//2) else 0 for d,j in L])
    def R(m,v):return (spec(top,m,v)-E*inv*spec(base,m,v)).applyfunc(expand)
    def K(m,n):return expand((spec(base,m,x).T*inv*spec(base,n,y))[0])
    return R,K,E*inv*E.T
def test(t,a,b):
    R,K,D=blk(t,a,b)
    types=[0,1] if not a+b else [b]
    for m in types:
        z=R(m,x)
        assert gcd_list(list(z))==1 and D[0,2]!=D[1,1]
        for n in types:
            if n<m:continue
            u=R(n,y)
            eq=[expand(z[i]*u[j]-z[j]*u[i]) for i in range(len(z)) for j in range(i)]
            if m==n:eq=[Poly(f,x,y).exquo(Poly(x-y,x,y)).as_expr() for f in eq]
            eq.append((D[0,2]-D[1,1])*K(m,n)+z[1]*u[1]-z[0]*u[2])
            g=groebner(eq,x,y,domain=QQ,order='grevlex')
            assert len(g)==1 and g.polys[0].is_one
            print('excluded pair',t,a,b,m,n)
if __name__=='__main__':
    for t in (4,5):
        for a,b in [(0,0),(1,0),(0,1)]:test(t,a,b)

