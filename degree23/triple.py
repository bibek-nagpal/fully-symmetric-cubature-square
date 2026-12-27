from odd import *
from sympy import cancel
u,v,w=symbols('u v w')
def red(f,t=x):
    return Poly(f,t,domain=QQ[u,v,w,y] if t==x else QQ[u,v,w,x]).rem(Poly(t**3+u*t*t+v*t+w,t,domain=QQ[u,v,w,y] if t==x else QQ[u,v,w,x])).as_expr()
def block(m,aa,bb):
    R,K,D=blk(5,aa,bb)
    r=R(m,x).applyfunc(red)
    M=Matrix(3,3,lambda i,j:r[i].coeff(x,j))
    k=red(red(K(m,m)),y)
    H=Matrix(3,3,lambda i,j:k.coeff(x,i).coeff(y,j))
    c=M.adjugate()
    V=Matrix([[v,u,1],[u,1,0],[1,0,0]])
    return M.det(),V*c,H*c
def sys23(m):
    f,N,P=block(m,0,0)
    g,A,B=block(m,1-m,m)
    eq=[f,g]
    col=Matrix([[1,x,x*x]])
    for i in range(3):
        for j in range(3):
            q=red((col*P[:,i])[0]*(col*A[:,j])[0]-x*x*(col*B[:,j])[0]*(col*N[:,i])[0])
            eq.extend([q.coeff(x,l) for l in range(3)])
    return [Poly(z,u,v,w,domain=QQ).clear_denoms(convert=True)[1].primitive()[1] for z in eq]

