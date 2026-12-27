from center import *
def build(m):
    f,N,P=block(m,0,0)
    g,A,B=block(m,1-m,m)
    k=red(K(m,m).subs(y,0))
    h=Matrix([k.coeff(x,i) for i in range(3)])
    n=N*O
    p=P*O-f*h
    col=Matrix([[1,x,x*x]])
    eq=[g]
    for j in range(3):
        q=red((col*p)[0]*(col*A[:,j])[0]-x*x*(col*B[:,j])[0]*(col*n)[0])
        eq.extend([q.coeff(x,l) for l in range(3)])
    return [Poly(z,u,v,w,domain=QQ).clear_denoms(convert=True)[1].primitive()[1] for z in eq]

