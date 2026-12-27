from center import *
from sympy import symmetrize, factor, resultant
def pair(m):
    X,Y=R(m,x),R(m,y)
    k=K(m,m)
    a,b=k.subs(y,0),k.subs(x,0)
    eq=[*list(X.cross(Y)),*list(X*b-Y*a)]
    G=groebner([Poly(f,x,y).exquo(Poly(x-y,x,y)).as_expr() for f in eq],x,y,domain=QQ,order='grevlex')
    assert len(G)==1 and G.polys[0].is_one
    assert gcd_list(list(O.cross(X)))==x
    def sym(expr):
        f,r,sym=symmetrize(expr,x,y,formal=True)
        assert r==0
        return f.subs({sym[0][0]:u,sym[1][0]:v})
    E=O.row_join(X).row_join(Y)
    def div(z,q):return Poly(z,x,y).exquo(Poly(q,x,y)).as_expr()
    det=sym(div(E.det(),x*y*(x-y)))
    delta=D[0,2]-D[1,1]
    def Q(z):return z[1]**2-z[0]*z[2]
    P=2*X[1]*Y[1]-X[0]*Y[2]-X[2]*Y[0]
    equations=[det]
    for i in range(3):
        c,l,r=E.adjugate()[:,i]
        L=a*c+k*r
        N=b*c+k*l
        z=delta*(L*N-k*k*l*r)-L*r*Q(Y)-N*l*Q(X)-k*l*r*P
        equations.append(sym(div(z,(x-y)**2)))
    G=groebner(equations,u,v,domain=QQ,order='grevlex').fglm('lex')
    from sympy import invert, symbols
    z=symbols('z')
    assert G.polys[-1].as_expr().subs(v,0)==0
    F=Poly(cancel(G.polys[-1].as_expr()/v),v,domain=QQ)
    assert F.degree()==21 and F.is_sqf
    W=Poly(G.polys[-2].as_expr(),u)
    assert W.degree()==1
    U=(-Poly(W.nth(0),v,domain=QQ)*invert(Poly(W.nth(1),v,domain=QQ),F))%F
    def ev(expr):
        out=Poly(0,v,domain=QQ)
        for t in Poly(expr,u).all_coeffs():
            out=(out*U+Poly(t,v,domain=QQ))%F
        return out
    def ratio(i):
        c,l,r=E.adjugate()[:,i]
        return ev(sym(div(c,x-y))),ev(sym(div(a*l+b*r,x-y)))
    pairs=[ratio(i) for i in range(3)]
    exc=F
    for C,L in pairs:exc=exc.gcd(C)
    F=F.exquo(exc)
    print('F',F.degree(),F.is_sqf,flush=True)
    for i in range(8):
        c=sum(i**j*val[0] for j,val in enumerate(pairs))
        l=sum(i**j*val[1] for j,val in enumerate(pairs))
        if c.gcd(F).degree()==0:break
    H=(l*invert(c,F))%F
    coeff=Matrix.hstack(*[Matrix([t.nth(k) for k in range(F.degree())]) for t in [Poly(v**i,v,domain=QQ)*H%F for i in range(F.degree())]])
    out=coeff.charpoly(z).as_poly()
    print('squarefree',out.is_sqf,flush=True)
    return out
if __name__=='__main__':
    f,g=pair(0),pair(1)
    assert f.is_sqf and g.is_sqf and f.gcd(g).degree()==0
    print('1361, 3161 and 2261 excluded')

