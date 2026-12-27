from shape import *
from sympy import factor, invert
def recover(m):
    G=groebner(shape(m),u,v,w,domain=QQ,order='grevlex').fglm('lex')
    assert len(G.polys)==3
    p,q,f=[h.as_expr() for h in G.polys]
    assert p.coeff(u)==q.coeff(v)==1 and f.free_symbols=={w}
    U,V=expand(u-p),expand(v-q)
    assert (U.free_symbols|V.free_symbols)=={w}
    F=Poly(f,w,domain=QQ)
    def ev(z):
        return sum((Poly(c*w**k,w,domain=QQ)*Poly(U,w,domain=QQ)**i*Poly(V,w,domain=QQ)**j)%F for (i,j,k),c in Poly(z,u,v,w).terms())%F
    assert F.degree()==6
    return F,Poly(U,w),Poly(V,w)
