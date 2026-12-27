from minors import *
from flint import fmpz_mat
d=symbols('d')
var=(u,v,w,d)
def system(m):
    q=x**4+u*x**3+v*x*x+w*x+d
    def rem(z,t=x):
        return Poly(z,t,domain=QQ[u,v,w,d,y] if t==x else QQ[u,v,w,d,x]).rem(Poly(q.subs(x,t),t,domain=QQ[u,v,w,d,y] if t==x else QQ[u,v,w,d,x])).as_expr()
    R,K,_=blk(5,1-m,m)
    def mat(R):
        r=R(m,x).applyfunc(rem)
        return Matrix(len(r),4,lambda i,j:r[i].coeff(x,j))
    M=mat(R)
    eq=[M[:,list(I)].det() for I in combinations(range(4),3)]
    k=rem(rem(K(m,m)),y)
    h=Matrix([[k.coeff(y,i) for i in range(4)]])
    t=Matrix([[x**3+u*x*x+v*x+w,x*x+u*x+v,x+u,1]])
    for I in combinations(range(3),2):
        z=rem(M[list(I),:].col_join(h).col_join(t).det(method='berkowitz'))
        eq.extend(z.coeff(x,i) for i in range(4))
    eq.append(mat(blk(5,0,0)[0]).det(method='berkowitz'))
    return [Poly(z,*var,domain=QQ).clear_denoms(convert=True)[1].primitive()[1] for z in eq]
if __name__=='__main__':
    p=system(0)
    for eq in (p[:-1],p):
        G=groebner(eq,*var,domain=QQ,order='grevlex')
        print(len(eq),len(G),G.polys[-1].is_one,flush=True)
    assert len(G)==1 and G.polys[0].is_one
