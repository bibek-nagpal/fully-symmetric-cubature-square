from minors import *
from flint import fmpz_mat
def exclude():
    f,N,P=block(0,0,0)
    g,A,B=block(0,1,0)
    G=groebner(minors(0,0,0)+[g],u,v,w,domain=QQ,order='grevlex')
    b=Matrix([[1,x,x*x]])
    def poly(M):return Poly((b*M[:,0])[0],x,u,v,w,domain=QQ)
    q=Poly(x**3+u*x*x+v*x+w,x,u,v,w,domain=QQ)
    z=(poly(P)*poly(A)-poly(B)*poly(N)*x**2).rem(q).as_expr()
    rows=[]
    for i in range(3):
        h=G.reduce(z.coeff(x,i))[1]
        for m in [1,u,v,w,u*u,u*v,u*w,v*v,v*w,w*w]:
            rows.append(Poly(G.reduce(expand(m*h))[1],u,v,w,domain=QQ).clear_denoms(convert=True)[1].primitive()[1].as_dict())
    cols=sorted(set().union(*rows),reverse=True)
    R,den,r=fmpz_mat([[int(row.get(c,0)) for c in cols] for row in rows]).rref()
    print(len(rows),len(cols),r)
    assert cols[-1]==(0,0,0) and R[r-1,len(cols)-1] and all(not R[r-1,j] for j in range(len(cols)-1))
    print('3380 excluded')
if __name__=='__main__':exclude()
