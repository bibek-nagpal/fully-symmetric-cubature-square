from three import *
from sympy import QQ
from sympy.polys.matrices import DomainMatrix
def compute(m):
    q,h,w0,norm,sums,M=pairdata(m)
    vertical=Poly(h,p).nth(1).subs(s,d)
    num,den=cancel(hank(M,3).det()).as_numer_denom()
    assert Poly(gcd(num,vertical),d).degree()==0
    assert Poly(num,d).degree()==Poly(den,d).degree()
    K=QQ.frac_field(d)
    mat=lambda n,k,l:DomainMatrix.from_list([[K.from_sympy(l(i,j)) for j in range(k)] for i in range(n)],K)
    R=mat(3,3,lambda i,j:M[i+j])
    J=mat(3,3,lambda i,j:M[i+j+1])
    Z=R.inv()*J
    E=DomainMatrix.eye(3,K).to_dense()
    N=mat(1,3,lambda i,j:M[j])
    f=[A,B][m]
    # F^2 moments of generals using known special weights
    Y0=mat(3,1,lambda i,j:L(f*f*s**i)-sums[i+2])
    g=R.inv()*Y0
    Y=E*g[0,0].element+Z*g[1,0].element+(Z**2)*g[2,0].element
    gen=N*Y.inv()
    v=[K.from_sympy(c) for c in sums]
    ql,qb,qc=map(K.from_sympy,q.all_coeffs())
    for i in range(2):v.insert(0,-(qb*v[0]+ql*v[1])/qc)
    other=[]
    for i in range(8):
        other.append(K.from_sympy(L(s**i))-v[i]-gen[0,0].element)
        gen=gen*Z
    H=DomainMatrix.from_list([[other[i+j+1] for j in range(4)] for i in range(4)],K)
    cond=K.to_sympy(H.det())
    print('degree',Poly(cond.as_numer_denom()[0],d).degree())
    return cond,other,v,Z,K,R,Y,E
if __name__=='__main__':
    for m in (0,1):compute(m)



