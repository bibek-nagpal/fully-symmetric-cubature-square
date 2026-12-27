from moments import *
from sympy import gcd_list, cancel, factor, expand, fraction
def residuals(F,v,mon):
    G=gram(v,F)
    return (mon-(F*mon*v.T).applyfunc(L)*G.inv()*v).applyfunc(expand)
full=residuals(1,V,Matrix([s**4,s*s*p,p*p]))
def local(m):
    return residuals([A,B][m],V[:4,:],Matrix([s**3,s*p]))
def spec(q,m,z):
    return q.subs(p,m*s**2).subs(s,z)
def four(m):
    r,t=local(m)
    ra,ta=spec(r,m,a),spec(t,m,a)
    k=expand(ra*t-ta*r)
    assert gcd(ra,ta)==1
    h=expand(full.dot(full.subs({s:0,p:0}).cross(spec(full,m,a))))
    assert gcd_list(list(full.subs({s:0,p:0}).cross(spec(full,m,a))))==a

    d=[L(k*s**i) for i in range(1,5)]
    Z=Matrix([d[:2],d[1:3]])
    assert gcd_list([Z.det(),d[1]*d[3]-d[2]**2,d[0]*d[3]-d[1]*d[2]])==1
    c0,c1=-Z.adjugate()*Matrix(d[2:])
    f=Poly(Z.det()*b*b+c1*b+c0,b)
    q=Poly(spec(h,1-m,b),b)
    from modcheck import poly,inverse,detunit,const
    G=cancel(gcd_list(q.prem(f).all_coeffs())/a)
    M=poly(G,a)
    assert M.degree()==12
    val=lambda z:poly(z,a)%M
    iv=inverse(val(Z.det()),M)
    x0,x1=val(c0)*iv%M,val(c1)*iv%M
    # modified moments sum w*k*s^i on opposite pair for i=1..4
    coeff=[val(Poly(spec(k,1-m,b),b).nth(i)) for i in range(4)]
    v0=(coeff[0]-coeff[2]*x0+coeff[3]*x0*x1)%M
    v1=(coeff[1]-coeff[2]*x1+coeff[3]*(x1*x1-x0))%M
    norm=(v0*v0-x1*v0*v1+x0*v1*v1)%M
    w=[((v0-x1*v1)*val(d[i])-v1*val(d[i+1]))*inverse(norm,M)%M for i in range(2)]
    w.insert(0,(-w[1]-x1*w[0])*inverse(x0,M)%M)
    for i in range(3,8):w.append((-x1*w[-1]-x0*w[-2])%M)
    center=(val(L(k))-sum(w[i]*coeff[i] for i in range(4)))*inverse(val(k.subs({s:0,p:0})),M)%M
    def entry(z):
        h=Poly(spec(z,1-m,b),b)
        return (val(L(z))-center*val(h.nth(0))-sum(val(h.nth(j))*w[j] for j in range(8)))%M
    detunit([[entry((s-a)*i*j) for i in V[:5]] for j in V[:5]],M)
    print('excluded',m)
if __name__=='__main__':
    for m in (0,1):four(m)

