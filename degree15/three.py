from four import *
from sympy import symbols, div, rem, simplify, together
d=symbols('d')
def pairdata(m):
    r,t=local(m)
    w=t-m*r
    r0,w0=[spec(z,m,s) for z in (r,w)]
    # unknown third root d
    h=expand(r*w0.subs(s,d)-w*r0.subs(s,d))
    f=Poly(spec(h,m,s),s)
    assert Poly(w0,s).degree()==2 and gcd(w0,r0)==1
    q=f.exquo(Poly(s-d,s))
    l,b,c=q.all_coeffs()
    Z=cancel(-b/l)
    C0=cancel(c/l)
    F=[A,B][m]
    G=gram(V[:4,:],F)
    v=spec(V[:4,:],m,s)
    K=(v.T*G.inv()*v.subs(s,a))[0].expand()
    def red(z):
        return Poly(z,s,domain='QQ(d)').rem(q.set_domain('QQ(d)')).as_expr()
    w1=red(w0)
    k12=red(K.subs(a,Z-s))
    ww=red(w1*w1.subs(s,Z-s))
    assert not ww.has(s) and not k12.has(s)
    den=red(K.subs(a,s)-w1*w1*cancel(k12/ww))
    i,j=den.coeff(s,0),den.coeff(s,1)
    norm=cancel(i*i+i*j*Z+j*j*C0)
    sums=[cancel((2*i+j*Z)/norm),cancel((Z*i+2*j*C0)/norm)]
    for _ in range(4):sums.append(cancel(Z*sums[-1]-C0*sums[-2]))
    M=[cancel(L(F*s**i)-sums[i]) for i in range(6)]
    return q,h,w0,norm,sums,M
def hank(M,n):return Matrix(n,n,lambda i,j:M[i+j])

