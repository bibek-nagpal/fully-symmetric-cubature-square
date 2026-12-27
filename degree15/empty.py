from four import *
def empty(m):
    f=[A,B][m]
    v=V[:4,:]
    G=gram(v,f)
    Z=G.inv()*gram(v,s*f)
    r,t=local(m)
    c=Poly(r,p).nth(1)
    assert c!=0 and not c.has(s)
    P0=Matrix.zeros(4)
    for x in Poly(r.subs(p,0),s).all_coeffs():P0=P0*Z+x*eye(4)
    P0=-P0/c
    Y=Z**2-P0 if m==0 else P0
    general=G*Y.inv()
    w=[L(s**i)-(general*Z**i)[0,0] for i in range(1,8)]
    assert Matrix(4,4,lambda i,j:w[i+j]).det()!=0
    print('empty side excluded',m)
if __name__=='__main__':
    for m in (0,1):empty(m)
