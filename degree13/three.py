from moments import *
def point(m,z):
    return V.subs({s:z,p:m*z*z})
I=gram(V).inv()
def kernel(m,z,n,t):
    return (point(m,z).T*I*point(n,t))[0].expand()
def g3():
    f=kernel(0,0,0,a)
    g=kernel(0,0,1,b)
    assert gcd(f,resultant(g,kernel(0,a,1,b),b))==1
    print('1113 excluded: kernel resultant gcd 1')
    for m,F in enumerate([A,B]):
        n=1-m
        q=(point(m,a)[:4,:].T*gram(V[:4,:],F).inv()*V[:4,:])[0].expand()
        k=[L(q*(s-a)*s**i) for i in range(4)]
        l=[L(q*(s*s-F)*s**i) for i in range(3)]
        # l2 = k3+a*l1, l1=k2+a*l0.
        # same 2 points so all rows annihilate (bc,-b-c,1).
        M=Matrix([k[:3],k[1:],l])
        test=kernel(m,a,m,a)-a*a*q.subs({s:a,p:m*a*a})
        assert gcd(test,M.det())==1
        print(['0123','0213'][m],'excluded: determinant gcd 1')
if __name__=='__main__':g3()


