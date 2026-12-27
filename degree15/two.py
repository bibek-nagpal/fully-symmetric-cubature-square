from moments import *

def two():
    t=L(A*B*(s-mu)**3)/H/var
    u=L(A*B*p*(s-mu))/H/var
    SS=S.subs(T,t)
    PP=P.subs({U:u,T:t})
    d=SS**2-PP
    assert all(h.det()>0 and h.trace()>0 for h in (SS,PP,d))
    assert t*t+4*var>0
    def residual(i,j):
        return L(s**i*p**j)-H*((d*PP).inv()*SS**i*PP**j)[0,0]
    def hank(row,n,shift=0):return Matrix(n,n,lambda i,j: row[i+j+shift])
    seq=[[residual(i+2,0)-residual(i,1) for i in range(6)],[residual(i,1) for i in range(6)]]
    for row in seq:
        g=hank(row,3)
        c=-g.inv()*Matrix(row[3:6])
        assert c[0]!=0
        assert Poly(s**3+c[2]*s*s+c[1]*s+c[0],s).count_roots(0,10)==3
        for _ in range(2):row.insert(0,-(row[2]+c[2]*row[1]+c[1]*row[0])/c[0])
        print('triple',g.is_positive_definite,Poly(s**3+c[2]*s*s+c[1]*s+c[0],s).intervals(eps=Rational(1,100)))
    gap=[residual(i,0)-seq[0][i]-seq[1][i] for i in range(2)]
    assert gap[1]!=0
    print('First moment mismatch for two triples:',gap[1])
    for m in [0,1]:
        row=[seq[m][i]+gap[i] for i in range(2)]+seq[m][2:]
        h=hank(row,4)
        h1=hank(row,4,1)
        assert h.det()!=0
        if m==0:
            assert h1.is_positive_semidefinite is False
        else:
            assert hank(seq[0],3,2).is_positive_semidefinite is False
            assert h.is_positive_definite and h1.is_positive_definite
            assert Poly((s*h-h1).det(),s).count_roots(0,2)==4
            # All 20 moments for the signed 44-node construction.
            for j in range(4):
                for i in range(8-2*j):
                    assert residual(i,j)==row[i+2*j]+(seq[0][i] if j==0 else 0)
        print(Poly((s*h-h1).det(),s).intervals(eps=Rational(1,100)))
if __name__=='__main__':two()




