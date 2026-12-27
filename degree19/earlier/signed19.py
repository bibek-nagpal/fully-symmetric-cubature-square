from extend import *
from sympy import eye
x=symbols("x")
def run():
    v=mon(2)
    def mat(delta):
        def value(r,c):
            i,j=r; k,l=c
            return sum(weighted(4+i+k+delta,1+j+l+h) for h in range(1+(i%2+k%2+delta)//2))
        return Matrix([[value(i,j) for j in v] for i in v])
    E=mat(0)
    S=E.inv()*mat(1)
    char=S.charpoly(x).as_poly()
    assert char.is_sqf and char.count_roots(0,2)==4
    e=eye(4)[:,0]
    coeff=Matrix.hstack(*[(S**i)*e for i in range(4)]).inv()*eye(4)[:,3]
    B=sum([coeff[i]*(S**i) for i in range(4)],Matrix.zeros(4))
    A=S**2-B
    assert all((E*f).is_positive_definite for f in (A,B,4*eye(4)-4*S+B))
    W=E*(A*B).inv()
    def residual(i,j):
        return L(i+2*j,j)-(W*(S**i)*(B**j))[0,0]
    for j in range(3):
        for i in range(6-2*j):
            assert (E*S**i*B**j)[0,0]==L(i+4+2*j,j+1)-L(i+4+2*j,j+2)
    def hank(q,n):return Matrix(n,n,lambda i,j:q[i+j])
    seq=[]
    for j in (0,1):
        row=[residual(i,1) if j else residual(i+2,0)-residual(i,1) for i in range(8)]
        H=hank(row,4)
        c=-H.inv()*Matrix(row[4:])
        q=Poly(x**4+sum(c[i]*x**i for i in range(4)),x)
        assert c[0]!=0
        if j==0:
            assert q.is_sqf and q.count_roots(0,10)==4 and H.is_positive_semidefinite is False
        print('four-orbit recurrence',j,q.as_expr())
        for _ in range(2):
            row.insert(0,-(row[3]+sum(row[i-1]*c[i] for i in range(1,4)))/c[0])
        seq.append(row)
    gap=[residual(i,0)-seq[0][i]-seq[1][i] for i in range(2)]
    assert gap[1]==Rational(6401785216,1598210823825)
    for j in range(2):
        row=seq[j][:]
        row[1]+=gap[1]
        row[0]+=gap[0]
        h0,h1=hank(row,5),hank(row[1:],5)
        if j==0:
            assert h1.is_positive_semidefinite is False
        else:
            assert h0.is_positive_definite and h1.is_positive_definite
            q=(h0.inv()*h1).charpoly(x).as_poly()
            assert q.is_sqf and q.count_roots(0,2)==5
            print('five diagonals',q.as_expr())
            for j0 in range(5):
                for i in range(10-2*j0):
                    assert residual(i,j0)==row[i+2*j0]+(seq[0][i] if not j0 else 0)
            print('68 nodes, all 30 moments verified')
    return S,coeff,E,seq[0],row
if __name__=='__main__':run()
