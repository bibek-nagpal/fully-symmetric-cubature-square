from extend import *
def commute(t,a,b):
    X=symbols('x:'+str(t+1));Y=symbols('y:'+str(t+2))
    k=t-a-b
    v=mon(k)
    def z(f,g,e0,j0):
        d,i=f;e,j=g
        n=d+e+2*(a+b)+e0
        row=X if n==2*t+1 else Y if n==2*t+2 else None
        return sum(row[i+j+b+j0+h] if row else weighted(n,i+j+b+j0+h) for h in range(1+(d%2+e%2+e0%2)//2))
    def mat(e0,j0):return Matrix([[z(i,j,e0,j0) for j in v] for i in v])
    C=mat(1,0)*mat(0,0).inv()*mat(2,1)
    return [expand(C[i,j]-C[j,i]) for i in range(len(v)) for j in range(i) if v[i][0]==v[j][0]==k]
