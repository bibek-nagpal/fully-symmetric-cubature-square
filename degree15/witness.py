"""Exact rational contraction certificate for the 48-node witness."""
from pathlib import Path
import json
from moments import L,s,p,Rational,Matrix,symbols

def witness():
    data=json.loads(Path(__file__).with_name('witness.json').read_text())
    center=list(map(Rational,data['centre']))
    rho=Rational(1,10**50)
    assert len(center)==20
    assert all(rho<w<4-rho for w in center[:8])
    assert all(rho<z<1-rho for z in center[8:])
    assert all(abs(z-y)>2*rho for i,z in enumerate(center[8:]) for y in center[8:8+i])
    assert all(center[i]-center[i+1]>2*rho for i in (12,14,16,18))
    X=symbols('c:20')
    pts=[(X[8],0),(X[9],X[9]),(X[10],X[10]),(X[11],X[11])]+[(X[i],X[i+1]) for i in (12,14,16,18)]
    expressions=[]
    for j in range(4):
        for i in range(8-2*j):
            expressions.append(sum(w*(x*x+y*y)**i*(4*x*x*y*y)**j for w,(x,y) in zip(X,pts))-4*L(s**i*p**j))
    values=dict(zip(X,center))
    f=Matrix(expressions)
    residual=f.xreplace(values)
    from flint import fmpq_mat,fmpq
    def exact(M):
        return fmpq_mat([[fmpq(str(v)) for v in row] for row in M.tolist()])
    inverse=exact(f.jacobian(X).xreplace(values)).inv()
    # The invariant monomials have coefficient sum <=128 and coordinate degree <=14.
    hessian=4*128*14**2
    norm=max(sum(abs(v) for v in inverse.tolist()[i]) for i in range(20))
    error=max(abs(row[0]) for row in (inverse*exact(residual)).tolist())
    error=Rational(int(error.p),int(error.q))
    norm=Rational(int(norm.p),int(norm.q))
    assert norm<10**12 and error<Rational(1,10**85)
    assert norm*20**2*hessian*rho<Rational(1,2) and 2*error<rho
    print('0134: contraction certified, inverse norm < 10^12, correction < 10^-85')
if __name__=='__main__':witness()



