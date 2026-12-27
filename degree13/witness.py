"""Exact rational contraction certificate for the 37-node witness."""
from pathlib import Path
import json
from moments import L,s,p,Rational,Matrix,symbols

def witness():
    data=json.loads(Path(__file__).with_name('witness.json').read_text())
    center=list(map(Rational,data['centre']))
    rho=Rational(1,10**50)
    assert len(center)==16
    assert all(rho<w<4-rho for w in center[:7])
    assert all(rho<z<1-rho for z in center[7:])
    assert all(abs(z-y)>2*rho for i,z in enumerate(center[7:]) for y in center[7:7+i])
    assert all(center[i]-center[i+1]>2*rho for i in (10,12,14))
    X=symbols('c:16')
    pts=[(0,0),(X[7],0),(X[8],X[8]),(X[9],X[9])]+[(X[i],X[i+1]) for i in (10,12,14)]
    expressions=[]
    for j in range(4):
        for i in range(7-2*j):
            expressions.append(sum(w*(x*x+y*y)**i*(4*x*x*y*y)**j for w,(x,y) in zip(X,pts))-4*L(s**i*p**j))
    values=dict(zip(X,center))
    f=Matrix(expressions)
    residual=f.xreplace(values)
    inverse=f.jacobian(X).xreplace(values).inv()
    # The invariant monomials have coefficient sum <=64 and coordinate degree <=12.
    hessian=4*64*12**2
    norm=max(sum(abs(v) for v in inverse.row(i)) for i in range(16))
    error=max(abs(v) for v in inverse*residual)
    assert norm<10**12 and error<Rational(1,10**85)
    assert norm*16**2*hessian*rho<Rational(1,2) and 2*error<rho
    print('1123: contraction certified, inverse norm < 10^12, correction < 10^-85')
if __name__=='__main__':witness()
