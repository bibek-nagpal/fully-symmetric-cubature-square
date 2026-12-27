from flint import fmpq_poly as P, fmpq
from sympy import Poly
def const(z):
    return P([fmpq(str(z))])
def poly(z,x):
    return P([fmpq(str(v)) for v in Poly(z,x).all_coeffs()[::-1]])
def inverse(z,M):
    g,h,_=z.xgcd(M)
    assert g==1
    return h%M
def detunit(rows,M):
    n=len(rows)
    for i in range(n):
        inv=inverse(rows[i][i],M)
        for j in range(i+1,n):
            z=rows[j][i]*inv%M
            for k in range(i,n):rows[j][k]=(rows[j][k]-z*rows[i][k])%M
