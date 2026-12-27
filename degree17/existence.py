"""Sufficient existence check for square fully symmetric orbit systems."""
import json
from pathlib import Path
from math import comb
from flint import fmpq as Q, fmpq_mat as Mat, arb, arb_mat, ctx
from decimal import Decimal

def moment(i,j):
    return sum(Q(4**j*comb(i,l),(2*l+2*j+1)*(2*(i-l)+2*j+1)) for l in range(i+1))
def verify(n):
    data=json.loads(Path(__file__).with_name("data").joinpath(f"certificate_degree{n}.json").read_text())
    k=n//2
    c,a,b,g=data['configuration']
    size=c+4*(a+b+2*g)
    points=[Q(*Decimal(z).as_integer_ratio()) for z in data['centre']]
    N=len(points)
    r=c+a+b+g
    assert c in (0,1) and min(a,b,g)>=0 and N==r+a+b+2*g==sum(k+1-2*j for j in range(k//2+1))
    rho=Q(1,10**52)
    assert all(rho<w<4-rho for w in points[:r])
    assert all(rho<x<1-rho for x in points[r:])
    assert all(abs(x-y)>2*rho for i,x in enumerate(points[r:]) for y in points[r:r+i])
    pts=[(Q(0),Q(0),[])]*c+[(x,Q(0),[(1,0)]) for x in points[r:r+a]]+[(x,x,[(1,1)]) for x in points[r+a:r+a+b]]+[(points[i],points[i+1],[(1,0),(0,1)]) for i in range(r+a+b,N,2)]
    ctx.prec=550
    J=[]; resid=[]
    for j in range(k//2+1):
        for i in range(k-2*j+1):
            ww=[];der=[]
            for w,(x,y,dirs) in zip(points,pts):
                s=x*x+y*y; p=4*x*x*y*y
                ww.append(s**i*p**j)
                for dx,dy in dirs:
                    ds=2*(x*dx+y*dy)
                    dp=8*x*y*(y*dx+x*dy)
                    der.append(w*(ds*i*s**max(0,i-1)*p**j+dp*j*s**i*p**max(0,j-1)))
            resid.append(sum(v*w for v,w in zip(ww,points))-4*moment(i,j))
            J.append(ww+der)
    # Rigorous enclosures of inverse norm and residual, Neumann fixed point.
    inv=arb_mat(J).inv()
    assert all(sum(abs(inv[i,j]) for j in range(N))<10**20 for i in range(N))
    assert max(map(abs,resid))<Q(1,10**80)
    assert 10**20*Q(1,10**80)<rho/2
    assert 10**20*N*N*4*(2**k)*(2*k)**2*rho<Q(1,2)
    print(n,size,data['configuration'],N,'certified')
    return size
if __name__=='__main__':
    for n in (17,19,21,23):verify(n)
