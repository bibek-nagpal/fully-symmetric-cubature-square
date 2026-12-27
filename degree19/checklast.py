from center import *
from pathlib import Path
import json
from flint import fmpq as Q,fmpq_poly as P
def test(m):
    from recover import recover
    F,U,V=[P([Q(str(z)) for z in f.all_coeffs()[::-1]]) for f in recover(m)]
    def inv(z):
        g,h,_=z.xgcd(F)
        assert g==1
        return h%F
    def ev(z):
        return sum((Q(str(c))*U**i*V**j*P([0,1])**k)%F for (i,j,k),c in Poly(z,u,v,w).terms())%F
    R,K,D=blk(4,1-m,m)
    r=R(m,x).applyfunc(red)
    M=Matrix(3,3,lambda i,j:r[i].coeff(x,j))
    k=red(red(K(m,m)),y)
    H=Matrix(3,3,lambda i,j:k.coeff(x,i).coeff(y,j))
    J=Matrix([[v,u,1],[u,1,0],[1,0,0]])
    def cofactor(B,i,j):
        a,b=[l for l in range(3) if l!=i]
        c,d=[l for l in range(3) if l!=j]
        return (-1)**(i+j)*(B[a][c]*B[b][d]-B[a][d]*B[b][c])%F
    def solve(B,C):
        adj=[[cofactor(B,j,i) for j in range(3)] for i in range(3)]
        den=inv(sum(adj[0][i]*B[i][0] for i in range(3)))
        return [sum(a*b for a,b in zip(row,C))*den%F for row in adj]
    col=M.adjugate()[:,0]
    N=J*col
    L=H*col
    def mult(z):
        return [[ev(red(sum(z[l]*x**(l+j) for l in range(3))).coeff(x,i)) for j in range(3)] for i in range(3)]
    # W = V diag(N/(P*q')) V^T
    pol=solve(mult(L),list(map(ev,N)))
    C=P([0,1])
    vals=[]
    for _ in range(5):
        vals.append(pol[2])
        i,j,k=pol
        pol=[-C*k%F,(i-V*k)%F,(j-U*k)%F]
    W=[vals[i:i+3] for i in range(3)]
    I=[solve(W,[P([int(i==j)]) for j in range(3)]) for i in range(3)]
    T=[[(I[i][j]-ev(H[i,j]))%F for j in range(3)] for i in range(3)]
    def Q0(i,j):
        return (ev(M[1,i])*ev(M[1,j])-ev(M[0,i])*ev(M[2,j]))%F
    z=Q(str(D[0,2]-D[1,1]))*(T[0][0]*T[1][1]-T[0][1]**2)-T[0][0]*Q0(1,1)-T[1][1]*Q0(0,0)+T[0][1]*(Q0(0,1)+Q0(1,0))
    assert F.gcd(z)==1
    print('3351 excluded by local Hankel identity')
if __name__=='__main__':test(0)

