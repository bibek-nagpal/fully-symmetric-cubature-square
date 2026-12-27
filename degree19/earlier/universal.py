"""Independent direct rational Gram test, with no Jacobi recurrence input."""
from flint import fmpq as Q, fmpq_mat as Mat
from functools import lru_cache
from math import comb
@lru_cache(None)
def L(d,i,a,b):
    # (X-Y)^(2a) (XY)^b times (X+Y)^(d-2i) (XY)^i.
    return sum(Q((-1)**j*comb(2*a,j)*comb(d-2*i,k),
             (2*(2*a-j+i+b+k)+1)*(2*(j+i+b+d-2*i-k)+1))
             for j in range(2*a+1) for k in range(d-2*i+1))
def check(r,a,b):
    base=[(d,i) for d in range(r) for i in range(d//2+1)]
    top=[(r,i) for i in range(r//2+1)]
    def gram(u,v):return Mat([[L(d+e,i+j,a,b) for e,j in v] for d,i in u])
    H=gram(top,base)
    T=H*gram(base,base).inv()*H.transpose()
    m=r//2
    D=Mat([[T[i,j+1]-T[i+1,j] for j in range(m)] for i in range(m)])
    assert D.rank()==2*(r//4)
def h(k):return (k+2)**2//4 if k>=0 else 0
def table(t):
    def bound(j):return h(j)+(j+1)//4
    f,l,g=map(bound,[t,t-1,t-2])
    return max(8*l,4*(f+g)-3,2*(t+1)*(t+2))
if __name__=='__main__':
    for r in range(2,15):
        for a,b in [(0,0),(0,1),(1,0),(1,1)]:check(r,a,b)
        print('r',r,'rank',2*(r//4),'all four multipliers')
    for t in range(3,16):print(4*t+3,table(t))

