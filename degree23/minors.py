from triple import *
from itertools import combinations
def minors(m,a,b):
    R,K,D=blk(5,a,b)
    r=R(m,x).applyfunc(red)
    M=Matrix(len(r),3,lambda i,j:r[i].coeff(x,j))
    return [expand(M[list(I),:].det()) for I in combinations(range(len(r)),3)]
if __name__=='__main__':
    for m in (0,1):
        eq=minors(m,0,0)+minors(m,1-m,m)
        G=groebner(eq,u,v,w,domain=QQ,order='grevlex')
        print(m,len(G),[p.LM().exponents for p in G.polys],flush=True)
