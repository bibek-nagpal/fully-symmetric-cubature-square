from triple import *
from flint import fmpz_mat
from itertools import product
def exclude():
    p=sys19(0)
    base=groebner(p[:2],u,v,w,order='grevlex',domain=QQ)
    def reduced(z):
        return Poly(base.reduce(z)[1],u,v,w,domain=QQ).clear_denoms(convert=True)[1].primitive()[1]
    polys=[reduced(z.as_expr()) for z in p[2:]]
    for k in range(3):
        if k:
            polys=polys+[reduced(z.as_expr()*var) for z in polys for var in (u,v,w)]
        cols=sorted(set().union(*(z.monoms() for z in polys)),reverse=True)
        assert cols[-1]==(0,0,0)
        M=fmpz_mat([[int(z.as_dict().get(c,0)) for c in cols] for z in polys])
        R,den,rank=M.rref()
        print(k,M.nrows(),len(cols),rank,flush=True)
        if R[rank-1,len(cols)-1] and all(not R[rank-1,i] for i in range(len(cols)-1)):
            print('3350 excluded over Q')
            return
    raise ArithmeticError('No certificate')
if __name__=='__main__':exclude()
