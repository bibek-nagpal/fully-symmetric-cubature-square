from systems import minors
from extend import *
from comm import commute
from functools import lru_cache
@lru_cache(None)
def all_blocks(t):return mats(t)
def make(t,case,select):
    a,b,g,c=map(int,case)
    X,Y,R=all_blocks(t)
    ranks=[a+b+g+c-len(mon(t)),a+g-len(mon(t-1)),b+g-len(mon(t-1)),g-len(mon(t-2))]
    eq=[]
    for i in select:
        m,n=[(0,0),(1,0),(0,1),(1,1)][i]
        if ranks[i]==0:eq.extend(commute(t,m,n))
        eq.extend(minors(list(R.values())[i],ranks[i]))
    variables=list(Y)+list(X)
    while True:
        for idx,f in enumerate(eq):
            ys=[v for v in Y if v in f.free_symbols and f.diff(v).is_number and f.diff(v)!=0]
            if ys:break
        else:break
        y=ys[0]
        val=expand(y-f/f.diff(y))
        eq.pop(idx)
        eq=[z.xreplace({y:val}) for z in eq]
        variables.remove(y)
    variables=[v for v in variables if any(v in z.free_symbols for z in eq)]
    pols=[Poly(z,*variables,domain=QQ).clear_denoms(convert=True)[1].primitive()[1] for z in eq if z!=0]
    return variables,pols
if __name__=='__main__':
    import sys
    for spec in sys.argv[1:]:
        case,idx=spec.split('-')
        v,P=make(5,case,list(map(int,idx)))
        print(case,idx,v,[f.total_degree() for f in P])
        B=groebner(P,*v,order='grevlex',domain=QQ)
        print(len(B),B.polys[0].is_one)
