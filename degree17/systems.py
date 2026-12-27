from extend import *
X,Y,blocks=mats(4)
R,F,G,D=blocks.values()
from itertools import combinations
def minors(mat,k):
    I=list(combinations(range(mat.rows),k+1))
    for i,x in enumerate(I):
        for y in I[i:]:
            yield mat.extract(x,y).det()
def sys(a,b,g,c):
    mats=[R,F,G,D]
    ranks=[a+b+g+c-9,a+g-6,b+g-6,g-4]
    from comm import commute
    eq=[z for i,(a0,b0) in enumerate([(0,0),(1,0),(0,1),(1,1)]) if ranks[i]==0 for z in commute(4,a0,b0)]
    for i in [3,1,2,0]:eq.extend(minors(mats[i],ranks[i]))
    vars=list(Y)+list(X)
    while True:
        for idx,f in enumerate(eq):
            ys=[v for v in Y if v in f.free_symbols and f.diff(v).is_number and f.diff(v)!=0]
            if ys:break
        else:break
        y=ys[0]
        val=expand(y-f/f.diff(y))
        eq.pop(idx)
        eq=[z.xreplace({y:val}) for z in eq]
        vars.remove(y)
    pols=[Poly(z,*vars,domain=QQ).clear_denoms(convert=True)[1].primitive()[1] for z in eq if z!=0]
    return vars,pols

