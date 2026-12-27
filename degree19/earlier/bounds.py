from itertools import product
from odd import test,blk
from higher import make,groebner,QQ
from existence import verify
from signed19 import run
def candidates(n):
    t=n//4
    h=lambda i:(i+2)**2//4
    for a,b,g,c in product(range(15),range(15),range(13),range(2)):
        size=4*(a+b+2*g)+c
        if size>={19:72,21:85,23:101}[n]:continue
        counts=[c+a+b+g,a+g,b+g,g]
        defects=[k-h(t-j) for k,j in zip(counts,[0,1,1,2])]
        if min(defects)<0:continue
        if n==21:
            if g==6 and min(a,b)==3:continue
            if defects[0]==0 and c and a+b>=2:continue
            if g==7 and min(a,b)==2 and max(a,b)<=3:continue
        else:
            if 0 in defects[:3] or (n==23 and defects[3]==0):continue
            if any(v==1 and j>=2 for v,j in zip(defects,[a+b+c,a,b])):continue
            if n==19 and g==4:continue
        yield (size,a,b,g,c)
def report():
    for n in (19,21,23):
        out=sorted(candidates(n))
        print(n,'lower',out[0][0],'remaining cases',len(out))
        print(out)
def basic():
    for n in [17,19,21,23]:
        assert verify(n)=={17:57,19:72,21:85,23:101}[n]
    for t in (4,5):
        for a,b in [(0,0),(1,0),(0,1)]:test(t,a,b)
    D=blk(5,1,1)[2]
    assert D[0,2]!=D[1,1]
    run()
    for case,sel in [('3461',[3,1]),('4361',[3,2])]:
        v,polys=make(5,case,sel)
        g=groebner(polys,*v,domain=QQ,order='grevlex')
        assert len(g)==1 and g.polys[0].is_one
        print('excluded',case)
    from tight5 import kernel,x,y,gcd,resultant,Poly
    K=kernel(5)
    for m,n in [(0,0),(0,1),(1,1)]:
        assert Poly(gcd(K(m,m).subs(y,0),resultant(K(n,n).subs(x,0),K(m,n),y)),x).degree()==0
    print('degree 21 tight center test passed')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    basic()
