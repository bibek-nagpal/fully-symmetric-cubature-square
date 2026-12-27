from moments import *
from sympy import binomial
from flint import fmpq_poly as FP, fmpq as Q
from itertools import permutations
from functools import reduce
from operator import mul
def fp(z):
    return FP([Q(str(c)) for c in Poly(z,T).all_coeffs()[::-1]])
def inv(z):
    g,l,_=(z%F).xgcd(F)
    assert g==1
    return l%F
def prodq(*args):
    return reduce(lambda u,v:u*v%F,args,FP([1]))
def det(rows):
    n=len(rows)
    return sum((-1)**sum(q[i]>q[j] for i in range(n) for j in range(i+1,n))*prodq(*(rows[i][q[i]] for i in range(n))) for q in permutations(range(n)))
def hank(m,n):
    return [m[i:i+n] for i in range(n)]
def recurrence(m,n):
    M=hank(m,n)
    h=inv(det(M))
    c=[prodq(h,det([row[:i]+[-m[n+j]]+row[i+1:] for j,row in enumerate(M)])) for i in range(n)]+[FP([1])]
    for i in range(len(m)-n):
        assert sum(prodq(c[j],m[i+j]) for j in range(n+1))==0
    return c
def extend(m):
    c=recurrence(m,2)
    for _ in range(2):
        m.insert(0,prodq(-inv(c[0]),prodq(c[1],m[0])+m[1]))
    return c
def disc(c):
    i,j,k=c[:3]
    if len(c)==3:return (j*j-4*i)%F
    return (k*k*j*j-4*j**3-4*k**3*i-27*i*i+18*k*j*i)%F
def check(eq,aux,side):
    global F
    R=Poly(resultant(eq,aux,U),T).monic()
    n=4 if side==2 else 8
    assert R.degree()==n and R.is_sqf
    print("Eliminant",R.clear_denoms(convert=True)[1].as_expr())
    F=fp(R.as_expr())
    remu=Poly(aux,U).rem(Poly(eq,U))
    assert remu.degree()==1
    u=prodq(-fp(remu.nth(0)),inv(fp(remu.nth(1))))
    # Recover U from the linear remainder, then enforce both equations.
    def elem(z):
        return sum(prodq(fp(v),u**i) for (i,),v in Poly(z,U).terms())
    assert elem(eq)==elem(aux)==0
    # Pair (i,j) means i+j*z with z^2 = T*z+var.
    def pair(mat):return tuple(elem(z) for z in mat[:,0])
    def times(v,w):
        i,j=v;k,l=w
        return ((i*k+Q(str(var))*j*l)%F,(i*l+j*k+X*j*l)%F)
    def norm(v):
        i,j=v
        return (i*i+X*i*j-Q(str(var))*j*j)%F
    def recip(v):
        i,j=v
        return times(((i+X*j)%F,-j),(inv(norm(v)),zero))
    X=FP([0,1]);zero=FP([]);one=FP([1])
    Z,Y,C=map(pair,(S,P,D))
    weight=recip(times(Y,C))
    def general(i,j):
        w=weight
        for _ in range(i):w=times(w,Z)
        for _ in range(j):w=times(w,Y)
        return Q(str(H))*w[0]
    def total(i,j=0):return FP([Q(str(L(s**i*p**j)))])-general(i,j)
    m=[[total(i+2)-total(i,1) for i in range(5)],[total(i,1) for i in range(5)]]
    if side==2:
        for row in m:extend(row)
        inv(m[0][1]+m[1][1]-total(1))
        print('0222 and 1222 excluded by first moment')
        return
    # Reconstruct the two-special side first, the three-special side second.
    c=[None,None]
    c[side]=extend(m[side])
    o=1-side
    m[o]=[total(i)-m[side][i] for i in range(2)]+m[o]
    c[o]=recurrence(m[o],3)
    for h in c:
        inv(disc(h));inv(h[0])
    for j in range(4):
        for i in range(7-2*j):
            assert total(i,j)==m[1][i+2*j]+(m[0][i] if j==0 else 0)

    counts=[0,0,0]
    intervals=R.intervals(eps=Rational(1,10**60))
    assert R.count_roots()==len(intervals)
    for ((lo,hi),mult) in intervals:
        assert mult==1
        low,high=Q(str(lo)),Q(str(hi))
        def pos(z):
            left=right=Q(0)
            for value in (z%F).coeffs()[::-1]:
                corners=[v*w for v in (left,right) for w in (low,high)]
                left,right=min(corners)+value,max(corners)+value
            assert left>0 or right<0
            return left>0
        def both(pair):
            i,j=pair
            return pos(2*i+X*j) and pos(norm(pair))
        def roots(h,bound=None):
            # Alternating coefficients for positive roots, or shifted polynomial at bound.
            d=len(h)-1
            if bound is None:return pos(disc(h)) and all(pos((-1)**(d-i)*h[i]) for i in range(d))
            return all(pos(sum(int(binomial(j,i))*bound**(j-i)*h[j] for j in range(i,d+1))) for i in range(d))
        if not (all(both(v) for v in [Z,Y,C]) and all(roots(h) for h in c)):continue
        print("  Real rule, T in",lo,hi)
        counts[0]+=1
        if not all(pos(det(hank(row,k))) for row,h in zip(m,c) for k in range(1,len(h))):continue
        counts[1]+=1
        if roots(c[0],1) and roots(c[1],2) and both((2-Z[0],-Z[1])) and both((4-4*Z[0]+Y[0],-4*Z[1]+Y[1])):
            counts[2]+=1
    print(['0232','0322'][side],len(intervals),'real T, real/positive/inside',counts)
    assert counts==[[1,1,0],[2,0,0]][side]
def two():
    equations=[delta(V[:3,:],f,d) for f,d in [(A,P),(B,D)]]
    check(*equations,2)
    for i,eq in enumerate(equations):check(eq,delta(V,1,P*D),i)
if __name__=='__main__':two()

