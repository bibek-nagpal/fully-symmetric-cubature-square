from solve import *
from heapq import heappop, heappush
def bound(eq,variables,limit):
    # Generate ideal members by shifted subtraction. No assertion of Groebner completeness.
    basis={}; queue=[]
    def div(x,y):return all(i>=j for i,j in zip(x,y))
    def sub(f,g,m,c):
        for k,vv in g.items():
            n=tuple(i+j for i,j in zip(k,m))
            f[n]=f.get(n,0)-c*vv
            if not f[n]:del f[n]
    def count():
        todo=[(0,)*len(variables)];seen=set()
        while todo:
            m=todo.pop()
            if m in seen or any(div(m,l) for l in basis):continue
            seen.add(m)
            if len(seen)>limit:return False
            for j in range(len(m)):todo.append(m[:j]+(m[j]+1,)+m[j+1:])
        print('upper',len(seen),'using',len(basis),'relations')
        assert len(seen)==limit
        return True
    def add(f):
        while f:
            m=max(f,key=lambda z:(sum(z),tuple(-i for i in z[::-1])))
            c=f[m]
            l=next((l for l in basis if div(m,l)),None)
            if l is None:
                for h in basis:
                    q=tuple(map(max,h,m))
                    heappush(queue,(sum(q),q,h,m))
                basis[m]={k:v/c for k,v in f.items()}
                return
            sub(f,basis[l],tuple(i-j for i,j in zip(m,l)),c)
    for z in eq:add(Poly(z,*variables,domain=QQ).as_dict())
    while not count():
        _,q,h,m=heappop(queue)
        f={}
        for l,c in ((h,1),(m,-1)):
            sub(f,basis[l],tuple(i-j for i,j in zip(q,l)),c)
        add(f)
def upper():
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    for n in (0,1):
        assert gcd(R((n,a)),R((n,a),t))==1
        print('0013' if n else '0103', 'excluded by special residual gcd')
        bound(equations(1-n,n,r,t),[a,B,C],0)
        bound(equations(1-n,n,t-u*r,r),[a,B,C,u],9 if n==0 else 7)
        for h,w in [(r,t),(t-u*r,r)]:
            f=Poly(R((n,a),h),a)
            l,d,e,j=f.all_coeffs()
            assert Poly(gcd(l,d),u).degree()==0
            bb=-d/l-a
            cc=e/l-a*bb
            polys=[]
            for z in equations(n,n,h,w)[-2:]:
                num,den=cancel(z.subs({B:bb,C:cc})).as_numer_denom()
                assert rem(Poly(l**10,u),Poly(den,u),domain=QQ).is_zero
                polys.extend(Poly(num,a).prem(f).all_coeffs())
            g=Poly(gcd_list(polys),u,domain=QQ)
            while g.gcd(Poly(l,u)).degree()>0:g=g.exquo(g.gcd(Poly(l,u)))
            print('pure',n,g.monic().as_expr())
            assert g.degree()==(0 if h==r else 1)
if __name__=='__main__':upper()

