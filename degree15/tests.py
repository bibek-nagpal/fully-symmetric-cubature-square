from construct import *
def tests(m):
    cond,other,v,Z,K,R,Y,E=compute(m)
    _,_,_,_,_,M=pairdata(m)
    F=Poly(cond.as_numer_denom()[0],d)
    def pk(z):return K.to_sympy(z)
    def det(row,n):return pk(DomainMatrix.from_list([[row[i+j] for j in range(n)] for i in range(n)],K).det())
    assert Poly(gcd(F.as_expr(),det(other[1:],3).as_numer_denom()[0]),d).degree()==0
    assert F.degree()==11==Poly(cond.as_numer_denom()[1],d).degree()
    assert F.is_sqf
    checks=[]
    for name,row,n,bound in [('pair',v,2,1+m),('general',list(map(K.from_sympy,M)),3,2),('opposite',other[1:],3,2-m)]:
        for tag,row0 in [('weight',row),('small',row[1:]),('big',[bound*i-j for i,j in zip(row,row[1:])])]:
            for l in range(1,n+1):
                checks.append((name+tag+str(l),det(row0,l)))
    checks.append(("center",det(other,4)))
    P0=Z**2-Y if m==0 else Y
    for name,J in [("inside",E*4-Z*4+P0),("p",P0),("A",Z**2-P0)]:
        for i in [1,2,3]:
            checks.append((name+str(i),pk((R*J)[:i,:i].det())))
    def positive(z,lo,hi):
        def sign(a):
            f=g=0
            for c in Poly(a,d).all_coeffs():
                t=[w*x for w in (f,g) for x in (lo,hi)]
                f=min(t)+c
                g=max(t)+c
            assert f>0 or g<0
            return f>0
        i,j=z.as_numer_denom()
        return sign(i)==sign(j)
    boxes=F.intervals(eps=Rational(1,10**40))
    assert len(boxes)==F.count_roots()
    for (lo,hi),_ in boxes:
        failure=next((tag for tag,z in checks if not positive(z,lo,hi)),None)
        assert failure is not None
        print(m,lo,hi,'negative:',failure)
if __name__=='__main__':
    for m in [0,1]:tests(m)


