from ast import literal_eval
from pathlib import Path
from flint import fmpq_poly as P, fmpq as Q
from solve import G,L,v,s,p,r,t,Poly
from itertools import combinations
def check(code,N,classes):
    raw=(Path(__file__).parent / ('evidence/sys_k5_'+code+'.ms.par')).read_text()
    data=literal_eval(raw.split(']]]],[1,')[0]+']]]]]')
    _,_,D,names,linear,(_,((_,f),(_,den),nums))=data[1]
    F=P(f)
    assert D==N==F.degree() and F.gcd(F.derivative())==1
    print("start",code)
    def inv(z):
        g,l,_=z.xgcd(F)
        assert g==1
        return l
    X=P([0,1])
    di=inv(P(den))
    vals=[(-P(num)*di/c)%F for (_,num),c in nums]
    assert len(vals)==12 and sum(z*l for z,l in zip(vals,linear))==-X
    print("coords")
    dic=dict(zip(names,vals))
    special=[]; generic=[]
    for key,w in dic.items():
        if key[0]!='W':continue
        k=key[1:]
        if k[0]=='3':generic.append((w,dic['S'+k],dic['P'+k]))
        else:
            z=dic['A'+k]
            special.append((w,z,P([])) if k[0]=='1' else (w,2*z,z*z%F))
    nodes=special+generic
    assert len(special)==3 and len(generic)==2
    assert sum(q==0 for _,_,q in special)==int(code[1])
    assert len(set(names[:12]))==12
    for i in range(6):
        for j in range((5-i)//2+1):
            assert sum(w*(z**i%F)*(q**j%F) for w,z,q in nodes)%F==Q(str(4*L(s**i*p**j)))
    print("moments")
    def ev(f,node):
        _,z,q=node
        return sum(Q(str(c))*z**i*q**j for (i,j),c in Poly(f,s,p).terms())%F
    def unit(z):assert (z%F).gcd(F)==1
    for w,z,q in nodes:
        unit(w);unit(z)
    for (_,z,_),(_,zz,_) in combinations(nodes,2):unit(z-zz)
    for _,z,q in generic:unit(q);unit(z*z-4*q)
    for ni,nj in combinations(special,2):
        unit(sum(Q(str(G.inv()[i,j]))*ev(v[i],ni)*ev(v[j],nj) for i in range(4) for j in range(4))%F)
    print("units")
    from flint import nmod_poly,nmod_mat,arb,ctx,arb_poly
    prime=1000003
    def mod(z):
        return nmod_poly([int(c.p)*pow(int(c.q),-1,prime)%prime for c in z.coeffs()],prime)
    M=mod(F)
    assert M.degree()==N
    g,rr,_=mod(ev(r,special[0])).xgcd(M)
    assert g==1
    U=mod(ev(t,special[0]))*rr%M
    rows=[]; power=mod(P([1]))
    for _ in range(classes):
        rows.append([int(power[i]) for i in range(N)])
        power=power*U%M
    assert nmod_mat(rows,prime).rank()==classes
    print(code,'verified solutions',D,'distinct slopes at least',classes)
    # Full Jacobian in the independent coordinates (W,s) or (W,s,p).
    # On a diagonal orbit dp/ds=s/2, on an axis orbit dp/ds=0.
    A=[]
    for i in range(6):
        for j in range((5-i)//2+1):
            row=[]
            for index,(w,z,q) in enumerate(nodes):
                w,z,q=map(mod,(w,z,q))
                row.append(z**i*q**j%M)
                dz=i*z**max(i-1,0)*q**j
                dq=j*z**i*q**max(j-1,0)
                if index<3 and q!=0:dz+=dq*z*((prime+1)//2)
                row.append(w*dz%M)
                if index>=3:row.append(w*dq%M)
            A.append(row)
    for col in range(12):
        for k in range(col,12):
            h,inverse,_=A[k][col].xgcd(M)
            if h==1:break
        assert h==1
        A[col],A[k]=A[k],A[col]
        for k in range(col+1,12):
            ratio=A[k][col]*inverse%M
            for j in range(col,12):A[k][j]=(A[k][j]-ratio*A[col][j])%M
    print('Jacobian invertible at every parameter root')
    ctx.prec=1024
    balls=F.complex_roots()
    assert len(balls)==N and all(m==1 for _,m in balls)
    for (d,_),(e,_) in combinations(balls,2):assert not d.overlaps(e)
    intervals=[d.real+arb(0,Q(1,2**700)) for d,_ in balls if d.imag.contains(0)]
    counts=[0,0,0]
    for l,h in combinations(intervals,2):assert not l.overlaps(h)
    for T in intervals:
        # Real root confirmed directly by a sign change.
        poly=arb_poly(F.coeffs())
        assert poly(T.lower())*poly(T.upper())<0
        def sign(z):
            val=arb_poly((z%F).coeffs())(T)
            assert val>0 or val<0
            return val>0
        real=all(sign(z) for _,z,_ in special) and all(sign(z) and sign(q) and sign(z*z-4*q) for _,z,q in generic)
        if not real:continue
        counts[0]+=1
        if not all(sign(w) for w,_,_ in nodes):continue
        counts[1]+=1
        if all(sign((1 if q==0 else 2)-z) for _,z,q in special) and all(sign(2-z) and sign(1-z+q) for _,z,q in generic):
            counts[2]+=1
    print(code,'real parameters',len(intervals),'real nodes / positive / PI',counts)
    assert len(intervals)=={'0122':28,'0212':4,'0032':12,'0302':12}[code]
    return counts
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    from upper import upper
    upper()
    for code,N,m,expected in [('0122',28,7,[16,16,12]),('0212',36,9,[0,0,0]),('0032',12,1,[0,0,0]),('0302',12,1,[12,0,0])]:
        assert check(code,N,m)==expected
    print('All degree-11 checks passed.')
