from last import *
from flint import fmpz_mat
def shape(m):
    p=build(m)
    base=groebner(p[:1],u,v,w,order='grevlex',domain=QQ)
    def reduced(z):
        return Poly(base.reduce(z)[1],u,v,w,domain=QQ).clear_denoms(convert=True)[1].primitive()[1]
    polys=[reduced(z.as_expr()) for z in p[1:]]
    cols=sorted([(i,j,k) for i in range(2) for j in range(11) for k in range(11-i-j)],key=lambda t:(sum(t),-t[2],-t[1]),reverse=True)
    rows=[]; seen=set()
    for turn in range(18):
        T=rows+polys
        M=fmpz_mat([[int(d.get(c,0)) for c in cols] for d in (z.as_dict() for z in T)])
        assert all(z.total_degree()<=10 and z.degree(u)<=1 for z in T)
        R,den,rank=M.rref()
        rows=[];polys=[]
        for i in range(rank):
            z=Poly.from_dict({c:int(R[i,j]) for j,c in enumerate(cols) if R[i,j]},u,v,w).primitive()[1]
            rows.append(z)
            if z.total_degree()==0:return [z]
            power=min(k for a,b,k in z.monoms())
            if power:
                polys.append(z.exquo(Poly(w**power,u,v,w)))
            key=z.LM(order='grevlex').exponents
            if z.total_degree()<10 and key not in seen:
                seen.add(key)
                polys.extend(reduced(z.as_expr()*t) for t in (u,v,w))
        print(m,turn,rank,len(polys),flush=True)
        if not polys:break
    return rows+[p[0]]

