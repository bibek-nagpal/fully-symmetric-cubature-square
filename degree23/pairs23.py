from minors import *
R,K,D=blk(5,0,0)
O=R(0,0)
for m in (0,1):
    X,Y=R(m,x),R(m,y)
    E=O.row_join(X).row_join(Y)
    eq=[Poly(E[list(I),:].det(),x,y).exquo(Poly(x*y*(x-y),x,y)).as_expr() for I in combinations(range(4),3)]
    G=groebner(eq,x,y,domain=QQ,order='grevlex')
    print(m,len(G),[z.LM(order='grevlex').exponents for z in G.polys],flush=True)
    X,Y=X[:3,:],Y[:3,:]
    c,l,r=E[:3,:].adjugate()[:,0]
    k=K(m,m)
    a,b=k.subs(y,0),k.subs(x,0)
    L=a*c+k*r
    N=b*c+k*l
    def Q(z):return z[1]**2-z[0]*z[2]
    z=(D[0,2]-D[1,1])*(L*N-k*k*l*r)-L*r*Q(Y)-N*l*Q(X)-k*l*r*(Q(X+Y)-Q(X)-Q(Y))
    h=Poly(z,x,y).exquo(Poly((x-y)**2,x,y)).as_expr()
    H=groebner(eq+[G.reduce(h)[1]],x,y,domain=QQ,order='grevlex')
    print(len(H),H.polys[-1].is_one,flush=True)
    assert gcd_list(list(O[:3,:].cross(X)))==x
    assert len(H)==1 and H.polys[0].is_one
