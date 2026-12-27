from sympy import *
s,p,x,y,a,b,B,C,u=symbols('s p x y a b B C u')
def L(f):
    return sum(v/Rational((i*2+1)*(j*2+1)) for (i,j),v in Poly(f.subs({s:x+y,p:x*y}),x,y).terms())
v=Matrix([1,s,s*s,p])
G=(v*v.T).applyfunc(L)
J=(s*v*v.T).applyfunc(L)
r,t=(s*v-J*G.inv()*v).applyfunc(expand)[2:]
def V(m,z):
    return Matrix([1,z,z*z,m*z*z/4])
def K(i,j):return (V(*i).T*G.inv()*V(*j))[0]
def R(i,h=r):return h.subs({s:i[1],p:i[0]*i[1]**2/4})
def rem2(f):
    return Poly(f,b,domain=QQ[a,B,C,u]).rem(Poly(b*b-B*b+C,b,domain=QQ[a,B,C,u])).as_expr().expand()
def equations(m,n,h,w):
    i,j,k=(m,a),(n,b),(n,B-b)
    return [R(i,h)]+[rem2(z).coeff(b,l) for z in (R(j,h),K(j,k)*R(i,w)-K(i,j)*R(k,w)) for l in (0,1)]

