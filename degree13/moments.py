from sympy import Matrix, Poly, Rational, diag, eye, factor, symbols, sympify, resultant, gcd
s,p,x,y,T,U,a,b=symbols("s p x y T U a b")
A=s**2-p
B=p
def L(f):
    return sum(v/Rational((2*i+1)*(2*j+1)) for (i,j),v in Poly(sympify(f).subs({s:x+y,p:4*x*y}),x,y).terms())
V=Matrix([1,s,s**2,p,s**3,s*p])
def gram(v,f=1):
    return (f*v*v.T).applyfunc(L)
H=L(A*B)
mu=L(A*B*s)/H
var=L(A*B*s*s)/H-mu**2
nu=L(A*B*B)/H
S=Matrix([[mu,var],[1,mu+T]])
P=eye(2)*nu+U*(S-mu*eye(2))
D=S*S-P
W=H*diag(1,var)
def delta(v,f,div):
    E=Matrix.hstack(*[z[:,0] for z in [eye(2),S,S*S,P,S**3,S*P][:len(v)]])
    return factor((div-E*gram(v,f).inv()*E.T*W).det())

