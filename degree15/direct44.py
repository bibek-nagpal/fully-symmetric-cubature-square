"""Independent numerical sanity check of the algebraic 44-node construction."""
import mpmath as mp
import csv
from pathlib import Path
mp.mp.dps=100
def expand():
    r=mp.mpf
    mu=r(10)/9
    v=r(400)/6237
    T=-r(4)/585
    H=r(32)/525
    y=[(T+i*mp.sqrt(T*T+4*v))/2 for i in (-1,1)]
    orbits=[]
    for j,z in enumerate(y):
        s=mu+z
        p=r(20)/21+r(12)/5*z
        A=s*s-p
        w=H*y[1-j]/(y[1-j]-z)/(A*p)
        orbits.append((mp.sqrt((s+mp.sqrt(A))/2),mp.sqrt((s-mp.sqrt(A))/2),w))
    def moment(i,j=0):
        return sum(mp.binomial(i,l)*4**j/((2*l+2*j+1)*(2*(i-l)+2*j+1)) for l in range(i+1))
    def residue(i,j=0):
        return moment(i,j)-sum(w*(x*x+y*y)**i*(4*x*x*y*y)**j for x,y,w in orbits)
    def atoms(seq,n):
        M=mp.matrix([[seq[i+j] for i in range(n)] for j in range(n)])
        c=mp.lu_solve(M,-mp.matrix(seq[n:2*n]))
        z=mp.polyroots([1]+list(c)[::-1],maxsteps=500,extraprec=100)
        w=mp.lu_solve(mp.matrix([[t**i for t in z] for i in range(n)]),mp.matrix(seq[:n]))
        return list(zip(z,w))
    axis=atoms([residue(i+2)-residue(i,1) for i in range(6)],3)
    orbits.extend((mp.sqrt(z),r(0),w/z**2) for z,w in axis)
    diag=atoms([residue(i) for i in range(8)],4)
    orbits.extend((mp.sqrt(z/2),mp.sqrt(z/2),w) for z,w in diag)
    points=[]
    for x,y,w in orbits:
        loc=sorted({(i*u,j*v) for u,v in [(x,y),(y,x)] for i in [-1,1] for j in [-1,1]})
        points.extend((u,v,4*w/len(loc)) for u,v in loc)
    assert len(set((u,v) for u,v,w in points))==44
    return points
def test(points):
    error=max(abs(mp.fsum(w*x**i*y**j for x,y,w in points)-(mp.mpf(0) if i%2 or j%2 else mp.mpf(4)/((i+1)*(j+1)))) for i in range(16) for j in range(16-i))
    print('136 monomials: max error',mp.nstr(error,8),'negative weights',sum(w<0 for _,_,w in points),'outside',sum(max(abs(x),abs(y))>1 for x,y,w in points))
    assert error<mp.mpf('1e-65')
if __name__=='__main__':
    path=Path(__file__).with_name('nodes44.csv')
    with path.open('w',newline='') as out:
        writer=csv.writer(out)
        writer.writerow(['x','y','area_weight'])
        writer.writerows([[mp.nstr(z,75) for z in row] for row in expand()])
    with path.open() as stream:
        test([tuple(map(mp.mpf,row)) for row in list(csv.reader(stream))[1:]])
