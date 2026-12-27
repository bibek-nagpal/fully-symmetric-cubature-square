"""Numerical audit only. Read exact algebraic data, expand and test physical nodes."""
from signed19 import run
import mpmath as mp
from pathlib import Path
import csv
mp.mp.dps=115
def num(x):return mp.mpf(int(x.p))/int(x.q)
def atoms(row,n):
    data=list(map(num,row))
    M=mp.matrix([[data[i+j] for i in range(n)] for j in range(n)])
    c=mp.lu_solve(M,-mp.matrix(data[n:2*n]))
    z=mp.polyroots([1]+list(c)[::-1],extraprec=120,maxsteps=500)
    w=mp.lu_solve(mp.matrix([[t**i for t in z] for i in range(n)]),mp.matrix(data[:n]))
    return zip(z,w)
def generate():
    S,coef,E,axis,diagonal=run()
    row=[(E*S**i)[0,0] for i in range(8)]
    orbits=[]
    for s,w in atoms(row,4):
        p=sum(num(c)*s**i for i,c in enumerate(coef))
        d=s*s-p
        orbits.append((mp.sqrt((s+mp.sqrt(d))/2),mp.sqrt((s-mp.sqrt(d))/2),w/(p*d)))
    orbits.extend((mp.sqrt(s),mp.mpf(0),w) for s,w in atoms(axis,4))
    orbits.extend((mp.sqrt(s/2),mp.sqrt(s/2),w) for s,w in atoms(diagonal,5))
    points=[]
    for x,y,w in orbits:
        loc=sorted({(i*u,j*v) for u,v in [(x,y),(y,x)] for i in [-1,1] for j in [-1,1]})
        points.extend((u,v,4*w/len(loc)) for u,v in loc)
    assert len(set((x,y) for x,y,_ in points))==68
    path=Path(__file__).with_name('nodes68.csv')
    with path.open('w',newline='') as out:
        writer=csv.writer(out)
        writer.writerow(['x','y','area_weight'])
        writer.writerows([[mp.nstr(z,80) for z in row] for row in points])
    with path.open() as stream:points=[tuple(map(mp.mpf,row)) for row in list(csv.reader(stream))[1:]]
    error=max(abs(mp.fsum(w*x**i*y**j for x,y,w in points)-(mp.mpf(0) if i%2 or j%2 else mp.mpf(4)/((i+1)*(j+1)))) for i in range(20) for j in range(20-i))
    print('210 monomials: max error',mp.nstr(error,8),'negative weights',sum(w<0 for _,_,w in points),'outside',sum(max(abs(x),abs(y))>1 for x,y,w in points))
    assert error<mp.mpf('1e-70')
if __name__=='__main__':generate()
