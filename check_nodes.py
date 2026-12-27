"""Independent decimal-data regression, using only standard-library integers."""
import csv, json
from fractions import Fraction as F
from itertools import product
from math import lcm
from pathlib import Path

root=Path(__file__).resolve().parent
if not __debug__:raise RuntimeError("Enable assertions")

def orbit(x,y):
    return {(i*a,j*b) for i,j in product((-1,1),repeat=2) for a,b in ((x,y),(y,x))}

def expand(file):
    obj=json.loads(file.read_text())
    c,a,b,g=obj["configuration"]
    t=list(map(F,obj["centre"]))
    r=c+a+b+g
    coords=iter(t[r:])
    pts=[(0,0)]*c+[(next(coords),0) for _ in range(a)]
    pts.extend((x,x) for x in t[r+a:r+a+b])
    pts.extend(zip(t[r+a+b::2],t[r+a+b+1::2]))
    assert len(pts)==r
    for w,(x,y) in zip(t,pts):
        nodes=orbit(x,y)
        for i,j in nodes:yield i,j,w/len(nodes)

def test(d,n,pts,positive):
    data={(x,y):w for x,y,w in pts}
    assert len(data)==n==len(pts)
    for (x,y),w in data.items():
        assert w and all(data[p]==w for p in orbit(x,y))
        if positive:assert w>0 and max(abs(x),abs(y))<1
    base=lcm(*(z.denominator for row in pts for z in row))
    rows=[([int(x*base)**i for i in range(d+1)],
           [int(y*base)**i for i in range(d+1)],int(w*base)) for x,y,w in pts]
    worst=F()
    for i in range(d+1):
        for j in range(d+1-i):
            approx=F(sum(w*x[i]*y[j] for x,y,w in rows),base**(i+j+1))
            integral=F(0) if i%2 or j%2 else F(4,(i+1)*(j+1))
            worst=max(worst,abs(approx-integral))
    assert worst<F(1,10**65)
    print(d,n,(d+1)*(d+2)//2,"monomials, max error",format(float(worst),".3g"),
          "negative",sum(w<0 for _,_,w in pts),"exterior",sum(max(abs(x),abs(y))>1 for x,y,_ in pts))

for d,n in [(13,37),(15,48),(17,57),(19,72),(21,85),(23,101)]:
    file=root/f"degree{d}/witness.json" if d<=15 else root/f"degree19/earlier/data/certificate_degree{d}.json"
    test(d,n,list(expand(file)),True)
for d,n,folder in [(15,44,"degree15"),(19,68,"degree19/earlier")]:
    with (root/folder/f"nodes{n}.csv").open() as f:
        reader=csv.reader(f)
        next(reader)
        test(d,n,[tuple(map(F,row)) for row in reader],False)
