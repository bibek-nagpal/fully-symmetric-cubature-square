from close import closure
from systems import sys,groebner,QQ
from tight import tight
from existence import verify
from itertools import product
from concurrent.futures import ProcessPoolExecutor
cases=['2440','4240','2341','3241','1350','3150','3340']
def prove(code):
    if code=='3340':
        assert closure(code,6)
    else:
        v,P=sys(*map(int,code))
        basis=groebner(P,*v,domain=QQ,order='grevlex')
        assert len(basis)==1 and basis.polys[0].is_one
    return code
def coverage():
    for a,b,g,c in product(range(15),range(15),range(8),range(2)):
        if c+4*(a+b+2*g)>56:continue
        if c+a+b+g<9 or min(a,b)+g<6 or g<4:continue
        if c+a+b+g==9 and ((c and a+b>=2) or (a>=2 and b>=2)):continue
        assert any(all(x<=y for x,y in zip((a,b,g,c),map(int,z))) for z in cases),(a,b,g,c)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    coverage()
    with ProcessPoolExecutor(max_workers=2) as pool:
        long_run=pool.submit(prove,'3340')
        jobs=[pool.submit(prove,c) for c in cases[:-1]]
        tight(4)
        assert verify(17)==57
        for job in jobs+[long_run]:print('proved',job.result(),flush=True)
    print('Degree 17 verified')
