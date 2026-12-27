from concurrent.futures import ProcessPoolExecutor
from exclude64 import exclude
from pair import pair
from checklast import test
import subprocess,sys
from pathlib import Path
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    subprocess.run([sys.executable,'check19.py'],cwd=Path(__file__).resolve().parent/'earlier',check=True)
    with ProcessPoolExecutor(max_workers=2) as pool:
        a=pool.submit(exclude)
        b=pool.submit(test,0)
        c=pool.submit(pair,0)
        d=pool.submit(pair,1)
        a.result();b.result()
        f,g=c.result(),d.result()
        assert f.degree()==g.degree()==15 and f.is_sqf and g.is_sqf and f.gcd(g).degree()==0
        print('1361, 3161 and 2261 excluded')
    print('All five new exclusions passed')
