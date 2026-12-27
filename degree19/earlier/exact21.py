from trial21 import closure
from concurrent.futures import ProcessPoolExecutor
def run(case):
    assert closure(case,5,0)
    return case
if __name__=='__main__':
    with ProcessPoolExecutor(max_workers=2) as pool:
        for case in pool.map(run,['2371','3271']):print(case,'verified')
