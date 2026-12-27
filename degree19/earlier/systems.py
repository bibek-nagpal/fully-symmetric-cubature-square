from extend import *
from itertools import combinations
def minors(mat,k):
    I=list(combinations(range(mat.rows),k+1))
    for i,x in enumerate(I):
        for y in I[i:]:
            yield mat.extract(x,y).det()

