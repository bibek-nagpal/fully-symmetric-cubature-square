from higher import make
from flint import nmod_mat, fmpz_mat
from time import time
def mons(ws,d):
    if not ws:
        yield ()
    else:
        for i in range(d//ws[0]+1):
            for z in mons(ws[1:],d-ws[0]*i):yield (i,)+z
def closure(case,limit,prime=1000003):
    vs,ps=make(5,case,([1,3,2] if case[0]=="2" else [2,3,1]))
    ws=[2 if str(v).startswith('y') else 1 for v in vs]
    def deg(m):return sum(a*b for a,b in zip(m,ws))
    idx=sorted(mons(ws,limit),key=lambda m:(deg(m),tuple(-i for i in m[::-1])),reverse=True)
    col={m:i for i,m in enumerate(idx)}
    def shift(m,j):return m[:j]+(m[j]+1,)+m[j+1:]
    def matrix(r,c):return nmod_mat(r,c,prime) if prime else fmpz_mat(r,c)
    n=len(idx)
    queue=matrix(len(ps),n)
    for i,p in enumerate(ps):
        for k,w in p.as_dict().items():queue[i,col[k]]=int(w)%prime if prime else int(w)
    processed=set()
    t=time()
    for step in range(50):
        if prime:M,r=queue.rref(inplace=True)
        else:M,den,r=queue.rref(inplace=True)
        queue=None
        leaders=[];j=0;todo=[]
        for i in range(r):
            while not M[i,j]:j+=1
            leaders.append(j)
            if j==n-1:
                print('unit',case,step);return True
            for l,w in enumerate(ws):
                if deg(idx[j])+w<=limit and (j,l) not in processed:
                    todo.append((i,l));processed.add((j,l))
        print(step,r,n,len(todo),min(deg(idx[j]) for j in leaders),round(time()-t,2))
        if not todo:return False
        queue=matrix(r+len(todo),n)
        for i in range(r):
            for j in range(leaders[i],n):
                if M[i,j]:queue[i,j]=M[i,j]
        for ii,(i,l) in enumerate(todo):
            for j in range(leaders[i],n):
                if M[i,j]:queue[r+ii,col[shift(idx[j],l)]]=M[i,j]
if __name__=='__main__':
    import sys as args
    closure(args.argv[1],int(args.argv[2]))

