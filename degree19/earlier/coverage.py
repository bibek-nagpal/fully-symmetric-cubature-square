from bounds import candidates
if not __debug__:raise RuntimeError('Enable assertions')
for n,minimum in [(21,80),(23,88)]:
    rows=sorted(candidates(n))
    assert rows[0][0]==minimum
    if n==23:
        low=[(k,f'{a}{b}{g}{c}') for k,a,b,g,c in rows if k<92]
        assert low==[(88,'3380'),(88,'4470'),(89,'1391'),(89,'2291'),(89,'3191'),(89,'3381'),(89,'4471')]
    print(n,rows)
