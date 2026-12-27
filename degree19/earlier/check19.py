from bounds import candidates, test, run, verify

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    for alpha,beta in [(0,0),(1,0),(0,1)]:
        test(4,alpha,beta)
    run()
    assert verify(19)==72
    cases=sorted(t for t in candidates(19) if t[0]<68)
    assert cases==[(64,3,3,5,0),(65,1,3,6,1),(65,2,2,6,1),(65,3,1,6,1),(65,3,3,5,1)]
    print('Remaining below 68',cases)
