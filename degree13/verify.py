from three import g3
from two import two
from witness import witness

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O. Assertions are required.')
    g3()
    two()
    witness()
    print('All degree-13 checks passed.')
