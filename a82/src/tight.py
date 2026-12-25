if not __debug__: raise RuntimeError("Disable Python optimization")
from cross import *
dll = c.CDLL(str(W82 / 'tight.so'))
dll.tight82.argtypes = [c.c_int] * 8 + [i, i, d, d, l]
dll.tight82.restype = c.c_int

def test82(t, e, a, b, h, dir, p, k, mode, cut, cap):
    m = int(sum(~e & (t < h)))
    if not (0 <= k <= m <= 500 and 2 <= len(t) <= 2000 and (h <= 4000) and (a.shape == b.shape == e.shape == t.shape) and (abs(dir) == 1) and (abs(p) <= 2)):
        raise AssertionError('check failed at original line 6')
    if not (e.dtype == bool and (t[e] > 0).all() and (t >= 0).all() and (t == np.floor(t)).all()):
        raise AssertionError('check failed at original line 7')
    r = np.zeros(3, np.int64)
    if not dll.tight82(*map(int, (len(t), h, dir, p, cap, k, mode, cut)), np.minimum(h + 1, t).astype('i'), e.astype('i'), np.ascontiguousarray(a, 'd'), np.ascontiguousarray(b, 'd'), r) == m:
        raise AssertionError('check failed at original line 9')
    return tuple(map(int, r))
