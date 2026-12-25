if not __debug__: raise RuntimeError("Disable Python optimization")
"""Integer adverse thresholds. All arguments are in shifted day units."""
import os, ctypes as c, numpy as np
from pathlib import Path
W82 = Path(__file__).resolve().parent
lib = c.CDLL(str(next(W82.glob('_direct*.so'))))
i, d, l = [np.ctypeslib.ndpointer(dtype=t, flags='C_CONTIGUOUS') for t in ('i', 'd', 'int64')]
lib.solve82.argtypes = [c.c_int] * 7 + [i, i, d, d, l, l, i, i]
lib.solve82.restype = c.c_int

def run(t, e, a, b, h, dir, p, low=0, high=None, cap=20000):
    if not __debug__:
        raise AssertionError('check failed at original line 9')
    t, e, a, b = map(np.asarray, (t, e, a, b))
    n = len(t)
    if not (t.shape == e.shape == a.shape == b.shape == (n,) and 2 <= n <= 2000):
        raise AssertionError('check failed at original line 11')
    if not all((x.dtype.kind in 'biuf' and np.isfinite(x).all() for x in (t, e, a, b))):
        raise AssertionError('check failed at original line 12')
    if not ((t >= 0).all() and (t == np.floor(t)).all() and (t <= 10 ** 7).all() and np.isin(e, [0, 1]).all()):
        raise AssertionError('check failed at original line 13')
    e = e.astype(bool)
    if not (t[e] > 0).all():
        raise AssertionError('check failed at original line 14')
    u = ~e & (t < h)
    m = int(u.sum())
    if not m <= 500:
        raise AssertionError('check failed at original line 15')
    if high is None:
        high = m + 1
    if not (dir in (-1, 1) and p in (-2, -1, 0, 1, 2) and (0 <= low <= high <= m + 1) and (0 < h <= 4000) and (0 < abs(cap) <= 100000)):
        raise AssertionError('check failed at original line 17')
    if not all((int(x) == x for x in (h, dir, p, low, high, cap))):
        raise AssertionError('check failed at original line 18')
    values = np.full(m + 1, -10 ** 14, dtype=np.int64)
    bounds = np.zeros_like(values)
    when = np.zeros((m + 1, m), 'i')
    count = np.zeros(2, 'i')
    if not lib.solve82(*map(int, (n, h, dir, p, cap, low, high)), np.minimum(h + 1, t).astype('i'), e.astype('i'), np.ascontiguousarray(a, 'd'), np.ascontiguousarray(b, 'd'), values, bounds, when.ravel(), count) == m:
        raise AssertionError('check failed at original line 20')
    if not np.all(values <= bounds):
        raise AssertionError('check failed at original line 21')

    def witness(k):
        z = np.where(e, t, np.maximum(t + 1, h + 1)).astype(float)
        z[u] = np.where(when[k] == 0, h + 1, when[k])
        if not ((z[e] == t[e]).all() and (z[~e] > t[~e]).all() and ((z[u] <= h).sum() == k)):
            raise AssertionError('check failed at original line 25')
        return z
    return (values, bounds, witness, count)

def first(x, cond):
    ids = np.flatnonzero(cond(x))
    return int(ids[0]) if len(ids) else len(x)
