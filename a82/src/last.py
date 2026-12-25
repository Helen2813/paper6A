if not __debug__: raise RuntimeError("Disable Python optimization")
from study import *
from tight import *
liblast = c.CDLL(str(W82 / 'last.so'))
liblast.subsets82.argtypes = dll.tight82.argtypes + [i, c.c_int]
liblast.subsets82.restype = c.c_int

def subs(t, e, a, b, h, dir, p, k, cut=1):
    m = int(sum(~e & (t < h)))
    r = np.zeros(4, 'int64')
    z = np.zeros((2500, k), 'i')
    if not liblast.subsets82(len(t), int(h), dir, p, 300000, k, 0, cut, np.minimum(h + 1, t).astype('i'), e.astype('i'), np.ascontiguousarray(a, 'd'), np.ascontiguousarray(b, 'd'), r, z.ravel(), len(z)) == m:
        raise AssertionError('check failed at original line 6')
    if k == 40:
        print('upper bound, visited nodes, cap, retained', r, flush=True)
    if not (r[0] < 2 ** 62 and r[2] == 0):
        raise AssertionError('check failed at original line 8')
    return np.sort(z[:r[3]], axis=1)

def lastdata():
    rec, _ = next(((a, b) for a, b in jobs() if a[:4] == ('blca', 'clin_vs_RNA', 1095, 'conservative')))
    co, pt, q, clock, t, e, a, b, h, ipcw, nom, cert, l, u = rec
    t, e, a, b = g.canonical(t, e, a, b)
    if not sign(ipcw) == 1:
        raise AssertionError('check failed at original line 14')
    return (t, e, a, b, h, -1, 2, 40)

def dual(t, e, a, b, h, dir, p, k, chosen, iterations=6):
    h = int(h)
    t = t.astype(int)
    ids = np.flatnonzero(~e & (t < h))
    j = ids[chosen]
    if not (len(j) == len(set(j)) == k and k <= 50):
        raise AssertionError('check failed at original line 20')

    def s(x):
        z = x[:, None] - x
        return (z > 1e-08).astype(np.int64) - (z < -1e-08).astype(np.int64)
    W = dir * 100 * (s(a) - s(b))
    F = e & (t <= h)
    z = np.where(F, t, h + 1)
    order = z[:, None] < z
    M = W[order].sum()
    den = int(order.sum()) + k * (len(t) - int(sum(F)) - k) + k * (k - 1) // 2
    off = int(M - 2 * p * den)
    days = np.arange(1, h + 1)
    G = W[j][:, ~F].sum(1)[:, None] + W[j][:, F] @ (1 + np.sign(t[F, None] - days)) + 2 * p * np.bincount(t[F], minlength=h + 1)[1:]
    mask = days <= t[j, None]
    if not not mask[:, -1].any():
        raise AssertionError('check failed at original line 31')
    R = W[j][:, j]
    scale = 1024
    H = G * scale
    msg = np.zeros((k, k, h), np.int64)
    for i in range(k):
        for l in range(i):
            msg[i, l].fill(max(abs(R[i, l]), 2 * p) * scale)
    H += msg.sum(1)

    def send(v, l, w):
        x = np.where(mask[l], -10 ** 13, v)
        return np.maximum.reduce([x + 2 * p * scale, np.r_[-10 ** 13, np.maximum.accumulate(x[:-1]) - w * scale], np.r_[np.maximum.accumulate(x[:0:-1])[::-1] + w * scale, -10 ** 13]])

    def ub():
        return off + int(np.where(mask, -10 ** 13, H).max(1).sum()) // scale
    best = ub()
    for rep in range(iterations):
        for i in range(k) if rep % 2 == 0 else reversed(range(k)):
            for l in range(k):
                if i == l:
                    continue
                slack = H[l, ~mask[l]].max() - H[l]
                m1 = send(-msg[l, i] - slack, l, R[i, l])
                m2 = send(-m1, i, R[l, i])
                H[i] += m1 - msg[i, l]
                H[l] += m2 - msg[l, i]
                msg[i, l] = m1
                msg[l, i] = m2
        best = min(best, ub())
        if best <= 0:
            break
    for sweep in range(56):
        if ub() <= 0:
            break
        for i in range(k):
            for l in range(i):
                a1 = H[i] - msg[i, l]
                a2 = H[l] - msg[l, i]
                m1 = (send(a2, l, R[i, l]) - a1 + 1) // 2
                m2 = (send(a1, i, R[l, i]) - a2 + 1) // 2
                msg[i, l] = m1
                msg[l, i] = m2
                H[i] = a1 + m1
                H[l] = a2 + m2
        best = min(best, ub())
    if not np.array_equal(H, G * scale + msg.sum(1)):
        raise AssertionError('check failed at original line 66')
    for i in range(k):
        for l in range(i):
            if not np.all((msg[i, l] >= send(-msg[l, i], l, R[i, l]))[~mask[i]]):
                raise AssertionError('check failed at original line 69')
    allowed = ~mask.copy()
    for _ in range(10):
        top = np.where(allowed, H, -10 ** 13).max(1)
        budget = off * scale + top.sum() - scale
        gaps = top[:, None] - H
        old = allowed.sum()
        allowed &= gaps <= budget
        for i in range(k):
            if not allowed.any(1).all():
                return dict(no_dates=True, excluded=True)
            ix = np.flatnonzero(allowed[i])
            cost = gaps[i, ix].copy()
            for j in range(k):
                if j == i:
                    continue
                V = np.where(allowed[j], gaps[j] + msg[j, i], 10 ** 14)
                prior = np.r_[10 ** 14, np.minimum.accumulate(V[:-1])]
                later = np.r_[np.minimum.accumulate(V[:0:-1])[::-1], 10 ** 14]
                loss = msg[i, j, ix] + np.minimum.reduce([V[ix] - 2 * p * scale, prior[ix] + R[i, j] * scale, later[ix] - R[i, j] * scale])
                if not (loss >= 0).all():
                    raise AssertionError('check failed at original line 89')
                cost += loss
            allowed[i, ix[cost > budget]] = False
        if allowed.sum() == old:
            break
        if not allowed.any(1).all():
            return dict(no_dates=True, excluded=True)
    if not np.all(allowed.any(1)):
        raise AssertionError('check failed at original line 94')
    lo = allowed.argmax(1)
    hi = h - 1 - allowed[:, ::-1].argmax(1)
    active = max((int(((lo <= q) & (q <= hi)).sum()) for q in range(h)))
    value, stats = dp(G, R, 2 * p, allowed)
    return dict(dual_upper=ub(), remaining_dates=int(allowed.sum()), max_active=active, retained_max=int(off + value), excluded=bool(off + value <= 0), transitions=int(stats[0]), max_states=int(stats[1]))
sweep = c.CDLL(str(W82 / 'sweep.so'))
sweep.sweep82.argtypes = [c.c_int] * 3 + [l, l, i, l]
sweep.sweep82.restype = c.c_int64

def dp(G, R, tie, allowed):
    k, h = G.shape
    stats = np.zeros(2, 'int64')
    if not (R.shape == (k, k) and k <= 50 and (h <= 4000) and np.array_equal(R, -R.T) and (allowed.shape == G.shape) and allowed.any(1).all()):
        raise AssertionError('check failed at original line 104')
    v = sweep.sweep82(k, h, tie, np.ascontiguousarray(G, 'int64'), np.ascontiguousarray(R, 'int64'), np.ascontiguousarray(allowed, 'i'), stats)
    if not v > -(1 << 59):
        raise AssertionError('check failed at original line 106')
    return (v, stats)

def main():
    import json
    args = lastdata()
    sets = subs(*args)
    ans = [dual(*args, ch) for ch in sets]
    print(ans)
    (W82 / 'last.json').write_text(json.dumps(dict(remaining=len(sets), checks=ans, excluded=all((v['excluded'] for v in ans)))) + '\n')
if __name__ == '__main__':
    main()
