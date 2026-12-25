"""Independent, direct pair-count checks for A71. NumPy only.

Higher score predicts earlier failure. A pair counts iff the first event is
strictly earlier than the other time and on or before q. A risk-score
difference within 1e-8, inclusive, gets half credit. All deltas are A minus B.
The checks do not use the A70 solver, any trained model, or latent times
unless a specific completed vector was supplied to direct().
"""
from math import fsum, nan
import numpy as np


def _arrays(t, A, B, q):
    t, A, B = (np.asarray(x, dtype=np.float64) for x in (t, A, B))
    if t.ndim != 1 or t.shape != A.shape or t.shape != B.shape:
        raise ValueError("Expected three aligned vectors")
    if not all(np.isfinite(x).all() for x in (t, A, B)) or not np.isfinite(q):
        raise ValueError("Expected finite data")
    if q < 0 or (t < 0).any():
        raise ValueError("Negative time")
    return t, A, B


def _signed_sum(score, case, later):
    with np.errstate(over="ignore"):
        diff = score[case] - score[later]
    return int(np.count_nonzero(diff > 1e-8) - np.count_nonzero(diff < -1e-8))


def direct(y, A, B, q):
    """Return (empirical truncated C difference, raw pairs) for complete times."""
    y, A, B = _arrays(y, A, B, q)
    top2 = count = 0
    for i in np.flatnonzero(y <= q):
        later = np.flatnonzero(y > y[i])
        top2 += _signed_sum(A, i, later) - _signed_sum(B, i, later)
        count += len(later)
    return (top2 / (2 * count) if count else nan), count


def ipcw(t, event, A, B, q):
    """Return (product IPCW delta, squared-left IPCW delta, raw pairs).

    Deaths precede withdrawals on the same day in the reverse KM. Among
    survivors of day d, the censor KM multiplies by n(Y>d)/(n(Y>=d)-D_d).
    Under strict Y_i<Y_j, observation of case i requires C_i>=d whereas
    j must have C_j>d. Product weights use 1/(G(d-) G(d)), squared-left
    weights use 1/G(d-)^2. Y_j=d observations are excluded in both even
    if a same-day withdrawal is known to survive the day. No clipping or
    external censor fit. A zero raw denominator gives two NaNs and count 0.
    A horizon support rule, if desired, must be checked separately.
    """
    t, A, B = _arrays(t, A, B, q)
    event = np.asarray(event)
    if event.shape != t.shape or not np.logical_or(event == 0, event == 1).all():
        raise ValueError("Expected one binary status per observation")
    event = event.astype(bool)
    g = 1.0
    count = 0
    rows = []
    for day in np.unique(t[t <= q]):
        same = t == day
        cases = np.flatnonzero(same & event)
        later = np.flatnonzero(t > day)
        if not len(later):
            break
        withdrew = int(same.sum()) - len(cases)
        after = g * len(later) / (len(later) + withdrew)
        if len(cases):
            top2 = sum(_signed_sum(A, i, later) - _signed_sum(B, i, later)
                       for i in cases)
            pairs = len(cases) * len(later)
            count += pairs
            rows.append((top2, pairs, g * after, g * g))
        g = after
    if not count:
        return nan, nan, 0
    def ratio(j):
        return fsum(r[0] / r[j] for r in rows) / (2 * fsum(r[1] / r[j] for r in rows))
    return ratio(2), ratio(3), count


if __name__ == "__main__":
    # Two positive contributions on day 1 and one negative on day 2.
    # Day-1 KM drops from 1 to 2/3. The two conventions give opposite signs.
    t = [1, 1, 2, 3]
    event = [1, 0, 1, 0]
    A, B = [3, 0, 1, 2], [1, 0, 3, 2]
    np.testing.assert_allclose(ipcw(t, event, A, B, 2), [1/7, -1/17, 3], atol=1e-14)
    assert ipcw(t, event, A, B, 1) == (1.0, 1.0, 2)
    assert direct([1, 1, 2], [3, 2, 1], [1, 2, 3], 1) == (1.0, 2)
    assert direct([1, 2], [1e-8, 0], [1, 0], 1) == (-0.5, 1)
    assert direct([1, 2], [np.nextafter(1e-8, np.inf), 0], [1, 0], 1) == (0.0, 1)
    assert np.isnan(direct([1, 1], [0, 0], [1, 1], 1)[0])
    assert np.isnan(ipcw(t, [0]*4, A, B, 3)[:2]).all()
    print("Toy pair-count checks passed")
