"""Pointwise bounds on minimum hidden event counts. Research software."""
from dataclasses import dataclass
import numpy as np
from ._core import run, first

@dataclass(frozen=True)
class Result:
    status: str
    eligible: int
    lower: int | None
    upper: int | None
    witness_days: tuple | None
    witness_delta: float | None

def threshold(days, event, leader, rival, horizon, *, margin=0., loss=False, same_day=True):
    """First budget allowing rival minus leader > margin, or >= -margin if loss.
    None for upper means no crossing was constructed. Use status for exclusion.
    Witness dates are hypothetical and must be kept private.
    """
    if not isinstance(horizon,(int,np.integer)) or not 0<=horizon<=3999:
        raise ValueError("horizon must be an integer day from 0 to 3999")
    if margin not in (0,.01,.02) or type(loss)!=bool or type(same_day)!=bool:
        raise ValueError("margin must be 0, .01 or .02 and flags must be bool")
    x,e,a,b=map(np.asarray,(days,event,leader,rival))
    if not 2<=x.size<=2000 or any(y.shape!=(x.size,) or y.dtype.kind not in 'iufb'
          or not np.isfinite(y).all() for y in (x,e,a,b)):
        raise ValueError("expected four equal finite numeric vectors, length 2..2000")
    if not np.isin(e,[0,1]).all() or (x<0).any() or (x>9999999).any() or (x!=np.floor(x)).any():
        raise ValueError("expected nonnegative integer days <=9999999 and binary events")
    # Inspect original integer elements. NumPy promotion of a mixed sequence
    # or conversion to float64 can round 2**53 + 1 down to 2**53.
    for original in (leader, rival):
        for value in np.asarray(original, dtype=object).flat:
            if isinstance(value, (int, np.integer)) and abs(int(value)) > 2**53:
                raise ValueError("rescale extreme scores first")
    if any((np.abs(y)>2**53).any() for y in (a,b) if y.dtype.kind == 'f'):
        raise ValueError("rescale extreme scores first")
    e=e.astype(bool); h=int(horizon)+1
    t=x.astype(int)+(e if same_day else 1)
    m=int((~e & (t<h)).sum())
    if m>500: raise ValueError("more than 500 eligible withdrawals")
    known=t[e & (t<=h)]
    if not len(known) or not ((e & (t>known.min())) | (~e & (t>=known.min()))).any():
        return Result("unsupported",m,None,None,None,None)
    ix=np.lexsort((b,a,e,t))
    a,b=a.astype(float),b.astype(float)
    p=round(100*margin)*(-1 if loss else 1)
    values,bounds,witness,_=run(t[ix],e[ix],a[ix],b[ix],h,-1,p)
    ok=lambda v:v>=int(not loss)
    lo=first(bounds,ok);hi=first(values,ok)
    if lo>hi:raise RuntimeError("invalid bracket")
    if lo>m:return Result("impossible",m,None,None,None,None)
    if hi>m:return Result("open",m,lo,None,None,None)
    z=witness(hi)[np.argsort(ix)]
    total=n=0
    for i in np.flatnonzero(z<=h):
        js=z>z[i];n+=int(js.sum())
        def score(y):
            d=y[i]-y[js]
            return int((d>1e-8).sum())-int((d< -1e-8).sum())
        total+=score(b)-score(a)
    if n==0 or 100*total-2*p*n!=values[hi]:raise RuntimeError("witness failed")
    return Result("exact" if lo==hi else "bracket",m,lo,hi,tuple(map(int,z-1)),total/(2*n))
