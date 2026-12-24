"""Stable digons and quadrangles. None denotes the point at infinity.

All inputs are rational. The marked points themselves need not split:
their squares and the product on the chart of finite points suffice.
"""
from fractions import Fraction as F
from typing import NamedTuple


class Polygon(NamedTuple):
    alpha2: F
    a2: F | None
    b2: F | None
    product: F | None
    ratio: F | None
    period: int
    collisions: int


def _rational(x):
    if not isinstance(x,(int,F)):
        raise ValueError("expected an exact rational")
    return F(x)


def _polygon(alpha2,a2,b2,t,h):
    collisions = (int(a2==alpha2)+int(b2==alpha2)) * (1 if alpha2 else 2)
    period = 1 if not alpha2 or a2 is None or b2==1 else 2
    return Polygon(alpha2,a2,b2,t,h,period,collisions)


def polygon(d,m,n):
    """The two slopes are m=mu/tau, n=c/b. The quadrangle has m=infinity."""
    d = _rational(d)
    if d in (0,-1):
        raise ValueError("excluded multiplicative parameter")
    m = None if m is None else _rational(m)
    n = None if n is None else _rational(n)
    u = (n-d**3/n)/d if n else None
    if m==u:
        raise ValueError("the points on the harmonic line must be distinct")
    unit = -4*d
    alpha2 = (d-1)**2/unit
    a2 = m*m/unit if m is not None else None
    b2 = u*u/unit if u is not None else None
    t = m*u/unit if m is not None and u is not None else None
    h = None if m is None or u==0 else (F(0) if u is None else m/u)
    return _polygon(alpha2,a2,b2,t,h)


def ratio_chart(alpha2,h,t):
    """Two elliptic curves, their order-four markings and the last point."""
    alpha2,h,t = map(_rational,(alpha2,h,t))
    if alpha2 in (0,1) or h in (0,1,-1) or not t:
        raise ValueError("outside the two-elliptic-curve chart")
    return _polygon(alpha2,h*t,t/h,t,h)


def square_at_point(h,t):
    """The quadratic lift to the elliptic K3 fiber over h."""
    h,t = map(_rational,(h,t))
    if h in (0,1,-1):
        raise ValueError("singular fiber")
    return t*(t-h)*(t-1/h)
