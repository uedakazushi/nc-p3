"""The curves of the odd iterates on the intersections of QC with CP and Q_{4,2}."""
import sympy as sp
from ore_iterates import trace

K = sp.Symbol("K")


def ratios(central):
    out = []
    for n in (3, 5):
        t = trace(n, K)
        value = ((t+1)*(K+2)/((t+2)*(K+1)) if central else (t+2)/(K+2))
        out.append(sp.factor(value))
    return out


def profiles(central):
    r, s = ratios(central)
    a, b = r.as_numer_denom()
    c, d = s.as_numer_denom()
    f = [b*d, a*d, c*b]
    assert sp.gcd_list(f) == 1
    degree = max(sp.degree(x, K) for x in f)
    profiles = []
    for x in f:
        mult = [e for h, e in sp.factor_list(x, K)[1] for i in range(sp.degree(h, K))]
        if sp.degree(x, K) < degree:
            mult.append(degree-sp.degree(x, K))
        profiles.append(sorted(mult, reverse=True))
    return degree, profiles


def critical(central):
    r, s = ratios(central)
    point = 1+sp.I if central else sp.Rational(1, 2)
    values = [sp.simplify(f.subs(K, point)) for f in [r, s, r.diff(K), s.diff(K)]]
    assert values[-1] == 0 and all(a != 0 for a in values[:3])
    assert all(not a.has(sp.zoo, sp.nan) for a in values)
    return values


if __name__ == "__main__":
    for central in (True, False):
        print("central" if central else "negative", ratios(central))
        print("degree and zeros", profiles(central), "critical data", critical(central))
