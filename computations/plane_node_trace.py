"""Fixed point sums of iterates and the cross ratios on two skew lines."""
from math import prod
from plane_node_degree import P, WEIGHTS, fiber


def index_trace():
    return (4 + sum(1-pow(w, -1, P) for w in WEIGHTS)) % P


def iterate_trace(ring, u, n):
    z = ring.gen()
    f = prod(z-x for x in u)
    num, den = z, ring.one()
    for _ in range(n):
        x, y = num**2, den**2
        num = -f[4]*x**2 - f[2]*x*y - f[0]*y**2
        den = f[5]*x**2 + f[3]*x*y + f[1]*y**2
    h = (z*den-num).monic()
    assert h.degree() == 4**n+1 and h.is_squarefree()
    multiplier = (num.derivative()-z*den.derivative())*den.inverse_mod(h) % h
    return ((multiplier*h.derivative()) % h)[4**n]


def branch_pair(ring, u):
    """Q(z)=z^2 and R(w)=-N(w)/D(w). The sign does not affect chi."""
    z = ring.gen()
    f = prod(z-x for x in u)
    a, b, c = -f[4], -f[2], -f[0]
    d, e, k = f[5], f[3], f[1]

    def chi(x, y, z):
        return y**2/(y**2-4*x*z)

    # Numerator of the derivative and discriminant of the fibers.
    return (chi(a*e-b*d, 2*(a*k-c*d), b*k-c*e),
            chi(e**2-4*d*k, 4*(a*k+c*d)-2*b*e, b**2-4*a*c))


def verify():
    ring, points = fiber()
    t = index_trace()
    sums = []
    for n in (1, 2, 3):
        values = {iterate_trace(ring, u, n) for u in points}
        assert len(values) == 1
        sums.append(int(values.pop()))
        assert sums[-1] == (t**n-4**n) % P
    branch_products = {prod(branch_pair(ring, u)) for u in points}
    assert len(branch_products) == 1
    result = int(branch_products.pop())
    assert result == (t*pow(16, -1, P))**2 % P
    return t, sums, result


if __name__ == "__main__":
    print("trace, multiplier sums, product of branch invariants", verify())
