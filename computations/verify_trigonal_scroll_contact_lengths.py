"""Old-scroll section degrees and exact local lengths, including nonreduced contacts."""

import sympy as sp


def local_length(generators, u, v):
    basis = sp.groebner(generators, u, v, order="grlex", domain=sp.QQ)
    if list(basis) == [1]:
        return 0
    monomials = [p.LM(order=basis.order).exponents for p in basis.polys]
    cap_u = min(i for i,j in monomials if j == 0)
    cap_v = min(j for i,j in monomials if i == 0)
    return sum(not any(i <= a and j <= b for i,j in monomials)
               for a in range(cap_u) for b in range(cap_v))


def local_tests():
    u, v = sp.symbols("u v")
    count = 0
    for k in range(1, 8):
        g1, g2 = v-u**2, u**k
        for j in range(1, 5):
            for a, b in [(v-u**2, u**j), (u**j, v), (v, u**j), (u**j, 1)]:
                base = local_length([a, b*g1, b*g2], u, v)
                residual = local_length([a, b], u, v)
                overlap = local_length([a, g1, g2], u, v)
                assert base == residual+overlap
                count += 1
    return count


def global_tests():
    # Test the seven-contact bound in the ambient scroll, without imposing a window.
    s, t = sp.symbols("s t")
    a, b, c = s**3+t**3, s**2*t, s**4+2*s*t**3-3*t**4
    coords = [s*a, s*b, t*a, t*b, c]
    matrix = sp.Matrix([[coords[i] for i in (0, 2, 3)], [coords[i] for i in (1, 3, 4)]])
    assert sp.Matrix([[sp.Poly(w,s,t).coeff_monomial(s**j*t**(4-j)) for j in range(5)]
                      for w in coords]).rank() == 5
    minors = [matrix[:, indices].det() for indices in ((0,1),(0,2),(1,2))]
    contact = sp.gcd_list(minors)
    assert sp.Poly(contact, s, t).total_degree() == 7
    assert sp.gcd_list([contact.diff(s), contact.diff(t)]) == 1

    def intersection(x, y):
        return -x[0]*y[0]+x[0]*y[1]+x[1]*y[0]

    h, p = (3,4), (1,2)
    base = intersection(h,h)-2*intersection(h,p)+3*intersection(p,p)
    assert base == 10
    for curve, expected in [((1,3),12), ((2,2),9)]:
        assert base+intersection((1,0),curve)+intersection(curve,curve)-5 == expected


if __name__ == "__main__":
    global_tests()
    print(f"PASS: both containment obstructions, seven simple ambient contacts and {local_tests()} local length identities")
