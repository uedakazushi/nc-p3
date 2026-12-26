"""Identities for the three conic pencils and the marked edge in the triangular limit."""
import sympy as sp
from itertools import product, combinations


def even_signed_basis():
    # Work in coordinates doubled relative to the four orthonormal directions.
    units = sp.eye(4).columnspace()
    active = [units[0]+units[1], units[0]-units[1], units[2]+units[3], units[2]-units[3]]
    weights = [tuple(2*s*e) for e in units for s in (1, -1)]
    even, odd = [], []
    for signs in product((1, -1), repeat=4):
        (even if sp.prod(signs) == 1 else odd).append(signs)
    classes = (weights, even, odd)
    ordered = (0, 1, 2, 3)  # P+, P-, Q-, Q+
    for i, j in combinations(ordered, 2):
        lift = tuple(active[i]+active[j])
        matching_type = 0 if i//2 == j//2 else 1 if j-i == 2 else 2
        assert lift in classes[matching_type]
    # Full automorphisms act on the three cosets; count the images of the even one.
    counts = [0, 0, 0]
    from itertools import permutations
    for p in permutations(ordered):
        h = tuple(active[p[0]]+active[p[2]])
        counts[next(i for i, c in enumerate(classes) if h in c)] += 1
    return tuple(counts)


def discriminant():
    X, Y, Z, W, t = sp.symbols("X Y Z W t")
    matrix = sp.Matrix([[1,t/2,-Y/2], [t/2,1,-Z/2], [-Y/2,-Z/2,t*t-X*t+W]])
    p = t**4-X*t**3+(W-4)*t**2+(4*X-Y*Z)*t+Y**2+Z**2-4*W
    assert sp.expand(p+4*matrix.det()) == 0
    assert sp.expand(p.subs(t, 2)-(Y-Z)**2) == 0
    assert sp.expand(p.subs(t, -2)-(Y+Z)**2) == 0
    return p


def spin_sums():
    # Distinct rational examples plus vanishing factors and repeated roots.
    for entries in [(2,3,5,7), (1,1,1,1), (sp.I,sp.I,2,2), (1, sp.I, 3, sp.Rational(1,3))]:
        roots = list(map(sp.sympify, entries))
        u = [x*x for x in roots]
        traces = [x+1/x for x in u]
        B, C = 0, 0
        for signs in product((-1,1), repeat=4):
            v = sp.prod(x**e for x, e in zip(roots, signs))
            if sp.prod(signs) == 1:
                B += v
            else:
                C += v
        k = 4+sum(x*y for x, y in combinations(traces, 2))
        p = discriminant().subs(dict(X=sum(traces), Y=B, Z=C, W=k))
        assert sp.expand(p-sp.prod(sp.Symbol("t")-x for x in traces)) == 0
        assert sp.expand(B**2-C**2-sp.prod(x-1/x for x in u)) == 0


def specialization():
    t, a, b, u, v, Y, Z, l, n = sp.symbols("t a b u v Y Z l n")
    residual = t*(u*u+v*v) - 2*u*u+2*v*v-2*a*u-2*b*v-t*t+l*t+n
    first = residual.subs({u:(Z-Y)/2, v:sp.I*(Y+Z)/2})
    B = a-sp.I*b
    C = -a-sp.I*b
    limiting = t**2+Y**2+Z**2+t*Y*Z-l*t-B*Y-C*Z-n
    assert sp.expand(first+limiting) == 0
    assert sp.expand(B**2-C**2+4*sp.I*a*b) == 0
    p = discriminant().subs(dict(X=l,Y=B,Z=C,W=-n))
    assert sp.expand(p-((t*t-4)*(t*t-l*t-n)+a*a*(t+2)+b*b*(t-2))) == 0
    # The chosen isotropic direction is on Y=0, not the opposite matching Z=0.
    assert sp.simplify(-(u+sp.I*v).subs({u:1, v:sp.I})) == 0
    assert (u-sp.I*v).subs({u:1, v:sp.I}) == 2


if __name__ == "__main__":
    print("matchings", even_signed_basis())
    print("quartic", discriminant())
    spin_sums()
    specialization()
    print("four spin identities and marked degeneration checked")
