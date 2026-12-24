"""Checks for the period-four K3 cut criterion in sections/walsh_lattice_*.

The lattice test assumes an integral b on the K3 lattice extending the specified
class on the smooth locus, the period and geometric assumptions in the text.
No sheaf calculation or test of the reconstruction theorem is claimed here.
"""

from functools import lru_cache
from itertools import product
from math import isqrt

from sympy import Matrix, diag, eye


def pencils(gram, h, degree):
    """List all isotropic classes of fixed h-degree on the resolution."""
    gram, h = Matrix(gram), Matrix(h)
    assert gram.is_symmetric() and h.dot(gram*h) == 4 and degree > 0
    # Reflect the negative sign on h-perp to give a positive definite form.
    col = gram*h
    form = col*col.T/2 - gram
    assert form.is_positive_definite
    inverse = form.inv()
    bounds = [isqrt(int(inverse[i, i]*degree**2/2)) for i in range(len(h))]
    for coords in product(*(range(-n, n+1) for n in bounds)):
        c = Matrix(coords)
        if col.dot(c) == degree and c.dot(gram*c) == 0:
            yield tuple(coords)


def obstructions(gram, h, chains, b_intersections, b_square):
    """Test congruences and low-degree pencils for the given lift.

    The chains consist of integer vectors in the basis of gram. The pairings
    with b and its square include the contribution from outside this lattice.
    """
    b = Matrix(b_intersections)
    failures = []
    if b_square % 8 != 6 or b.dot(Matrix(h)) % 4 != 2:
        failures.append("global")
    for pos, chain in enumerate(chains):
        m = len(chain) + 1
        assert m in (2, 4)
        if any((b.dot(Matrix(d)) + 4//m) % 4 for d in chain):
            failures.append(("local", pos))
    for d in (1, 2):
        for c in pencils(gram, h, d):
            if d == 1 or b.dot(Matrix(c)) % 2 == 0:
                failures.append(("isotropic", d, c))
    return failures


def examples():
    """Embedded A1 and A3 examples, plus the smooth two-ruling check."""
    hyperbolic = Matrix([[0, 1], [1, 0]])
    g = diag(hyperbolic, hyperbolic, hyperbolic, -eye(8))
    e, f, u, v, w, z, *roots = eye(14).columnspace()
    h = e + 2*f
    a3 = [roots[i] - roots[i+1] for i in range(3)]
    cases = [
        ("A1", [u-v], 2*f - 2*v + w + 3*z, z),
        ("A3", a3, 2*f + u + 2*v + 3*roots[0] + 2*roots[1] + roots[2], v),
    ]
    for name, chain, b, witness in cases:
        basis = Matrix.hstack(h, *chain)
        gram = basis.T*g*basis
        assert basis.T*g*witness == Matrix.zeros(basis.cols, 1)
        assert witness.dot(g*b) == 1
        h_coords, *local = eye(basis.cols).columnspace()
        dual = -b if name == "A1" else -b + 2*(chain[0]+chain[1])
        for lift in (b, b+h, dual):
            assert not obstructions(gram, h_coords, [local], basis.T*g*lift,
                                    lift.dot(g*lift))
        yield name, b.dot(g*b), tuple(basis.T*g*b), 20-basis.cols
    for pair in ((1, 1), (0, 2)):
        yield "rulings", pair, obstructions(2*hyperbolic, [1, 1], [], pair, 6)


def bound(rank, degree):
    """Upper bound for s of a stable factor, including the parity correction."""
    d = abs(degree)
    square = 2*(d*d//8)
    if d in (1, 3, 5):
        square = min(square, 2*d-6 if d != 1 else -2)
    s = (2+square)//(2*rank)
    if rank == 1 and d == 2:
        s -= s % 2
    return s


@lru_cache(None)
def factors(rank, degree):
    """Nonnegative degree and weakly decreasing slope, including all ties."""
    if not rank:
        return ((),) if not degree else ()
    result = []
    for r in range(1, rank+1):
        for d in range(degree+1):
            for tail in factors(rank-r, degree-d):
                if not tail or tail[0][1]*r <= d*tail[0][0]:
                    result.append(((r, d),) + tail)
    return tuple(result)


def check_bounds():
    # Universal extensions have only negative slopes. To bound s it suffices
    # to consider ranks up to four here, since all larger ranks can be
    # truncated to four in each factor with the same nonpositive bound.
    for r, d in product(range(1, 5), range(1, 5)):
        if r == 1 and d > 2:
            continue
        for parts in factors(r, d):
            if all(k for _, k in parts):
                assert sum(bound(a, k) for a, k in parts) <= int(d == 4)
    # The two forbidden nonsplit extensions have no factors of slope
    # equal to that of the target.
    for r, d, numerator, denominator in ((2, 4, 4, 1), (4, 8, 8, 3)):
        for parts in factors(r, d):
            if all(k*denominator < a*numerator for a, k in parts):
                assert sum(bound(a, k) for a, k in parts) < 4
    # A stable subobject of the kernel has negative degree. Test all
    # refinements, starting from the factor closest to zero.
    feasible = set()
    for a, degree in product(range(1, 4), range(4, 9)):
        for image in factors(a, degree):
            if any(k*3 > 8*r for r, k in image):
                continue
            for kernel in factors(6-a, degree):
                r, d = kernel[-1]
                if d < 3 or (r >= 2 and d < 4) or (r, d) == (2, 4):
                    continue
                if sum(bound(j, k) for j, k in image+kernel) >= 6:
                    feasible.add((image, kernel))
    assert feasible == {(((3, 8),), ((3, 8),))}
    return sorted(feasible)


if __name__ == "__main__":
    for row in examples():
        print(*row)
    for r in range(1, 5):
        print("rank", r, [bound(r, k) for k in range(9)])
    print("image and kernel", check_bounds())
