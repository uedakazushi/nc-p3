"""Finite test of a Walsh cut for a specified gerbe class.

Input consists of lattice data, not equations of a surface. The caller supplies
an even ambient lattice G, the *primitive* full Picard lattice by columns,
a polarization h of square 4 and the contracted A1 or A3 chains (coordinates
in Picard basis), and any integral lift b from the smooth open (ambient
coordinates). The K3 and geometric hypotheses are as in the theorem.
"""

from fractions import Fraction
from itertools import product
from math import isqrt

from sympy import Matrix, diag, eye


def picard_residue(basis, target, modulus):
    """Solve basis*x = target mod 2 or 4 with full column rank mod 2."""
    n, k = basis.shape
    a = [[int(t) % modulus for t in row] for row in basis.row_join(target).tolist()]
    for j in range(k):
        pivot = next((i for i in range(j, n) if a[i][j] % 2), None)
        if pivot is None:
            raise ValueError("Picard basis must be primitive at two")
        a[j], a[pivot] = a[pivot], a[j]
        a[j] = [v*pow(a[j][j], -1, modulus) % modulus for v in a[j]]
        for i in range(n):
            if i != j and a[i][j]:
                a[i] = [(x-a[i][j]*y) % modulus for x, y in zip(a[i], a[j])]
    if any(row[k] for row in a[k:]):
        return None
    return tuple(row[k] for row in a[:k])


def shell(gram, h, degree, square, modulus=1, residue=None):
    """All vectors of given degree and square in one congruence class."""
    col = gram*h
    assert h.dot(col) == 4
    lower, diag_form = (col*col.T/2-gram).LDLdecomposition(hermitian=False)
    n = len(h)
    weights = [Fraction(z) for z in diag_form.diagonal()]
    assert all(z > 0 for z in weights)
    upper = [[Fraction(t) for t in row] for row in lower.T.tolist()]
    x = [0]*n
    if residue is None:
        residue = [0]*n

    def extend(i, left):
        if i < 0:
            if not left and col.dot(Matrix(x)) == degree:
                assert Matrix(x).dot(gram*Matrix(x)) == square
                yield tuple(x)
            return
        # Solve (den*x_i + num)^2 <= den^2 * left / weight by integers.
        shift = sum((upper[i][j]*x[j] for j in range(i+1, n)), Fraction())
        den, num = shift.denominator, shift.numerator
        radius = isqrt(int(den*den*left/weights[i]))
        lo = -((radius+num)//den)
        hi = (radius-num)//den
        for x[i] in range(lo+(residue[i]-lo) % modulus, hi+1, modulus):
            yield from extend(i-1, left-weights[i]*(x[i]+shift)**2)

    yield from extend(n-1, Fraction(degree**2, 2)-square)


def local_lift(g, basis, chains, b):
    """Solve each chain independently, returning a single Weyl representative."""
    b = Matrix(b)
    for chain in chains:
        m = len(chain)+1
        assert m in (2, 4)
        roots = basis*Matrix.hstack(*(Matrix(v) for v in chain))
        cartan = roots.T*g*roots
        assert all(cartan[i, j] == (-2 if i == j else int(abs(i-j) == 1))
                   for i in range(m-1) for j in range(m-1))
        target = roots.T*g*b
        for x in product(range(4), repeat=m-1):
            if all((t+4//m) % 4 == 0 for t in target+cartan*Matrix(x)):
                b = b + roots*Matrix(x)
                break
        else:
            return None
    return b


def obstructions(g, basis, h, chains, b):
    """Return the list of failed tests. An empty list means acceptance."""
    b = local_lift(g, basis, chains, b)
    if b is None:
        return ["local"]
    h = Matrix(h)
    H = basis*h
    gram = basis.T*g*basis
    assert H.dot(g*H) == 4
    if b.dot(g*b) % 8 != 6 or H.dot(g*b) % 4 != 2:
        return ["global"]
    failures = []
    for d in (1, 2):
        for vec in shell(gram, h, d, 0):
            if d == 1 or b.dot(g*basis*Matrix(vec)) % 2 == 0:
                failures.append(("pencil", d, vec))
    rows = (("I", 4, 2, (-2, -10, -18, -26)),
            ("II", 2, 0, (-2, -6)), ("III", 2, 2, (-2,)),
            ("IV", 2, 2, (-6,)))
    for i in range(4):
        x = i*H-b
        for label, modulus, degree, squares in rows:
            res = picard_residue(basis, -x, modulus)
            if res is None:
                continue
            for square in squares:
                for vec in shell(gram, h, degree, square, modulus, res):
                    a = basis*Matrix(vec)
                    if label == "IV":
                        c = (a+x)/2
                        if c.dot(g*c) % 4 != 2:
                            continue
                    failures.append((label, i, vec))
    return failures


def short_examples():
    """Smooth examples, all four forbidden rows and the allowed short case."""
    hyp = Matrix([[0, 1], [1, 0]])
    g = diag(hyp, hyp, hyp)
    e, f, u, v, w, z = eye(6).columnspace()
    h = e+2*f
    for n in (1, 5, 9, 13):
        a = e+u-n*v
        yield f"I.{n}", obstructions(g, Matrix.hstack(h, a), (1, 0), [], a)
    a = u-v
    yield "II", obstructions(g, Matrix.hstack(h, a), (1, 0), [[(0, 1)]], a+2*f+2*w)
    a = e+u-v
    yield "III", obstructions(g, Matrix.hstack(h, a), (1, 0), [], a+2*w)
    a = e+u-3*v
    for tag, b in (("IV", a+2*v+2*(w-z)), ("allowed", a+2*v)):
        yield tag, obstructions(g, Matrix.hstack(h, a), (1, 0), [], b)


if __name__ == "__main__":
    for tag, failures in short_examples():
        print(tag, failures)
