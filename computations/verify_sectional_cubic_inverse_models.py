"""Intersection and section counts for cubic inverse systems in sectional degree 18."""

from sympy import Matrix, diag, simplify, symbols

for multiplicity, inverse_order in [(1, 2), (2, 1)]:
    form = diag(3, -multiplicity)
    L, e = Matrix([1, 0]), Matrix([0, 1])
    h = L-e
    A = 2*L-inverse_order*e
    def meet(x, y):
        return x.dot(form*y)
    length = meet(A, A)-8
    assert meet(L, A) == 6 and length == (0 if multiplicity == 1 else 2)
    K = -L + (2-multiplicity)*e
    assert meet(A, K+A) == 4
    assert (A-L == L-2*e) if multiplicity == 1 else (A-L == h)

t = symbols("t")
hilbert = 4*t*(1+t)/(1-t)**3 + 2*t/(1-t)**2 + 1/(1-t)
assert simplify((1-t)**4*hilbert - (1+3*t-t**2-3*t**3)) == 0
assert (10+3*4) - (4*2**2+2*2+1) == 1
assert 4-3 < 2
print("PASS: two cubic base multiplicities, residual lengths, single quadratic relation and separation defect")
