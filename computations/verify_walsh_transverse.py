"""Exact checks for the Walsh transverse orbits and degree-two pencils."""
from itertools import combinations_with_replacement, product
from sympy import Matrix, Rational, ones, zeros


def check():
    forms = {}
    transverse = []
    for m in range(2, 5):
        # Equivariant two-variable Koszul complex. For m=2 both edges count.
        lap = zeros(m)
        for i in range(m):
            lap[i, i] += 2
            for step in (-1, 1):
                lap[i, (i+step) % m] -= 1
        assert lap.nullspace() == [ones(m, 1)]
        if 4 % m == 0:
            transverse.append((m, 4//m))
        cartan = lap[1:, 1:]
        assert cartan.det() == m
        weights = Matrix([list(range(1, m))])
        assert all(x % m == 0 for x in weights * cartan)
        inv = cartan.inv()
        assert all(x > 0 for x in inv)
        assert min(inv.diagonal()) >= Rational(1, 2)
        # Adding a column of Cartan preserves the norm modulo 2.
        # m times every lattice vector is in the column lattice.
        assert all(x.is_Integer for x in m*inv)
        for entries in product(range(m), repeat=m-1):
            v = Matrix(entries)
            j = (weights*v)[0] % m
            norm = (v.T*inv*v)[0]
            assert (norm-j*(m-j)/m) % 2 == 0
        # For norm <=1, a nonnegative integral vector is zero or a unit.
        for i in range(m-1):
            forms[m, i+1] = inv[i, i]
    assert transverse == [(2, 2), (4, 1)]
    pencils = [a for r in (1, 2) for a in combinations_with_replacement(forms, r)
               if sum(forms[i] for i in a) == 1]
    assert set(pencils) == {((2, 1), (2, 1)), ((4, 2),)}
    assert all(2*j % m == 0 for a in pencils for m, j in a)
    print("PASS", transverse, pencils, forms)


if __name__ == '__main__':
    check()
