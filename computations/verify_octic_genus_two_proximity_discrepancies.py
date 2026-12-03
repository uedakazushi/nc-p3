"""Exact divisor identities for the two genus-two rows and a plane-pencil check."""
from itertools import combinations
from math import comb

import sympy as sp


def cubic_ruling():
    # Basis of total transforms A,E0,Ed,Ea,Ea',Eb (or Ea'').
    A, E0, Ed, Ea, Ep, Eb = [sp.eye(6).col(i) for i in range(6)]
    intersection = sp.diag(1, -1, -1, -1, -1, -1)
    def pair(u, v):
        return (u.T*intersection*v)[0]
    H = 4*A-E0-2*Ed-Ea-Ep-Eb
    N = -A-E0+3*Ed+Ea+Ep+Eb
    assert pair(H, N) == 4

    # L contains successive a,a'; M contains the isolated b.
    L = A-Ed-Ea-Ep
    M = A-E0-Ed-Eb
    T = Ea-Ep
    assert [pair(H, c) for c in (L, M, T)] == [0, 0, 0]
    assert [pair(u, v) for u, v in combinations((L, M, T), 2)] == [0, 0, 0]
    assert N+2*L+M-T == 2*(A-E0-Ea)

    # L contains a and b but misses a'.
    second_line = A-Ed-Ea-Eb
    assert pair(second_line, T) == 1
    assert N+2*second_line+T == A-E0-Eb+Ed

    # For successive a,a',a'', solve the component inequalities exactly.
    last = Ep-Eb
    assert [pair(L, T), pair(L, last), pair(T, last)] == [0, 1, 1]
    assert N+2*L+last == A-E0-Ea+Ed
    assert N+3*L+T+2*last == 2*A-E0-Ea-Ep-Eb
    choices = []
    # 2n-4 <= t2 <= 2n/3, t1 between 2t2-n and t2/2.
    for n in (2, 3):
        for t2 in range(2*n-4, 2*n//3+1):
            for t1 in range(2*t2-n, t2//2+1):
                z = N+n*L+t1*T+t2*last
                assert min(pair(z, c) for c in (L, T, last)) >= 0
                if n == 2 and (z[4] != 0 or z[5] < 0 or -z[3] > 1):
                    continue
                choices.append((n, t1, t2))
    assert choices == [(2, 0, 1), (3, 1, 2)]


def conic_ruling():
    x, y = sp.symbols("x y")
    terms = [(a, n-a) for n in range(6) for a in range(n+1)]
    rows = []
    for px, py, order in [(0, 0, 3), (1, 0, 2)] + [(i, 1, 2) for i in range(4)]:
        for n in range(order):
            for i in range(n+1):
                j = n-i
                rows.append([comb(a, i)*comb(b, j)*px**(a-i)*py**(b-j)
                             if a >= i and b >= j else 0 for a, b in terms])
    # Vanishing on the whole four-centre line y=1.
    rows.extend([[int(a == i) for a, _ in terms] for i in range(6)])
    conditions = sp.Matrix(rows)
    divisor = (y-1)**2*y**2
    generators = sp.Matrix([[sp.Poly(divisor*v, x, y).coeff_monomial(x**a*y**b)
                             for a, b in terms] for v in (x, y)]).T
    assert len(terms)-conditions.rank() == generators.rank() == 2
    assert conditions*generators == sp.zeros(conditions.rows, 2)


def multiple_contractions():
    A, E0, Ed, E1, E2, E3, E4 = (sp.eye(7).col(i) for i in range(7))
    exceptional = E1+E2+E3+E4
    hyperplane = 5*A-3*E0-2*Ed-exceptional
    form = sp.diag(1, -1, -1, -1, -1, -1, -1)
    common = A-E0-Ed
    first = A-E0-E1-E2
    second = A-E0-E3-E4
    mixed = A-Ed-E1-E3-E4
    for extra in (second, mixed):
        curves = sp.Matrix.hstack(common, first, extra)
        assert hyperplane.T*form*curves == sp.zeros(1, 3)
        assert curves.T*form*curves == sp.diag(-1, -2, -2 if extra == second else -3)
        for b in range(3):
            for c in range(3-b):
                for e in range(3-b-c):
                    a = 2-b-c-e
                    divisor = exceptional-e*common+(1-b)*first+(1-c)*extra
                    if extra == second:
                        assert divisor == a*(A-E0)+b*(E1+E2)+c*(E3+E4)+e*Ed
                    else:
                        assert list(divisor[:4]) == [a, b+e-1, c+e-1, b+c-1]
                    assert (divisor.T*form*hyperplane)[0] == 4


if __name__ == "__main__":
    cubic_ruling()
    conic_ruling()
    multiple_contractions()
    print("PASS: all free-chain divisor identities, terminal integer possibilities, "
          "and the collinear quintic pencil = fixed quartic times all ruling lines.")
