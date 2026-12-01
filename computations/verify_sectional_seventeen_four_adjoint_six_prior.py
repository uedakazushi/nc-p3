"""Numerical intersection checks for the six-value two-prior plane model."""

from itertools import product


def check_profiles():
    profiles = [(a, n) for a, n in product(range(2), range(7))
                if 2*n-2*a-1 == 3 and n % 2 == 1]
    assert profiles == [(1, 3)]
    assert [n for n in range(4) if n % 2] == [1, 3]
    assert [s for s in range(1, 4) if s % 2 == 1] == [1, 3]
    assert all(u >= 2 for u in range(5) if u > 2-u)
    assert [(i, j, k) for i, j, k in product(range(2, 7), repeat=3)
            if i+j+k == 6] == [(2, 2, 2)]


def check_plane_classes():
    # Basis (line, six total exceptional classes) in the plane presentation.
    def dot(x, y):
        return x[0]*y[0] - sum(a*b for a, b in zip(x[1:], y[1:]))

    ell = (1,) + (0,)*6
    p = (3,) + (-1,)*6
    other = tuple(2*a-b for a, b in zip(p, ell))
    assert dot(ell, ell) == dot(other, other) == 1
    assert dot(p, ell) == dot(p, other) == 3
    assert dot(ell, other) == 5
    for i in range(0, 6, 2):
        root = [0]*7
        root[i+1], root[i+2] = 1, -1
        assert dot(ell, root) == dot(other, root) == dot(p, root) == 0
    # For a free pair (m,m') the strict prior and terminal coefficients in h
    # are m-1 and m+m'-2, after the individual base coefficients are removed.
    assert [(m-1, m+mm-2) for m, mm in ((2, 2), (2, 0))] == [(1, 2), (1, 0)]


if __name__ == "__main__":
    check_profiles()
    check_plane_classes()
    print("PASS: six-value axis profiles, two complementary plane classes, double residual line")

"""Check the two cubic plane models and their common pair, in Picard coordinates."""

from itertools import product


def dot(x, y):
    return x[0]*y[0] - sum(a*b for a, b in zip(x[1:], y[1:]))


def main():
    p = (3,) + (-1,)*6
    line = (1,) + (0,)*6
    other = tuple(2*a-b for a, b in zip(p, line))
    assert dot(line, other) == 5 and dot(other, other) == 1
    assert [d for d in range(-3, 6) if d-1 >= 0 and d <= 3 and d % 2] == [1, 3]
    roots = [(0,) + tuple(int(i==2*k)-int(i==2*k+1) for i in range(6)) for k in range(3)]
    for j in range(3):
        ell = (1,) + tuple(-int(i//2==j) for i in range(6))
        assert (dot(ell, line), dot(ell, other), dot(ell, p), dot(ell, ell)) == (1,1,1,-1)
        for k in range(3):
            conics = [
                (2,) + mult for mult in product((0,-1), repeat=6)
                if sum(mult)==-5 and all(dot((2,)+mult, r)==int(i==k) for i,r in enumerate(roots))
            ]
            assert len(conics)==1
            c = conics[0]
            assert dot(c, other)==0 and dot(c, c)==-1 and dot(ell, c)==int(j==k)


if __name__ == "__main__":
    main()
    print("PASS: complementary cubic classes, three paired roots, common secant pair")
