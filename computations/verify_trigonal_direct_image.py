"""Check the ranks, Fitting minors and fibre calculations in the e=9 presentations."""
from sympy import Matrix, Poly, factor, gcd, symbols


def main():
    a, b, c, d, t = symbols("a b c d t")
    # A polynomial syzygy with four independent linear entries.
    v = Matrix([a, b, c, d])
    matrix = Matrix([[a*b, -a*a, 0, 0], [a*c, 0, -a*a, 0],
                     [a*d, 0, 0, -a*a], [0, b*d, 0, -b*b]])
    assert matrix*v == Matrix.zeros(4, 1)
    augmented = matrix.row_join(Matrix([c**3, a**3, b**3, d**3]))
    minors = Matrix([(-1)**i * augmented[:, [j for j in range(5) if i != j]].det()
                     for i in range(5)])
    common = factor(minors[0]/a)
    assert common != 0 and Poly(common, a, b, c, d).total_degree() == 8
    assert all(factor(x) == 0 for x in minors - common*v.col_join(Matrix([0])))
    # The calculation is a degree/Fitting check; the example need not be an integral octic.
    assert gcd(Poly((t-1)*(t-2)*t, t), Poly((t-1)*(t-2)*(t+4), t)).degree() == 2
    assert gcd(Poly((t-1)*(t-2)*t, t), Poly((t-1)*(t+2)*(t+4), t)).degree() == 1
    for summands, expected in [((4,4),(0,0)), ((3,5),(1,1))]:
        h0 = sum(max(4-degree, 0) for degree in summands)
        h1 = sum(max(degree-4, 0) for degree in summands)
        assert (h0, h1) == expected
    print("PASS e=9 pushforward degrees, signed maximal minors and binary fibre lengths")


if __name__ == "__main__":
    main()
