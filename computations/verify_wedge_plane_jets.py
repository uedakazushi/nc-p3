"""Exact local checks for the plane section of the linear factors (Python 3, SymPy).

No parameter sampling. The projection argument and the (2,2,2,1) and reduced
cases are proved in sections/finite_section_multipliers.tex.
"""
from sympy import Matrix, Poly, expand, symbols
from sympy.utilities.iterables import partitions


def possible(sizes):
    # A direction either pairs equal lengths or has a single even length.
    # Its cost in the cubic is exactly half its total length.
    for p in range(len(sizes)):
        lengths = list(sizes)
        lengths[p] -= 1
        if any(lengths.count(j) % 2 for j in (1, 3, 5, 7)):
            return False
    return True


def check_partitions():
    cases = set()
    for part in partitions(7):
        sizes = tuple(sorted((i for i, m in part.items() for _ in range(m)), reverse=True))
        if possible(sizes):
            cases.add(sizes)
    print("Local lengths before incidence conditions:", sorted(cases))
    assert cases == {(1,)*7, (2,)+(1,)*5, (2,2,1,1,1), (2,2,2,1), (4,3), (7,)}


def check_four_three():
    x, y, z, s, t = symbols("x y z s t")
    c, d, f, g, h = symbols("c d f g h")
    alpha, beta, gamma, r, u = symbols("alpha beta gamma r u")
    a = x * (d*y**2 + c*x*z + g*x*y)
    b = y * (f*y**2 + c*x**2 + h*x*y)
    at_three = Poly(expand((b+s*a).subs(y, -s*z)), s)
    assert at_three.nth(1) == 0
    assert expand(at_three.nth(2) - (h*x*z**2 - g*x**2*z)) == 0
    root = -alpha*t*y - t**2*(beta*z+gamma*y) - t**3*(r*y+u*z)
    at_four = Poly((a+t*b).subs({g: 0, h: 0}).subs(x, root), t, y, z)
    obstruction = at_four.coeff_monomial(t**3*y*z**2)
    assert obstruction == 2*c*alpha*beta
    print("Length (4,3) obstruction:", obstruction)


def check_seven():
    x, y, z, t = symbols("x y z t")
    # x divides A and B mod x is a multiple of y^3.
    # Only initial forms are needed: higher terms strictly raise weight.
    for weight in range(3, 8):
        columns = []
        for k in (0, 1):
            for i in range(4):
                for j in range(4-i):
                    if not i and (not k or j != 3):
                        continue
                    if 3*i + 2*j + k != weight:
                        continue
                    term = x**i * y**j * z**(3-i-j) * t**k
                    columns.append(Poly(term.subs(x, -t*y-t**3*z), t, y, z))
        rows = sorted({m for col in columns for m in col.monoms() if m[0] < 7})
        mat = Matrix([[col.coeff_monomial(m) for col in columns] for m in rows])
        assert mat.rank() == len(columns)
        print("Weight and rank:", weight, mat.rank())


if __name__ == "__main__":
    check_partitions()
    check_four_three()
    check_seven()
