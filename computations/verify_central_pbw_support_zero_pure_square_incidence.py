"""Identify the support-zero pure-square family with the Sklyanin component Sk.

This certificate compares all 256 tensor coefficients with the support-one
h=0 family and checks the smooth connecting line and the three-dimensional
diagonal action.  Global component descent is proved separately in the text.
"""

import sympy as sp

import verify_central_pbw_rank_six_tangent as base
from verify_central_pbw_bisymmetric import gamma
from verify_central_pbw_support_one_hzero_family import cyclic, gamma as old_gamma
from verify_central_pbw_support_zero_pure_square_family import word_classes


def compute():
    H = sp.symbols("H0:4")
    E, p, q = sp.symbols("E p q")
    coefficients = {}
    for word, kind in word_classes().items():
        if kind == 0:
            (letter,) = [i for i in range(4) if word.count(i) == 3]
            coefficients[word] = H[letter]
        elif kind in (1, 2):
            first, second = sorted(set(word))
            assert word.count(first) == word.count(second) == 2
            coefficients[word] = H[first]*H[second]*(E if kind == 2 else 1)
        else:
            coefficients[word] = {3: 1, 4: p, 5: q}[kind]
    pure = sp.Matrix([coefficients.get(word, 0) for word in base.WORDS])

    s, A, B, m, n = sp.symbols("s A B m n")
    old = (-s*cyclic((0, 0, 0, 3))-cyclic((0, 3, 3, 3))
           -A*cyclic((1, 1, 1, 2))-B*cyclic((1, 2, 2, 2)))
    for word in [(0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2), (0, 3, 2, 1)]:
        old += cyclic(word)
    old += (m+n)*cyclic((0, 1, 3, 2))+(m-n)*cyclic((0, 2, 3, 1))
    for coefficient, first, second in [(s*A, 0, 1), (s*B, 0, 2),
                                       (A, 1, 3), (B, 2, 3)]:
        old += coefficient*(cyclic((first, first, second, second))
                            +cyclic((first, second, first, second))/(2*m))
    substitution = {H[0]: s, H[3]: 1, H[1]: A, H[2]: B,
                    E: -1/m, p: -m-n, q: -m+n}
    assert (pure.subs(substitution, simultaneous=True)
            -gamma(-old_gamma(old))).applyfunc(sp.factor).is_zero_matrix

    T = sp.prod(H)
    first_equation = E*(p+q)-2
    second_equation = p*q+T*E**2-1-T
    old_equation = (1-m**2)*(m**2-s*A*B)+m**2*n**2
    assert sp.factor(first_equation.subs(substitution, simultaneous=True)) == 0
    assert sp.factor(second_equation.subs(substitution, simultaneous=True)
                     +old_equation/m**2) == 0

    # This entire line belongs to the smooth locus and joins the support-zero
    # point (r=0) to the support-one h=0 base (r=1).
    r = sp.symbols("r")
    line = {H[0]: 0, H[1]: 0, H[2]: 0, H[3]: r, E: 1, p: 1, q: 1}
    assert first_equation.subs(line) == second_equation.subs(line) == 0
    jacobian = sp.Matrix([first_equation, second_equation]).jacobian([E, q])
    assert jacobian.subs(line).det() == 2
    support_zero = base.potential([
        {((i+1) % 3, (i+2) % 3): 1,
         ((i+2) % 3, (i+1) % 3): 1} for i in range(3)
    ])
    support_one = base.potential([
        {((i+1) % 3, (i+2) % 3): 1,
         ((i+2) % 3, (i+1) % 3): 1, (3, 3): -int(i == 0)}
        for i in range(3)
    ])
    assert gamma(pure.subs(line).subs(r, 0)) == support_zero
    assert gamma(pure.subs(line).subs(r, 1)) == support_one

    # Full four-character notation keeps the normalized diagonal action
    # transparent.  All characters have sum zero, so the torus has rank three.
    pure_words = [(0, 0, 0, 3), (1, 1, 1, 2),
                  (1, 2, 2, 2), (0, 3, 3, 3)]
    characters = sp.Matrix([[word.count(i)-1 for i in range(4)]
                            for word in pure_words])
    assert characters.rank() == 3
    assert list(sum((characters.row(i) for i in range(4)), sp.zeros(1, 4))) == [0]*4
    for word, value in coefficients.items():
        polynomial = sp.Poly(value, *H)
        for powers, _ in polynomial.terms():
            actual = sum((powers[i]*characters.row(i) for i in range(4)),
                         sp.zeros(1, 4))
            expected = sp.Matrix([[word.count(i)-1 for i in range(4)]])
            assert actual == expected

    print("All 256 coefficients match the support-one h=0 family exactly.")
    print("H=(s,A,B,1), E=-1/m, p=-m-n, q=-m+n; coefficient equations agree.")
    print("The connecting line is smooth with E,q Jacobian determinant 2.")
    print("Its endpoints are exactly the support-zero and support-one raw traces.")
    print("The normalized three-dimensional diagonal action is verified coefficientwise.")


if __name__ == "__main__":
    compute()
