"""Level two, nodal cubic and relative Picard lattice of the exceptional line.

All polynomial identities use symbolic parameters. The intersection matrix
uses the nine exceptional curves of the resolved double cover of P1 x P1.
"""

from itertools import combinations

import sympy as sp

x, q, d, z = sp.symbols('x q d z')


def sextic(x, q):
    return (x**3-1)*(q-x*x)*(1+q*x)


def model():
    a, b = -(1+q**3)/2, q/2
    r = -(x+q**2)/(q*x+1)
    f = (r**2-2*b)*(a*r**3-12*b*b*r*r+6*a*b*r+8*b**3-2*a*a)
    assert sp.cancel((q*x+1)**6*f+(q**3-1)**4*sextic(x, q)/2) == 0
    assert sp.cancel(-(r+q**2)/(q*r+1)-x) == 0
    assert sp.expand(q*q*x-x*x+q*(1-x**3)-(q-x*x)*(1+q*x)) == 0
    assert sp.expand((1-x**3)**2+4*x**3-(1+x**3)**2) == 0
    polynomial = x**3-6*b*x-2*a
    assert sp.expand(sp.resultant(z**3-1, x+z+q*z*z, z)-polynomial) == 0
    return (sp.factor(1728*8*b**3/(8*b**3-a*a)),
            sp.factor(sp.discriminant(sextic(x, q), x)))


def section(d, q):
    return sp.sqrt(2)*d*d*(q-d*d)


def descent():
    assert sp.cancel(q*q*x**6*sextic(1/x, 1/q)-sextic(x, q)) == 0
    assert sp.rem(sp.cancel(sextic(z*x, z*z*q)-z*z*sextic(x, q)), z**3-1, z) == 0
    assert sp.rem(section(d, q)**2-sextic(d, q), d**3+1, d) == 0
    assert sp.rem(section(d*z, z*z*q)-z*section(d, q), z**3-1, z) == 0
    difference = sp.cancel(section(1/d, 1/q)-section(d, q)/(q*d**3))
    assert sp.rem(sp.fraction(difference)[0], d**3+1, d) == 0
    return True


def picard():
    """Project the three sections orthogonally away from the trivial lattice."""
    labels = ['O', 'F']+['R'+str(i) for i in range(9)]+['P'+str(i) for i in range(3)]
    matrix = sp.zeros(14)

    def pair(a, b, n=1):
        i, j = labels.index(a), labels.index(b)
        matrix[i, j] = matrix[j, i] = n

    for i in range(9):
        pair('R'+str(i), 'R'+str(i), -2)
    for h in ['O', 'P0', 'P1', 'P2']:
        pair(h, h, -1)
        pair(h, 'F')
    pair('O', 'R0')
    pair('O', 'R1')
    for i in range(3):
        pair('P'+str(i), 'R'+str(i+2))
    l, r = matrix[:11, :11], matrix[:11, 11:]
    projected = r.T*l.inv()*r-matrix[11:, 11:]
    assert abs(matrix.det()) == abs(l.det())*projected.det()
    return abs(l.det()), abs(matrix.det()), projected


def cycles():
    """Six letters: three flexes, V, B+, B-. Use B- for complementary rows."""
    def arc(i, j):
        v = [int(m in (i, j)) for m in range(6)]
        return sp.Matrix([(v[k]+v[5]) % 2 for k in range(4)])

    v = [arc(i, 3) for i in range(3)]
    r, t = arc(0, 4), arc(5, 3)
    gram = sp.ones(4)-sp.eye(4)
    assert (r.T*gram*t)[0] % 2 == 0
    delta = ((v[1].T*gram*r)[0]*r+(v[1].T*gram*t)[0]*t) % 2
    assert delta == t
    m = sp.Matrix.hstack(*v, delta)
    assert m.T*gram*m % 2 == gram
    points = [arc(i, j) for i, j in combinations(range(4), 2)]+[arc(4, 5)]
    return len({tuple(a) for a in points}), int(m.det()) % 2


if __name__ == '__main__':
    print('Level and discriminant', model())
    print('Descent of the three sections', descent())
    a, b, h = picard()
    print('Absolute determinants', a, b)
    print('Positive intersection form', h.tolist())
    print('Nonzero fixed torsion, binary determinant', cycles())
