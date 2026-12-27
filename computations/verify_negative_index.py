"""Verify the two descent tables and the signs in the marked 2-torsion component Q_{4,2}."""
from itertools import combinations, product

import sympy as sp

from negative_descent import (PARAMS, PERM, _edge, _gram, _quartic_bases,
                              _quartic_values, quartic_coordinates)

h, alpha, R, Y, V = sp.symbols('h alpha R Y V')
a, b, c, d, _ = PARAMS
z = h*h
I = sp.eye(4)
P0 = I[[1, 0, 2, 3], :]
P1 = I[[0, 1, 3, 2], :]
H, J = sp.diag(-1, -1, 1, 1), sp.diag(1, -1, 1, -1)


def equal(x, y):
    diff = x-y
    if isinstance(diff, sp.MatrixBase):
        assert all(sp.cancel(t) == 0 for t in diff), diff
    else:
        assert sp.cancel(diff) == 0, diff


def projective(x, y=I):
    i = next(i for i, v in enumerate(y) if v)
    scalar = sp.cancel(x[i]/y[i])
    assert scalar != 0
    equal(x, scalar*y)
    return scalar


def action(name, x):
    return x.xreplace({'U': {h: 1/h}, 'Q': {Y: -Y}, 'T': {V: -V}}.get(name, {}))


def verify_upper():
    upper = {
        'U': (sp.diag(z, z, z, 1), PERM, sp.diag(1, 1, -1, -1/z),
              sp.diag(1, 1, -1, -1)*PERM),
        'Q': (P0, P1, P0, P1),
        'T': (sp.diag(1, 1, 1/h, h)*P1, sp.diag(1/h, h, 1, 1)*P0,
              sp.diag(1, 1, 1/h, h)*P1, sp.diag(h, 1/h, 1, 1)*P0),
    }
    frames = _quartic_bases(h, Y, V)
    assert all(sp.cancel(g.det()) != 0 for g in frames)
    values = a, b, c, d, z
    w = _gram(values)
    new = {'U': (a, c, b, d, 1/z), 'Q': (-d, -b, -c, -a, z),
           'T': (-a, -c/z, -z*b, -d, z)}
    vals = _quartic_values(h, R, Y, V)
    scaled = sp.Matrix([Y*V*x for x in vals[:4]]+[z])
    for name, row in upper.items():
        target = sp.Matrix(new[name]).xreplace(dict(zip(values, scaled)))
        equal(action(name, scaled), target)
        factor = -z if name == 'U' else 1
        equal(action(name, 1/z-1), factor*(1/z-1))
        equal(sp.kronecker_product(*row[:2])*w*sp.kronecker_product(*row[2:]).T,
              factor*_gram(new[name]))
        for i, matrix in enumerate(row):
            equal(action(name, matrix)*matrix, I)
            equal(matrix*frames[i], action(name, frames[i]))
            for other, row2 in upper.items():
                equal(action(name, row2[i])*matrix, action(other, matrix)*row2[i])
    print('upper: three tensor identities, four fixed bases and scalar normalization')


def verify_parameters():
    A = sp.Matrix([[a, b], [c, d]])
    C = sp.Matrix([[1, 1], [-z, -1]])
    moved = C*A*C.xreplace({h: 1/h}).T
    s = z+1/z
    m, xi = sp.factor(s+2), sp.factor(2-s)

    def chart(A):
        a0, b0, c0, d0 = A
        p = a0+d0
        return sp.Matrix([p, 2*p+(1+z)*(b0+c0/z), a0-d0, (1-z)*(b0-c0/z)])

    p, r, y, v = chart(A)
    equal(chart(moved), sp.Matrix([r, xi*p, v, xi*y]))
    equal(moved.det(), xi*A.det())
    a0, b0, c0, d0, _ = _quartic_values(h, R, Y, V)
    det = a0*d0-b0*c0
    equal(chart(sp.Matrix([[a0, b0], [c0, d0]])), sp.Matrix([1, R, Y, V]))
    equal(4*det, 1-(R-2)**2/m-Y**2-V**2/xi)
    # The five quotient functions in the projective chart.
    r0, t0 = sp.cancel(z*b0+c0), sp.cancel(z*b0-c0)
    x0, x1 = r0+1, r0+z
    N = sp.factor(4*z*det)
    w0, b1 = sp.factor((z*x0**2+x1**2)/N), sp.factor((z*Y**2+t0**2)/N)
    key = quartic_coordinates(h+1/h, R, Y**2, V**2)
    for x, y in zip(key, (s, x0*x1/N, (z-r0**2)/N, b1**2, (z+1)*w0*b1/z), strict=True):
        equal(sp.factor(x), sp.factor(y))
    # The two changes of sign on the intermediate quotient.
    t = R+xi/R
    rdiff, ysum = R-xi/R, Y+V/R
    n, ell = ysum**2, (Y-V/R)/(ysum*rdiff)
    bstar = t*t-4*xi
    equal(bstar, rdiff**2)
    for move, signs in [({Y: -Y, V: -V}, (-1, 1)),
                        ({R: xi/R, Y: V/R, V: xi*Y/R}, (1, -1))]:
        for x in [t, ell, det/R]:
            equal(x.xreplace(move), x)
        equal(ysum.xreplace(move), signs[0]*ysum)
        equal(rdiff.xreplace(move), signs[1]*rdiff)
    lhs = sp.factor(4*det/R)
    rhs = (4-t)/m-n*(t*(1+ell**2*rdiff**2)-2*ell*rdiff**2)/(4*xi)
    equal(lhs, sp.factor(rhs))
    u = sp.Symbol('u')
    a1, t1 = 4*u/(1+u*u), 4*(1-u*u)/(1+u*u)
    equal(t1**2+4*a1**2, 16)
    equal(2*a1/(4+t1), u)
    equal((4-t1)/(4*a1*a1), (1+u*u)/8)
    print('parameters: five quotient functions, intermediate field, determinant and residue')
    return moved/A.det()


def verify_lower(moved):
    def shift(k):
        return I[[i ^ k for i in range(4)], :]

    lower = {
        'U': (sp.diag(z, z, z, 1), PERM),
        'g': (sp.diag(1/h, 1/h, 1/z, 1)*PERM, sp.diag(1/h, h, 1, 1)*PERM),
        'B': (sp.diag(alpha/h, alpha/z, 1/h, 1)*shift(2),
              sp.diag(alpha/z, alpha/h, 1/z, 1/h)*shift(3)),
    }
    new = {'U': (a, c, b, d, 1/z), 'g': (d, c/z, z*b, a, z),
           'B': (*list(alpha**2*moved), z)}
    edge = _edge((a, b, c, d, z))
    rows = [0, 5, 1, 4, 2, 3]
    for name, row in lower.items():
        target = _edge(new[name])
        out = sp.kronecker_product(*row)*edge
        change = (target[rows, :].inv()*out[rows, :]).applyfunc(sp.cancel)
        assert sp.cancel(change.det()) != 0
        equal(out, target*change)
        for i, matrix in enumerate(row):
            factor = projective(action(name, matrix)*matrix)
            if name == 'B':
                equal(factor, alpha/h**(2+i))
            for flip in [H, J]:
                projective(flip*matrix, matrix*flip)
            for x, sign in [(h, {'U': I, 'g': H, 'B': J}[name]),
                            (alpha, H if name == 'B' else I)]:
                projective(matrix.xreplace({x: -x}), sign*matrix)
    for x, y in combinations(lower, 2):
        for f, g in zip(lower[x], lower[y], strict=True):
            projective(action(x, g)*f, action(y, f)*g)
    for sign in [H, J]:
        out = sp.kronecker_product(sign, sign)*edge
        equal(out, edge*edge[rows, :].inv()*out[rows, :])
    print('lower: three edge identities, two commuting projective tables and both signs')


def verify_quaternions():
    x, z0 = sp.diag(1, -1), sp.eye(2)[[1, 0], :]
    t = {p: sp.kronecker_product(x**p[1]*z0**p[0], x**p[3]*z0**p[2])
         for p in product(range(2), repeat=4)}
    assert sp.Matrix.hstack(*(A.reshape(16, 1) for A in t.values())).rank() == 16
    for p, q in product(t, repeat=2):
        r = tuple(i ^ j for i, j in zip(p, q))
        assert t[p]*t[q] == (-1)**(p[0]*q[1]+p[2]*q[3])*t[r]
    for p, A in t.items():
        for i, g in enumerate([sp.kronecker_product(x, sp.eye(2)),
                               sp.kronecker_product(z0, sp.eye(2)),
                               sp.kronecker_product(sp.eye(2), x),
                               sp.kronecker_product(sp.eye(2), z0)]):
            assert A*g == (-1)**p[i]*g*A
    print('quaternions: 256 products and 64 conjugations, dimension 16')


def verify():
    verify_upper()
    verify_lower(verify_parameters())
    verify_quaternions()


if __name__ == '__main__':
    verify()
