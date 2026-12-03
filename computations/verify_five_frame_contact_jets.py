"""Quadratic and cubic common contact-quartic obstructions at the five-frame.

All matrix and polynomial identities are checked over Q. The six coordinates
refer to the skew tangent complement returned by first_order().
"""
from itertools import combinations, combinations_with_replacement

import numpy as np
import sympy as sp
from flint import fmpq_mat

from verify_five_frame_contact_first import first_order, fmat, nullspace, pivotcols, subset
from verify_five_frame_contact_taylor import MarkedTaylor

PAIRS = tuple(combinations(range(6),2))
TRIPLES = tuple(combinations(range(6),3))


def quadratic_corrections(taylor, single_jets):
    directions = taylor.base.D
    singles = [value for value, first in single_jets]
    coefficients = list(singles)
    for i,j in PAIRS:
        value, _ = taylor.quadratic(directions[i]+directions[j])
        coefficients.append(value-singles[i]-singles[j])
    correction, residual = taylor.quartic_correction(fmat(np.array(coefficients).T))
    assert residual == fmpq_mat(300,21) and correction.rank() == 21
    return taylor.correction_gradients(correction)


def cubic_coefficients(taylor, gradients):
    # For a skew first variation v the two orientations replace t by +/-t.
    # The normalized linear quartic correction is zero, and the same even
    # correction solves degree two on both sides. The cubic mismatch is odd.
    def evaluate(coords):
        direction = sum(c*d for c,d in zip(coords,taylor.base.D) if c)
        monomials = [c*c for c in coords]+[coords[i]*coords[j] for i,j in PAIRS]
        return taylor.cubic(direction, gradients @ np.array(monomials,dtype=object))

    units = np.eye(6,dtype=int)
    singles = [evaluate(e) for e in units]
    plus = {(i,j):evaluate(units[i]+units[j]) for i,j in PAIRS}
    coefficients = list(singles)
    for i,j in PAIRS:
        minus = evaluate(units[i]-units[j])
        coefficients.extend(((plus[i,j]-minus)/2-singles[j], (plus[i,j]+minus)/2-singles[i]))
    for i,j,k in TRIPLES:
        value = evaluate(units[i]+units[j]+units[k])
        coefficients.append(value-plus[i,j]-plus[i,k]-plus[j,k]+singles[i]+singles[j]+singles[k])
    return fmat(np.array(coefficients).T)


class EdgeCorrections:
    def __init__(self, base):
        self.symmetric = []
        skew = []
        for m in range(6):
            for i,j in combinations_with_replacement(range(4),2):
                direction = np.zeros_like(base.T)
                direction[m,i,j] = direction[m,j,i] = 1
                self.symmetric.append(direction)
                if i != j:
                    anti = direction.copy()
                    anti[m,j,i] = -1
                    skew.append(anti.ravel())
        skew_basis = fmat(np.array(skew).T)
        action = base.actions*skew_basis
        cols = pivotcols(action)
        assert len(cols) == 15
        self.image = subset(action,range(action.nrows()),cols)
        self.rows = pivotcols(self.image.transpose())
        self.inverse = subset(self.image,self.rows,range(15)).inv()
        tangents = skew_basis*nullspace(action)
        self.skew_tangents = np.array(tangents.transpose().tolist(),dtype=object).reshape(21,6,4,4)

    def odd_residual(self, raw):
        # Skew third-order edge correction is arbitrary. The common third-
        # order quartic and symmetric edge correction contribute diagonal pairs.
        change = self.inverse*subset(raw,self.rows,range(raw.ncols()))
        return raw-self.image*change


def verify_cubic_factor(residual):
    rows = pivotcols(residual.transpose())
    assert len(rows) == 6
    x = sp.symbols('x:6')
    monomials = ([v**3 for v in x]
                 +[v for i,j in PAIRS for v in (x[i]**2*x[j],x[i]*x[j]**2)]
                 +[x[i]*x[j]*x[k] for i,j,k in TRIPLES])
    exponents = [sp.Poly(m,*x).monoms()[0] for m in monomials]
    polynomials = []
    for row in rows:
        coeff = {m:sp.Rational(str(residual[row,j])) for j,m in enumerate(exponents) if residual[row,j]}
        polynomials.append(sp.Poly.from_dict(coeff,x,domain=sp.QQ))
    common = polynomials[0]
    for polynomial in polynomials[1:]:
        common = sp.gcd(common,polynomial)
    assert common.total_degree() == 2
    hessian = sp.hessian(common.as_expr(),x)
    assert hessian.det() == -sp.Rational(49,36)
    quotients = [polynomial.exquo(common).as_expr() for polynomial in polynomials]
    assert sp.Matrix([[u.coeff(v) for v in x] for u in quotients]).rank() == 6
    return common.as_expr()


def verify_mixed(taylor, edge, single_jets):
    # Changing the chosen second-order edge lift adds a symmetric vector s
    # and a skew tangent b. Their effects on the third residual have opposite
    # parity. Include the first normalized quartic variation accompanying s.
    symmetric = edge.symmetric
    skew = edge.skew_tangents
    actions = taylor.base.actions*fmat(np.array([s.ravel() for s in symmetric]).T)
    correction, normal = taylor.quartic_correction(actions)
    assert normal == fmpq_mat(300,60)
    grad = taylor.correction_gradients(correction)
    symmetric_q = [taylor.quadratic(s)[0] for s in symmetric]
    skew_q = [taylor.quadratic(b)[0] for b in skew]
    odd, even = [], []
    for d,(q,first) in zip(taylor.base.D,single_jets):
        for i,s in enumerate(symmetric):
            value,_ = taylor.quadratic(d+s)
            odd.append(value-q-symmetric_q[i]+(grad[:,:,i]*first).sum(axis=1))
        for i,b in enumerate(skew):
            value,_ = taylor.quadratic(d+b)
            even.append(value-q-skew_q[i])
    odd = fmat(np.array(odd).T)
    even = fmat(np.array(even).T)
    assert odd.rank() == 15 and edge.odd_residual(odd) == fmpq_mat(300,360)
    _, even_residual = taylor.quartic_correction(even)
    assert even.rank() == 60 and even_residual == fmpq_mat(300,126)


def verify_higher(base):
    taylor = MarkedTaylor(base)
    single_jets = [taylor.quadratic(d) for d in base.D]
    assert all(not np.any((taylor.gradient*first).sum(axis=1)) for _,first in single_jets)
    gradients = quadratic_corrections(taylor,single_jets)
    edge = EdgeCorrections(base)
    raw = cubic_coefficients(taylor,gradients)
    assert raw.rank() == 20
    common = verify_cubic_factor(edge.odd_residual(raw))
    verify_mixed(taylor,edge,single_jets)
    print('PASS over Q: quadratic residual rank 0, cubic residual rank 6; mixed residuals vanish.')
    print('Common cubic factor (Hessian determinant -49/36):',common)
    return common


if __name__ == '__main__':
    verify_higher(first_order())
