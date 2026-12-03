"""Rational Taylor coefficients for the marked planes of the five-frame edge."""
from itertools import combinations_with_replacement

import numpy as np
from flint import fmpq, fmpq_mat

from verify_five_frame_contact_first import MON, fmat, jacobian, markers, nodes, subset


def bilinear(tensor, x, y):
    return np.array([x @ matrix @ y for matrix in tensor], dtype=object)


def mark_jet(tensor, direction, x, y, test_nodes, inverse_jacobian, order):
    """Lift one normalized point pair and evaluate its plane through degree order."""
    xs, ys = [x], [y]
    values = []
    for n in range(1, order+1):
        # Subtract every known coefficient of (T+tD)(x(t),y(t)). The only
        # unknown terms involve x_n or y_n and use the fixed marked Jacobian.
        known = sum(bilinear(direction, xs[j], ys[n-1-j]) for j in range(n))
        for j in range(1, n):
            known += bilinear(tensor, xs[j], ys[n-j])
        lift = -(inverse_jacobian @ known)
        dx = np.full(4, fmpq(0), dtype=object)
        dy = dx.copy()
        dx[markers(x)], dy[markers(y)] = lift[:3], lift[3:]
        xs.append(dx)
        ys.append(dy)
        coefficients = np.array([dx @ a + xs[n-1] @ b for a, b in zip(tensor, direction)])
        values.append(test_nodes @ coefficients.T)
    return values


def taylor_coefficients(values, polynomial, degree):
    """Coefficients of F(values+h) homogeneous of the requested degree in h."""
    words = list(combinations_with_replacement(range(6), degree))
    column = {word: i for i, word in enumerate(words)}
    table = np.zeros((len(values), len(words)), dtype=object)
    from itertools import combinations
    for scalar, monomial in zip(polynomial, MON):
        if not scalar:
            continue
        for chosen in combinations(range(4), degree):
            target = tuple(monomial[j] for j in chosen)
            remaining = [monomial[j] for j in range(4) if j not in chosen]
            table[:, column[target]] += scalar*values[:, remaining].prod(axis=1)
    return words, table


class MarkedTaylor:
    def __init__(self, base):
        self.base = base
        self.marks = [(x, y, nodes(y), np.array(jacobian(base.T, x, y).inv().tolist(), dtype=object))
                      for x,y in base.marks]
        _, self.gradient = taylor_coefficients(base.values, base.F, 1)
        self.pairs, self.quadratic_terms = taylor_coefficients(base.values, base.F, 2)
        self.triples, self.cubic_terms = taylor_coefficients(base.values, base.F, 3)
        derivatives = np.zeros((len(base.values),6,len(MON)), dtype=np.int64)
        for index, monomial in enumerate(MON):
            for pos, variable in enumerate(monomial):
                rest = list(monomial[:pos]+monomial[pos+1:])
                derivatives[:,variable,index] += base.values[:,rest].prod(axis=1)
        self.monomial_gradients = fmat(derivatives.reshape(-1,len(MON)))

    def jets(self, direction, order):
        pieces = [mark_jet(self.base.T, direction, *mark, order) for mark in self.marks]
        return [np.vstack([piece[j] for piece in pieces]) for j in range(order)]

    def quadratic(self, direction):
        first, second = self.jets(direction, 2)
        value = (self.gradient*second).sum(axis=1)
        for k, (i,j) in enumerate(self.pairs):
            value += self.quadratic_terms[:,k]*first[:,i]*first[:,j]
        return value, first

    def cubic(self, direction, correction_gradient):
        first,second,third = self.jets(direction, 3)
        value = (self.gradient*third+correction_gradient*first).sum(axis=1)
        for k, (i,j) in enumerate(self.pairs):
            value += self.quadratic_terms[:,k]*(first[:,i]*second[:,j] + first[:,j]*second[:,i])
        for k, (i,j,l) in enumerate(self.triples):
            value += self.cubic_terms[:,k]*first[:,i]*first[:,j]*first[:,l]
        return value

    def quartic_correction(self, raw):
        """Solve the pivot equations and return the residual on all 300 nodes."""
        base = self.base
        coeff = -base.pivot_inverse*subset(raw, base.rows, range(raw.ncols()))
        return coeff, raw+base.image*coeff

    def correction_gradients(self, coeff):
        normalized = fmpq_mat(len(MON), coeff.ncols())
        for i, column in enumerate(self.base.cols):
            for j in range(coeff.ncols()):
                normalized[column,j] = coeff[i,j]
        gradients = self.monomial_gradients*normalized
        return np.array(gradients.tolist(), dtype=object).reshape(-1,6,coeff.ncols())
