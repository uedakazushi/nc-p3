"""Recognize the septic AS component from six rational relations.

Uses one linear syzygy and one quadratic extension. No input regularity,
mark, or smoothness assumption. Rejection only excludes this component.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
from functools import lru_cache
from itertools import product
import json
from math import prod
from pathlib import Path

import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_decomp

from component_charts import X, bracket, sym, word
from septic_rational import Septic
from verify_septic_syzygy import syzygies
from verify_septic_twist_classes import DELTA, SWAP, WEIGHTS, clique_sizes, support_data


class Outside(ValueError):
    """The input is not an AS edge of the septic component."""


def _normal(x):
    return sp.expand(sp.radsimp(sp.S(x)))


def _symmetric(a):
    return (a+a.T)/2


def _complete(columns):
    """Complete independent columns using the first available standard vector."""
    a = sp.Matrix.hstack(*columns)
    if a.rows != a.cols+1 or a.rank() != a.cols:
        raise Outside('Dependent letter frame')
    return next(a.row_join(x) for x in sp.eye(a.rows).columnspace() if a.row_join(x).det())


def ordered_edge(values):
    f, p, g, q, d, e, t, lam = (x if isinstance(x, sp.Expr) else sp.Rational(x) for x in values)
    r, s, h, _ = X
    H = h**2+lam*r*s
    return sp.Matrix.hstack(bracket(0, 1), bracket(0, 2), bracket(1, 2),
                            word(3, 0)-word(0, 3)-sym(f*s**2+p*H),
                            word(3, 1)+word(1, 3)-sym(g*r**2+q*H),
                            word(3, 3)-sym(d*r**2+e*s**2+t*H))


def _align(edge):
    syz = syzygies(edge.T.tolist())
    if len(syz) != 1:
        raise Outside('Expected one left linear syzygy')
    a = syz[0].reshape(4, 6)
    left = _complete(a.columnspace())
    inv = left.inv()
    coeffs = edge*(inv*a).T
    r = [inv*coeffs[:, i].reshape(4, 4) for i in range(3)]
    right = _complete([r[(i+1) % 3][(i+2) % 3, :].T for i in range(3)])
    aligned = sp.kronecker_product(inv, right.inv())*edge
    return left, right, aligned


def _mixed(edge):
    # The xy coefficient followed by the six mixed linear coefficients.
    mixed = edge[[15, 12, 13, 14, 3, 7, 11], :]
    if not any(mixed[0, :]):
        raise Outside('No xy term')
    pivots = mixed.rref()[1]
    if len(pivots) != 3:
        raise Outside('Mixed projection must have rank three')
    axis = next(i for i in pivots if mixed[0, i])
    d = (edge[:, axis]/mixed[0, axis]).reshape(4, 4)
    b, c = d[3, :3].T, d[:3, 3]
    D = _symmetric(c*b.T-d[:3, :3])
    rows = [edge[:, i].reshape(4, 4)-mixed[0, i]*d for i in pivots if i != axis]
    B = sp.Matrix.hstack(*(v[3, :3].T for v in rows))
    M = sp.Matrix.hstack(*(v[:3, 3] for v in rows))
    proj = list(B.T.rref()[1])
    if len(proj) != 2:
        raise Outside('Left linear parts must be independent')
    C = B[proj, :].inv()*M[proj, :]
    if B*C != M or C.trace() or not C.det():
        raise Outside('The linear parts do not give an invertible trace-zero map')
    quadrics = [_symmetric(c*v[3, :3]+b*v[:3, 3].T-v[:3, :3]) for v in rows]
    return b, c, D, B, C, quadrics


def _diagonalize(B, C, D, quadrics):
    disc = -C.det()
    mu = sp.sqrt(disc)
    v = next(t for t in (sp.Matrix([1, 0]), sp.Matrix([0, 1]), sp.Matrix([1, 1]))
             if t.row_join(C*t).det())
    a = B*v
    b = B*C*v
    basis = _complete([a, b])
    r, s, h = a-b*mu/disc, a+b*mu/disc, basis[:, 2]
    u = sp.Matrix([[sp.S.Half, -mu/2, 0], [sp.S.Half, mu/2, 0], [0, 0, 1]])*basis.inv()

    def form(w):
        return w[0]*quadrics[0]+w[1]*quadrics[1]

    pair = [form(v+i*mu/disc*C*v) for i in (-1, 1)]
    forms = [(u*q*u.T).applyfunc(sp.expand) for q in (*pair, mu*D)]
    pivot = next((q for q in forms if q[2, 2]), None)
    if pivot is None:
        raise Outside('Missing h squared term')
    z = (pivot[:2, 2]/pivot[2, 2]).applyfunc(_normal)
    h = (h+z[0]*r+z[1]*s).applyfunc(sp.expand)
    shear = sp.eye(3)
    shear[:2, 2] = -z
    F, G, D = [(shear*q*shear.T).applyfunc(sp.expand) for q in forms]
    lam = _normal(2*pivot[0, 1]/pivot[2, 2]-2*z[0]*z[1])
    f0, g0 = F[0, 0], G[1, 1]
    D = (D+(f0*F-g0*G)/2+sp.diag(-f0*f0, g0*g0, 0)/4).applyfunc(sp.expand)
    coeffs = F[1, 1], F[2, 2], G[0, 0], G[2, 2], D[0, 0], D[1, 1], D[2, 2], lam
    return mu, r, s, h, f0, g0, coeffs


def _frame(horizontal, linear, scale):
    return horizontal.row_join(linear).col_join(sp.Matrix([[0, 0, 0, scale]]))


def _matches(edge, left, right, canonical):
    """The input is rational and both relation matrices have full column rank."""
    annihilator = sp.Matrix.hstack(*edge.T.nullspace()).T
    for col in canonical.T.tolist():
        q = (left*sp.Matrix(4, 4, col)*right.T).applyfunc(sp.expand)
        if any(sp.expand(x) for x in annihilator*q.reshape(16, 1)):
            return False
    return True


@dataclass(frozen=True)
class Recovery:
    values: tuple
    left: sp.Matrix
    right: sp.Matrix
    mu: sp.Expr

    def matrix(self):
        return ordered_edge(self.values)

    def rational(self):
        """Return the rational chart point and rational frames if p q lambda != 0."""
        f, p, g, q, d, e, t, lam = self.values
        if not (p and q and lam):
            return None
        kappa = sp.expand(lam*p*q)
        alpha, beta = lam*q, lam*p
        f, g = _normal(f*alpha/beta**2), _normal(g*beta/alpha**2)
        d, e, t = _normal(d/alpha**2), _normal(e/beta**2), _normal(t/kappa)
        c, m = f+g, d-e
        A, B = sp.expand(f-g+2*t), sp.expand(2*(d+e)-c*t)
        theta = A or B
        coords = (c, m, theta**2)+(((d+e)/theta,) if A else ()) + (t/theta,)
        z = Septic.chart(tuple(_normal(x) for x in coords), kappa)
        frame = sp.eye(4)
        frame[:2, :2] = sp.Matrix([[alpha, alpha*theta], [beta, -beta*theta]])
        left = (self.left*frame).applyfunc(sp.expand)
        frame[3, 3] = theta
        right = (self.right*frame).applyfunc(sp.expand)
        assert all(x.is_Rational for x in (*left, *right)) and z.delta
        return z, left, right


def recover(edge):
    if edge.shape != (16, 6) or not all(x.is_Rational for x in edge):
        raise ValueError('Expected a rational 16 by 6 input')
    if edge.rank() != 6:
        raise Outside('Not six independent relations')
    left, right, aligned = _align(edge)
    b, c, D, B, C, quot = _mixed(aligned)
    mu, r, s, h, f0, g0, coeffs = _diagonalize(B, C, D, quot)
    horizontal = sp.Matrix.hstack(r, s, h)
    left = (left*_frame(horizontal, c-(f0*r+g0*s)/2, 1)).applyfunc(sp.expand)
    right = (right*_frame(horizontal, mu*b+(f0*r-g0*s)/2, mu)).applyfunc(sp.expand)
    result = Recovery(coeffs, left, right, mu)
    if not _matches(edge, left, right, result.matrix()):
        raise Outside('Inconsistent horizontal quadrics')
    if not sp.expand(DELTA.as_expr().xreplace(dict(zip(DELTA.gens, coeffs, strict=True)))):
        raise Outside('Vanishing norm in the ordered presentation')
    return result


@lru_cache(maxsize=256)
def _support(mask):
    return support_data(mask)


def _mask(values):
    return sum(1 << i for i, x in enumerate(values) if x)


def _swap(values):
    return tuple(-values[j] if 4 <= i <= 6 else values[j] for i, j in enumerate(SWAP))


@lru_cache(maxsize=256)
def _basis(mask):
    """Use column Hermite form on the transposed kernel for reproducible keys."""
    active, *_, kernel = _support(mask)
    rank = len(active)-kernel.rows
    _, basis, _ = smith_normal_decomp(WEIGHTS[active, :], domain=sp.ZZ)
    if kernel.rows:
        kernel = hermite_normal_form(kernel.T).T
    basis = basis[:rank, :].col_join(kernel)
    assert abs(basis.det()) == 1
    return kernel, basis.inv()[:, rank:]


def _torus_key(values):
    mask = _mask(values)
    data = _support(mask)
    if data is None:
        raise ValueError('No regular point on this coefficient support')
    active = data[0]
    kernel, _ = _basis(mask)
    invariants = tuple(_normal(prod(sp.S(values[i])**int(w) for i, w in zip(active, row, strict=True)))
                       for row in kernel.tolist())
    return mask, invariants


def orbit_key(values):
    """Rational invariants for the geometric class of an edge over QQ.

    For a J-stable support retain the sum vector and the difference
    multiplied by its own first nonzero entry. This also covers a fixed pair.
    """
    mask, first = _torus_key(values)
    other, second = _torus_key(_swap(values))
    if mask != other:
        return (mask, first) if mask < other else (other, second)
    sums = tuple(sp.expand(x+y) for x, y in zip(first, second, strict=True))
    diff = tuple(sp.expand(x-y) for x, y in zip(first, second, strict=True))
    pivot = next((x for x in diff if x), sp.S.Zero)
    return mask, sums+tuple(sp.expand(x*pivot) for x in diff)



def _evaluate(base, powers):
    return _normal(prod(x**int(p) for x, p in zip(base, powers, strict=True) if p))


def _conjugate(x):
    """Nontrivial automorphism of QQ(mu), mu squared rational nonsquare."""
    x = _normal(x)
    a = x.as_coeff_Add()[0]
    assert sp.expand((x-a)**2).is_Rational
    return 2*a-x


def _adjust(values, active, mu):
    """Replace z by a torus translate satisfying z = J(conjugate(z))."""
    conjugate = _swap(tuple(_conjugate(x) for x in values))
    ratio = {i: _normal(conjugate[i]/values[i]) for i in active}
    if 1 in active:
        ell = WEIGHTS[1, :]
        first = ratio[1]
    elif 4 not in active:
        ell = WEIGHTS[0, :]
        first = ratio[0]
    else:
        ell = WEIGHTS[4, :]-WEIGHTS[2, :]
        first = _normal(ratio[4]/ratio[2])
    pair = sp.Matrix.vstack(ell, ell[:, [1, 0, 2]])
    weights = WEIGHTS[active, :]
    xy = weights[:, :2]*pair[:, :2].inv()
    assert all(x.is_Integer for x in xy)
    rem = (weights-xy*pair)[:, 2]
    # The nonzero remainders have absolute value two or four, so a
    # shortest one already generates the third lattice direction.
    pivot = min((i for i, x in enumerate(rem) if x), key=lambda i: abs(rem[i]), default=None)
    fixed = sp.S.One
    powers = sp.zeros(len(active), 1)
    if pivot is not None:
        powers = rem/rem[pivot]
        assert all(x.is_Integer for x in powers)
        pair_values = (first, _normal(1/_conjugate(first)))
        w = _normal(ratio[active[pivot]]/_evaluate(pair_values, xy[pivot, :]))
        fixed = mu if w == -1 else 1+w
    answer = list(values)
    for j, i in enumerate(active):
        answer[i] = _normal(values[i]*first**int(xy[j, 0])*fixed**int(powers[j]))
    assert tuple(answer) == _swap(tuple(_conjugate(x) for x in answer))
    return tuple(answer)


def _descended_edge(values, mu):
    left = sp.eye(4)
    left[:2, :2] = sp.Matrix([[1, 1], [1/mu, -1/mu]])/2
    right = left*sp.diag(1, 1, 1, 1/mu)
    pair = sp.kronecker_product(left, right)*ordered_edge(values)[:, 3:]
    edge = sp.Matrix.hstack(bracket(0, 1), bracket(0, 2), bracket(1, 2),
                            pair[:, 0]+pair[:, 1], mu*(pair[:, 0]-pair[:, 1]), mu*pair[:, 2])
    edge = edge.applyfunc(sp.expand)
    assert all(x.is_Rational for x in edge)
    return edge


def representative(mask, vector):
    """Inverse on geometric keys. Does not retain the rational isomorphism class."""
    if type(mask) is not int or not 0 < mask < 256 or _support(mask) is None:
        raise ValueError('Inadmissible support')
    active, _, _, _, paired, kernel = _support(mask)
    if mask > sum(1 << SWAP[i] for i in active):
        raise ValueError('Choose the smaller support of the two orientations')
    vector = tuple(sp.Rational(x) for x in vector)
    d = kernel.rows
    if len(vector) != d*(2 if paired else 1) or not all(x.is_Rational for x in vector):
        raise ValueError('Invalid length or non-rational invariant')
    mu = sp.S.One
    v = vector
    if paired:
        sums, products = vector[:d], vector[d:]
        mu = sp.sqrt(next((x for x in products if x), sp.S.One))
        v = tuple(_normal((x+y/mu)/2) for x, y in zip(sums, products, strict=True))
    if not all(v):
        raise ValueError('Torus monomials are nonzero')
    _, inverse = _basis(mask)
    point = [sp.S.Zero]*8
    for i, row in zip(active, inverse.tolist(), strict=True):
        point[i] = _evaluate(v, row)
    point = tuple(point)
    if orbit_key(point) != (mask, vector):
        raise ValueError('Inconsistent exchange invariants')
    if not sp.expand(DELTA.as_expr().xreplace(dict(zip(DELTA.gens, point, strict=True)))):
        raise ValueError('Vanishing norm')
    if mu.is_Rational:
        return ordered_edge(point)
    return _descended_edge(_adjust(point, active, mu), mu)


def graded_sizes(values):
    """The connected components of the ordinary right-twist graph."""
    data = _support(_mask(values))
    shift = (*values[:7], -values[7])
    has_y = _torus_key(values) == _torus_key(_swap(shift))
    return tuple(n if n == 'inf' else int(n) for n in clique_sizes(data, has_y))


def _directions():
    rays = {(0, 0)}
    for x, y, _ in WEIGHTS.tolist():
        rays.update(((y, -x), (-y, x)))
    return tuple(sorted({(a+c, b+d) for (a, b), (c, d) in product(rays, repeat=2)}))


DIRECTIONS = _directions()


@lru_cache(maxsize=256)
def faces(mask):
    """All surviving supports, including the entire support."""
    active = _support(mask)[0]
    which = set()
    for a, b in DIRECTIONS:
        dots = [(i, WEIGHTS[i, 0]*a+WEIGHTS[i, 1]*b) for i in active]
        if all(x >= 0 for i, x in dots):
            which.add(tuple(i for i, x in dots if x == 0))
    return tuple(sorted(which, key=lambda x: (len(x), x)))


def limits(values):
    """One ordered representative per geometric limit, including the source."""
    answer = {}
    for face in faces(_mask(values)):
        keep = tuple(x if i in face else sp.S.Zero for i, x in enumerate(values))
        answer.setdefault(orbit_key(keep), keep)
    return tuple(answer.values())


def _describe_point(values):
    sizes = graded_sizes(values)
    return dict(ordered=list(map(str, values)), geometric_period=1 if sizes else 2,
                twist_cliques=sizes, bell_intersection=_mask(values) == 64)


def describe(result, *, frames=False):
    mask, vector = orbit_key(result.values)
    assert all(x.is_Rational for x in vector)
    answer = dict(septic_AS=True, eigenvalue=str(result.mu), **_describe_point(result.values))
    answer['geometric_key'] = [mask, list(map(str, vector))]
    answer['proper_limits'] = [_describe_point(x) for x in limits(result.values)[:-1]]
    rational = result.rational()
    if rational is not None:
        z, left, right = rational
        answer['rational'] = z.describe()
        if frames:
            answer['rational'].update(left=list(map(str, left)), right=list(map(str, right)))
    if frames:
        answer.update(left=list(map(str, result.left)), right=list(map(str, result.right)))
    return answer


def load_edge(path):
    values = json.loads(Path(path).read_text())
    if not isinstance(values, list) or len(values) != 96:
        raise ValueError('Expected a flat list of 96 entries in row-major order')
    if not all(type(x) in (str, int) for x in values):
        raise ValueError('Use integers and strings of fractions')
    return sp.Matrix(16, 6, [sp.Rational(x) for x in values])


def compare(source, target):
    key = orbit_key(target.values)
    same = orbit_key(source.values) == key
    result = dict(geometric_isomorphism=same,
                  specializes_to=any(orbit_key(x) == key for x in limits(source.values)))
    first, second = source.rational(), target.rational()
    if first and second:
        result['rational_isomorphism'] = first[0].equivalent(second[0], rational=True)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source')
    parser.add_argument('target', nargs='?')
    parser.add_argument('--frames', action='store_true')
    parser.add_argument('--representative', action='store_true',
                        help='read a geometric_key or a result containing it and write a rational edge')
    args = parser.parse_args()
    if args.representative:
        if args.target or args.frames:
            parser.error('Specify one file containing a geometric key')
        try:
            key = json.loads(Path(args.source).read_text())
            if isinstance(key, dict):
                key = key.get('geometric_key')
            if not (isinstance(key, list) and len(key) == 2 and isinstance(key[1], list)
                    and all(type(x) in (str, int) for x in key[1])):
                raise ValueError('Expected a mask and a list of rational invariants')
            print(json.dumps(list(map(str, representative(*key)))))
            return
        except (ValueError, TypeError, ZeroDivisionError, OSError) as exc:
            parser.error(str(exc))
    points = []
    for name in [args.source]+([args.target] if args.target else []):
        try:
            points.append(recover(load_edge(name)))
        except Outside as exc:
            print(json.dumps(dict(septic_AS=False, input=name, reason=str(exc))))
            return
        except (ValueError, TypeError, ZeroDivisionError, OSError) as exc:
            parser.error(str(exc))
    if len(points) == 1:
        print(json.dumps(describe(points[0], frames=args.frames)))
    elif args.frames:
        parser.error('Request frames on a single input')
    else:
        print(json.dumps(compare(*points)))


if __name__ == '__main__':
    main()
