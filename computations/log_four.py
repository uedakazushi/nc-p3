"""Exact constructions for the four-plane component (sections/quantum_picard
and sections/log_four_scheme). Use characteristic zero, over C for classes.

Variables of the commutative limit are ordered x,y,z,t. Alternating tensors
are commutators. alpha is i_E i_B(dx dy dz dt) in the chosen frame.
"""
from itertools import combinations

import sympy as sp


x, y, z, t = coords = sp.symbols('x y z t')


def _number(value):
    v = sp.sympify(value)
    if v.has(sp.Float) or v.is_finite is False or v.free_symbols:
        raise ValueError('Expected a finite exact scalar')
    if v.is_number is not True:
        raise ValueError('Expected a number')
    return v


def ribbons(c, d1, d2):
    """Read the two indexed candidates from multiplicative and additive gluing."""
    c, s, t0 = map(_number, [c, d1, d2])
    if c in (0, 1) or s == t0 == 0:
        raise ValueError('Require nontrivial holonomy and at least one double line')
    if sp.simplify(s+t0) == 0:
        return frozenset([('I', c), ('I', 1/c)])
    eta = sp.cancel(-2*(s-t0)/(s+t0))
    return frozenset([('J', c, eta), ('J', 1/c, -eta)])


def _form(kind, residue, a, b):
    if kind == '22':
        f, log, g = x**2*t**2, residue, a*y/x+b*z/t
    elif kind == '31':
        f, log, g = x**3*t, residue, a*(z/x-y**2/(2*x**2))
    elif kind == '4':
        f, log, g = x**4, 0, a*(t/x-y*z/x**2+y**3/(3*x**3))
    elif kind == '4p':
        f, log, g = x**4, 0, a*(t/x-y*z/x**2)
    else:
        raise ValueError('Use 22, 31, 4 or 4p')
    return sp.Matrix([sp.cancel(f*(g.diff(v)+log*((x/t).diff(v)*t/x))) for v in coords])


def four_form(kind, residue=0, a=1, b=1):
    """Return the cubic one-form of a full-support length-four limit."""
    l, a, b = map(_number, (residue, a, b))
    if not a or (kind == '22' and not b):
        raise ValueError('Nontrivial socle required on each multiple point')
    if kind != '22' and b != 1:
        raise ValueError('Only 22 has a second double point')
    if kind in ('4', '4p') and l:
        raise ValueError('A single point has no residue')
    return _form(kind, l, a, b)


def _bracket(h):
    matrix = sp.zeros(4)
    for i, j in combinations(range(4), 2):
        k, m = sorted(set(range(4))-{i, j})
        matrix[i, j] = sp.expand(sp.LeviCivita(i, j, k, m) *
                                 (h[m].diff(coords[k])-h[k].diff(coords[m]))/4)
        matrix[j, i] = -matrix[i, j]
    return matrix


def commutators(kind, residue=0, a=1, b=1):
    """Six relations: [X_i,X_j] equals the symmetrization of entry (i,j)."""
    return _bracket(four_form(kind, residue, a, b))


def four_class(kind, residue=0, a=1, b=1):
    """Invariant under changes of adapted frame. In 22 use the squared ratio."""
    four_form(kind, residue, a, b)
    l, a, b = map(_number, (residue, a, b))
    if kind == '22':
        return kind, sp.cancel((l/(a*b))**2)
    if kind == '31':
        return kind, sp.cancel(l/a**3)
    return (kind,)


def complete_quadrilateral(lines, p):
    """Four dual plane points and a seventh point -> six vertices and the residues."""
    if len(lines) != 4 or len(p) != 3 or any(len(row) != 3 for row in lines):
        raise ValueError('Use four triples of coefficients and a point')
    forms = sp.Matrix([[_number(c) for c in row] for row in lines])
    pt = sp.Matrix([_number(v) for v in p])
    deps = forms.T.nullspace()
    if len(deps) != 1 or 0 in deps[0]:
        raise ValueError('Three lines are concurrent or two coincide')
    vals = forms*pt
    if 0 in vals:
        raise ValueError('Seventh point lies on a line')
    vertices = [tuple(forms.row(i).cross(forms.row(j))) for i, j in combinations(range(4), 2)]
    return vertices, tuple(deps[0].multiply_elementwise(vals))
