#!/usr/bin/env python3
"""Positive smoothing of the public two-chain Bell exception.

All data here are new public deformation data, not an external source table.
Exact identities cover u != +/-1; simple spectrum additionally excludes u=0.
AS regularity and identification of the global component use the retained
invertible-split and simple-surface theorems, not a finite-degree inference.
"""
from itertools import product
import json

import sympy as sp

from verify_split_inverse_windows import cut, bell
from verify_split_two_eigenvalue_jordan import jordan, PLUS
from verify_split_spectral_line import reconstruct, multiply, torus, A
from verify_external_finite_window import linear_certificate


def certificate():
    u, z, q = sp.symbols('u z q')
    p = jordan(sp.I, PLUS)
    p[1, 1, 0, 0] = u
    p[1, 0, 0, 1] = -u
    # reconstruct checks all inverse-transpose compatibility equations.
    w = reconstruct(p, multiply(torus(sp.Integer(1), sp.I), A))
    determinants = [sp.factor(cut(p, j).det()) for j in (0, 1)]
    assert determinants == [-(u-1)**2, -(u+1)**2]
    for value in w.values():
        denominator = sp.Poly(sp.fraction(sp.cancel(value))[1], u, extension=sp.I)
        assert sp.rem(sp.Poly((u*u-1)**4, u, extension=sp.I), denominator).is_zero
    j = sp.Matrix([[0, 0, 0, 1], [0, 0, -1, 0], [0, -1, 0, 0], [1, 0, 0, 0]])
    gram = j*cut(p, 0).T*j*cut(p, 0)
    characteristic = sp.factor(gram.charpoly(z).as_expr())
    assert sp.factor(sp.discriminant(characteristic, z)) == 65536*u**2*(u-1)**4*(u+1)**4
    b = bell((1+q, 1-q, sp.I*(1+q), sp.I*(1-q)))
    bell_gram = j*cut(b, 0).T*j*cut(b, 0)
    assert sp.expand(bell_gram.charpoly(z).as_expr()-characteristic.subs(u, q*q)) == 0
    assert sp.expand(cut(b, 0).det()-cut(p, 0).det().subs(u, q*q)) == 0
    words = tuple(product(range(4), repeat=4))
    values = [int(sp.expand(sp.sympify(w.get(word, 0)).subs(u, 0)).subs(sp.I, 22)) % 97
              for word in words]
    bounds = linear_certificate({'prime': 97, 'tensor': values})
    assert bounds['affine_tangent_dimension_upper_bound'] == 61
    assert bounds['affine_orbit_dimension_lower_bound'] == 60
    return {'field': 'Q(i)(u)', 'all_inverse_compatibilities': True,
            'alternating_determinants': list(map(str, determinants)),
            'simple_spectrum_exceptions': [0, 1, -1],
            'Bell_extra_parameter': '-(1+u)^2/(1-u)^2',
            'exception_modular_bounds': bounds}


if __name__ == '__main__':
    print(json.dumps({'status': 'PASS', **certificate()}, indent=2))
