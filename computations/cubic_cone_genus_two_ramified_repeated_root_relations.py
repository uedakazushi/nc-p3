"""Direct original relation frames for the finite repeated-root scalar models.

2026-12-03 / v1.  No distinct-root specialization is used.  Frames are
complete on the stated root chart (h!=0, or the separately computed h=0
chart), and the original maximal minors are independently recomputed.
"""
from __future__ import annotations

from itertools import combinations_with_replacement
import sympy as s
from cubic_cone_genus_two_bivariate_kernel import polynomial_kernel
from cubic_cone_genus_two_ramified_repeated_root import ROOT, model
from cubic_cone_genus_two_ramified_residual_root_support import assert_denominator_supported


def relations(kind, degree, root=ROOT):
    if degree not in (1, 2):
        raise ValueError('Only degree 1 or 2 is used.')
    data = model(kind, root=root, verify=False)
    parameters, inputs = data['parameters'], data['inputs']
    powers = list(combinations_with_replacement(range(5), degree))
    monomials, polynomials = set(), []
    for generator in data['old_kernel']:
        for indices in powers:
            polynomial = s.Poly(s.expand(generator*s.prod(inputs[j] for j in indices)),
                                *data['source_variables'])
            polynomials.append(polynomial.as_dict())
            monomials.update(polynomial.monoms())
    monomials = sorted(monomials)
    operator = s.Matrix([[polynomial.get(monomial, 0) for polynomial in polynomials]
                         for monomial in monomials])
    denominator = s.lcm([s.denom(value) for value in operator])
    assert_denominator_supported(denominator, data['excluded'], parameters)
    operator = (denominator*operator).applyfunc(s.cancel)
    certificate = {}
    frame = polynomial_kernel(operator, parameters, certificate=certificate)
    actual = operator.extract(certificate['rows'], certificate['columns']).to_DM().convert_to(
        s.QQ.poly_ring(*parameters)).det()
    assert s.expand(actual.as_expr()-certificate['determinant']) == 0
    certificate['original_maximal_minor_recomputed'] = True
    assert certificate['rank'] == (16 if degree == 1 else 36)
    assert frame.rows == (4 if degree == 1 else 24)
    allowed = data['excluded'] if data['root'] == 0 else data['excluded']*data['root']
    for value in [certificate['determinant']]+certificate['free_coordinates']:
        assert_denominator_supported(value, allowed, parameters)
    count, variables = len(powers), data['variables']
    matrix = s.Matrix(4, frame.rows, lambda i, j: sum(
        frame[j, count*i+k]*s.prod(variables[u] for u in indices)
        for k, indices in enumerate(powers)))
    return {'data': data, 'parameters': parameters, 'matrix': matrix,
            'operator': operator, 'frame': frame, 'certificate': certificate, 'denominator': denominator}
