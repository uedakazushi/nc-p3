"""Original-generator relation frames for the moving-r nodal scalar model.

2026-12-03 / v1.  r!=0, lambda!=0,+/-1, tau=r/lambda^2.
The four linear and twenty-four quadratic columns are complete whenever
m=2J+1!=0, and remain genuine relations for all J.  Every operator-clearing
denominator and frame degeneration is audited on this parameter chart.
"""
from __future__ import annotations

from itertools import combinations_with_replacement
import sympy as s
from cubic_cone_genus_two_ramified_moving_r import model
from cubic_cone_genus_two_bivariate_kernel import polynomial_kernel
from cubic_cone_genus_two_ramified_residual_root_support import assert_denominator_supported


def relations(degree):
    if degree not in (1, 2):
        raise ValueError('Only degrees 1 and 2 are used in this certificate.')
    data = model(verify=False)
    parameters = (data['r'], data['parameter'], data['root_shift'])
    inputs, old, variables = data['inputs'], data['old_kernel'], data['variables']
    powers = list(combinations_with_replacement(range(5), degree))
    monomials, polynomials = set(), []
    for generator in old:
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
    selected = operator.extract(certificate['rows'], certificate['columns'])
    actual_minor = selected.to_DM().convert_to(s.QQ.poly_ring(*parameters)).det()
    assert s.expand(actual_minor.as_expr()-certificate['determinant']) == 0
    certificate['original_maximal_minor_recomputed'] = True
    assert certificate['rank'] == (16 if degree == 1 else 36)
    assert frame.rows == (4 if degree == 1 else 24)
    allowed = (2*data['root_shift']+1)*data['excluded']
    for value in [certificate['determinant']]+certificate['free_coordinates']:
        assert_denominator_supported(value, allowed, parameters)
    count = len(powers)
    matrix = s.Matrix(4, frame.rows, lambda i, j: sum(
        frame[j, count*i+k]*s.prod(variables[u] for u in indices)
        for k, indices in enumerate(powers)))
    return {'data': data, 'parameters': parameters, 'matrix': matrix,
            'operator': operator, 'frame': frame, 'certificate': certificate,
            'denominator': denominator}


def simplified_moving_r_linear(linear):
    """A unit row/column change, expressed in A=a-jb/n^2 and E=e-jb/n."""
    data = linear['data']
    r, lam, J = linear['parameters']
    a, b, c, d, e = data['variables']
    A, E = s.symbols('A E')
    n = data['tau']
    m, j = 2*J+1, J*(J+1)
    change = s.eye(4)
    change[2, 1] = (1+r**3)/r
    change[2, 3] = r
    L = linear['matrix']
    actual = (-change*L[:, 1]).row_join(-change*L[:, 3]/lam**2)
    actual = actual.row_join(change*L[:, 2]).row_join(change*L[:, 0])
    actual = actual.subs({a: A+j*b/n**2, e: E+j*b/n}, simultaneous=True)
    R1 = s.Matrix([d, 0, 0, -c])
    R2 = s.Matrix([m*b, 0, (n-r)*E, n*A-E])
    R3 = s.Matrix([0, -lam**2*r**2*b, r**3*(lam-1)*d,
                    lam*((-lam**2+r**3*(lam+1))*b+r**2*d)])
    R4 = s.Matrix([
        lam*r**3*(lam+1)*c-m*lam**3*r**2*d
            -m*lam**2*(lam**3*(r**3-1)+r**3)*b,
        lam**3*r**2*(r*A+lam*E)+j*lam**6*r*(lam+1)*b,
        r*(lam-1)*(m*lam**3*r**2*c
            -(lam+1)*(lam**4-r**3*(lam**2+1))*E
            -j*lam**4*r*(lam+1)*d),
        (lam+1)*(A*r*(lam**3-r**3*(2*lam**2-lam+1))
            +j*lam**5*b*(lam**2-r**3*(lam+1))/r),
    ])
    expected = R1.row_join(R2).row_join(R3).row_join(R4)
    assert (actual-expected).applyfunc(s.cancel).is_zero_matrix
    return expected, (A, b, c, d, E)
