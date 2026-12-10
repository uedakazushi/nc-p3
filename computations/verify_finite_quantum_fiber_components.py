"""Period-one smooth witnesses in all three finite quantum planar families.

Reconstruct public tensors over Q or Q(i).  Check the shift isomorphism over
that exact field and certify all256 tangent directions modulo97, with i=22.
All-degree AS and the full finite locus are inputs from the existing theorem.
No private graded source coefficients are used.
"""
import json
from itertools import product

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_external_finite_window import linear_certificate
from verify_finite_quantum_planar_fibers import normalized_tensor, check_shift, cut


def residue(value, prime=97):
    real, imaginary = sp.expand(value).as_real_imag()
    assert real.is_Rational and imaginary.is_Rational
    assert (22*22+1) % prime == 0
    return (int(real.p)*pow(int(real.q), -1, prime)
            + 22*int(imaginary.p)*pow(int(imaginary.q), -1, prime)) % prime


def verify():
    minus_parameters = tuple(map(sp.Integer, (1, 0, 0, 2, 3, 0)))
    imaginary_parameters = tuple(map(sp.Integer, (0, 0, 0, 1, 2, 0)))
    minus = normalized_tensor(-sp.Integer(1), minus_parameters)
    imaginary = normalized_tensor(sp.I, imaginary_parameters)
    conjugate = {q: sp.conjugate(v) for q, v in imaginary.items()}
    output = []
    for zeta, tensor, parameters, tangent in (
            (-sp.Integer(1), minus, minus_parameters, 75),
            (sp.I, imaginary, imaginary_parameters, 76),
            (-sp.I, conjugate, imaginary_parameters, 76)):
        assert all(not v.has(sp.Float) for v in tensor.values())
        for shift in (0, 1):
            matrix = DomainMatrix.from_Matrix(cut(tensor, shift)).to_field()
            assert matrix.rank() == 6
        check_shift(tensor, zeta)
        assert all(zeta**exponent*v == v for exponent, v in
                   zip((2, 3, 3, 0, 0, 1), parameters))
        if zeta != -1:
            assert any(parameters[j] != 0 for j in range(1, 6))
        reduced = [residue(tensor.get(q, 0)) for q in product(range(4), repeat=4)]
        certificate = linear_certificate({'prime': 97, 'tensor': reduced})
        assert certificate['affine_tangent_dimension_upper_bound'] == tangent
        assert certificate['affine_orbit_dimension_lower_bound'] == 61
        assert certificate['opposite_rank_lower_bound'] == (8 if zeta == -1 else 15)
        output.append({'zeta': str(zeta), 'parameters': list(map(int, parameters)),
                       'period_one_all_coefficients': True, **certificate})
    return {'coefficient_fields': ['Q', 'Q(i)'], 'witnesses': output,
            'limits': 'AS and finiteness are existing all-parameter inputs. '
                      'The i and -i component identification uses the adopted '
                      'fixed graded-image cover as a separate geometric input.'}


if __name__ == '__main__':
    print(json.dumps(verify(), indent=2))
