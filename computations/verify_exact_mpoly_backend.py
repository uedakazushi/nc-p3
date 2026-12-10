#!/usr/bin/env python3
"""Compare exact accelerated polynomial operations with SymPy's originals.

Deterministic Q/ZZ examples include nonmonic nonexact integer division.
Native exponent types are checked because later rational substitution raises
integer powers. No external mathematical coefficient input is used.
"""
import json
import random

import sympy as sp
from sympy.polys.rings import PolyElement, ring

from exact_mpoly_backend import flint_polynomials


def verify():
    originals = {name: getattr(PolyElement, name)
                 for name in ('_gcd', 'div', '__mul__', '__pow__')}
    cases = []
    for sparse, seed, count in ((False, 1889, 24), (True, 18890, 16)):
        rng = random.Random(seed)
        for domain in (sp.ZZ, sp.QQ):
            rr, p, m, z, v = ring('p,m,z,v', domain)

            def random_poly():
                return sum((rng.randrange(-5, 6)*p**rng.randrange(3)
                            *m**rng.randrange(3)*z**rng.randrange(2)
                            *v**rng.randrange(2) for _ in range(7)), rr.zero)

            for _ in range(count):
                if sparse:
                    a, b = random_poly(), random_poly()
                else:
                    a = (p-m)*(rng.randrange(1, 5)*p*p+z+v+1)
                    b = (p-m)*(m+v+2)
                    if domain == sp.QQ:
                        a, b = a.mul_ground(sp.QQ(2, 3)), b.mul_ground(sp.QQ(3, 5))
                assert b
                power = 2 if sparse else 3
                cases.append((a, b, power, (a*b, a**power, a.div(b), a._gcd(b))))
            if sparse:
                a, b = 2*p*p+3*m, 3*p+2
                cases.append((a, b, 2, (a*b, a**2, a.div(b), a._gcd(b))))

    def native_exponents(value):
        if isinstance(value, tuple):
            for item in value:
                native_exponents(item)
        else:
            assert all(type(exponent) is int for powers in value for exponent in powers)

    with flint_polynomials():
        for a, b, power, expected in cases:
            actual = (a*b, a**power, a.div(b), a._gcd(b))
            assert actual == expected
            native_exponents(actual)
        field = sp.QQ.frac_field('p', 'm', 'z', 'v')
        p, m, z, v = field.gens
        fraction = ((p-m)*(z+v)+p*m)/(p+m+z)
        for poly in (fraction.numer, fraction.denom):
            reconstructed = field.zero
            for powers, coefficient in poly.items():
                term = field.convert(coefficient)
                for generator, exponent in zip(field.gens, powers):
                    term *= generator**exponent
                reconstructed += term
            assert reconstructed == field.field.new(poly)
    assert all(getattr(PolyElement, name) is method for name, method in originals.items())
    return {'operation_comparisons': 4*len(cases), 'native_exponents': 'PASS',
            'rational_power_reconstruction': 'PASS', 'method_restoration': 'PASS',
            'result': 'PASS'}


if __name__ == '__main__':
    print(json.dumps(verify(), indent=2))
