#!/usr/bin/env python3
"""Compute cyclic tangent characters directly from the two conormal spaces.

Input JSON has six independent length-16 `relations`, constant over Q(i).
Optional `expected_tangent_characters` is in character order 1,i,-1,-i.
This checker does not use the four-character quotient formula. It restricts
the 200 conormal equations to each rotation eigenspace and computes their
exact rank. Existence of a rank-six anti-cyclic potential with these relations,
AS regularity, and component membership are separate mathematical inputs.
No external coefficient table is stored here.
"""
import argparse
from itertools import product
import json
from pathlib import Path

import sympy as sp
from sympy.polys.matrices import DomainMatrix


def certificate(data):
    field = sp.QQ_I
    rows = [[sp.sympify(value) for value in row] for row in data['relations']]
    assert len(rows) == 6 and all(len(row) == 16 for row in rows)
    assert all(not value.free_symbols and not value.has(sp.Float)
               for row in rows for value in row)
    relations = DomainMatrix.from_Matrix(sp.Matrix(rows)).convert_to(field)
    assert relations.rank() == 6
    annihilator = relations.nullspace().to_list()
    assert len(annihilator) == 10
    words = list(product(range(4), repeat=4))
    index = {word: j for j, word in enumerate(words)}
    conormals = []
    for a in annihilator:
        for b in annihilator:
            row = [a[4*w[0]+w[1]]*b[4*w[2]+w[3]] for w in words]
            conormals.append(row)
            conormals.append([row[index[w[-1:]+w[:-1]]] for w in words])
    seen, orbits = set(), []
    for word in words:
        if word in seen:
            continue
        orbit, current = [], word
        while current not in orbit:
            orbit.append(current)
            seen.add(current)
            current = current[1:]+current[:1]
        orbits.append(orbit)
    dimensions = []
    for zeta in [field.one, field.imag_unit, -field.one, -field.imag_unit]:
        basis = [orbit for orbit in orbits if zeta**len(orbit) == field.one]
        restricted = [[sum((row[index[word]]*zeta**(-j)
                            for j, word in enumerate(orbit)), field.zero)
                       for orbit in basis] for row in conormals]
        matrix = DomainMatrix(restricted, (200, len(basis)), field)
        dimensions.append(len(basis)-matrix.rank())
    if 'expected_tangent_characters' in data:
        assert dimensions == data['expected_tangent_characters']
    return {'field': 'Q(i)', 'tangent_characters': dimensions,
            'tangent_dimension': sum(dimensions), 'result': 'PASS',
            'limits': 'Conormal linear algebra only; rank-six CY potential and AS inputs required separately.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', required=True)
    args = parser.parse_args()
    print(json.dumps(certificate(json.loads(Path(args.input).read_text())), indent=2))
