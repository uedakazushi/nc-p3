#!/usr/bin/env python3
"""Reduce a complex polynomial ideal to a monic graph and base residues.

The input uses generators=[real,imaginary,denominator], parameters, a
pencil_variable and real unit_polynomials. Denominators must be independent
of the pencil variable and allowed units. A certified unit ideal of the
linear leading coefficients produces F=xi+A in the original ideal.
Synthetic division is checked for every generator. The product of the
variable-dependent open units is restricted to xi=-A without discarding its
zeros. Output prepares TARGET MEMBERSHIP, not an unconditional base cover.
"""
import argparse
import json
from pathlib import Path

from flint import fmpq_mpoly, fmpq_mpoly_ctx

from verify_external_complex_ideal import certificate as ideal_certificate


def prepare(data):
    names = data['parameters']
    index = names.index(data['pencil_variable'])
    base_names = names[:index]+names[index+1:]
    assert base_names
    context = fmpq_mpoly_ctx.get(names, ordering='lex')
    base_context = fmpq_mpoly_ctx.get(base_names, ordering='lex')
    one, zero = context.constant(1), context.constant(0)

    def polynomial(text):
        assert isinstance(text, str) and '.' not in text
        return fmpq_mpoly(text.replace('**', '^'), context)

    allowed = []
    for text in data['unit_polynomials']:
        value = polynomial(text)
        assert value
        coefficient, factors = value.factor()
        check = context.constant(coefficient)
        for factor, exponent in factors:
            check *= factor**exponent
            factor /= factor.leading_coefficient()
            if factor not in allowed:
                allowed.append(factor)
        assert check == value

    def unit(value):
        if not value:
            return False
        for factor in allowed:
            while not value.is_constant():
                quotient, remainder = divmod(value, factor)
                if remainder:
                    break
                value = quotient
        return value.is_constant()

    class C:
        def __init__(self, a=zero, b=zero, d=one):
            assert d
            common = a.gcd(b).gcd(d)
            a, b, d = a/common, b/common, d/common
            coefficient = d.leading_coefficient()
            self.a, self.b, self.d = a/coefficient, b/coefficient, d/coefficient

        def __add__(self, other):
            return C(self.a*other.d+other.a*self.d, self.b*other.d+other.b*self.d,
                     self.d*other.d)

        def __neg__(self):
            return C(-self.a, -self.b, self.d)

        def __sub__(self, other):
            return self+-other

        def __mul__(self, other):
            return C(self.a*other.a-self.b*other.b, self.a*other.b+self.b*other.a,
                     self.d*other.d)

        def __bool__(self):
            return bool(self.a or self.b)

        def text(self):
            return [str(self.a), str(self.b), str(self.d)]

    def part(q, degree):
        return context.from_dict({key[:index]+(0,)+key[index+1:]: value
                                  for key, value in q.to_dict().items() if key[index] == degree})

    def to_base(text):
        value = polynomial(text)
        assert all(key[index] == 0 for key in value.to_dict())
        return str(base_context.from_dict({key[:index]+key[index+1:]: coefficient
                                          for key, coefficient in value.to_dict().items()}))

    generators, linear_indices, constants, leading = [], [], [], []
    for i, triple in enumerate(data['generators']):
        assert len(triple) == 3
        a, b, d = map(polynomial, triple)
        assert d.degrees()[index] == 0 and unit(d)
        q = C(a, b, d)
        generators.append(q)
        if max(q.a.degrees()[index], q.b.degrees()[index]) == 1:
            linear_indices.append(i)
            constants.append(C(part(q.a, 0), part(q.b, 0), q.d))
            leading.append(C(part(q.a, 1), part(q.b, 1), q.d))
    assert leading, 'No linear generators supplied'
    base_units = [to_base(text) for text in data['unit_polynomials']
                  if polynomial(text).degrees()[index] == 0]
    assert base_units
    leading_input = dict(parameters=base_names, unit_polynomials=base_units,
                         generators=[[to_base(t) for t in q.text()] for q in leading],
                         include_witness=True)
    witness = ideal_certificate(leading_input)
    assert witness['result'] == 'CERTIFIED_UNIT_IDEAL', 'Leading ideal is not yet certified'
    U = polynomial(witness['unit_product'])**witness['unit_product_power']
    A, B, full, seen, weights = C(), C(), C(), set(), []
    for record in witness['input_normalizations']:
        j = record['generator_index']
        if j in seen:
            continue
        seen.add(j)
        a, b, d = map(polynomial, witness['witness_coefficients'][j])
        weight = C(a*polynomial(record['denominator']), b*polynomial(record['denominator']),
                   d*polynomial(record['cancelled_factor'])*U)
        assert unit(weight.d)
        i = record['input_index']
        A, B = A+weight*constants[i], B+weight*leading[i]
        full = full+weight*generators[linear_indices[i]]
        weights.append(dict(generator_index=linear_indices[i], coefficient=weight.text()))
    X = C(polynomial(data['pencil_variable']))
    F = X+A
    assert not (B-C(one)) and not (full-F)
    assert all(polynomial(t).degrees()[index] <= 0 for t in A.text()) and unit(A.d)
    root = -A
    residues, quotients = [], []
    for q in generators:
        residue, quotient = C(), C()
        degree = max(q.a.degrees()[index], q.b.degrees()[index], 0)
        for k in range(degree, -1, -1):
            quotient, residue = (quotient*X+residue,
                                 residue*root+C(part(q.a, k), part(q.b, k), q.d))
        assert not (quotient*F+residue-q) and unit(residue.d)
        residues.append(residue.text())
        quotients.append(quotient.text())
    graph_product, graph_units = C(one), []
    for text in data['unit_polynomials']:
        q = polynomial(text)
        degree = q.degrees()[index]
        if degree <= 0:
            continue
        value, quotient = C(), C()
        for k in range(degree, -1, -1):
            quotient, value = quotient*X+value, value*root+C(part(q, k))
        assert not (quotient*F+value-C(q)) and unit(value.d)
        graph_product = graph_product*value
        graph_units.append(dict(original=text, value=value.text(), quotient=quotient.text()))
    a, b, cancelled = graph_product.a, graph_product.b, one
    if graph_product:
        for factor in allowed:
            while True:
                qa, ra = divmod(a, factor)
                qb, rb = divmod(b, factor)
                if ra or rb:
                    break
                a, b, cancelled = qa, qb, cancelled*factor
    assert a*cancelled == graph_product.a and b*cancelled == graph_product.b and unit(cancelled)
    target_input = dict(parameters=base_names, unit_polynomials=base_units,
                        generators=[[to_base(t) for t in r] for r in residues],
                        complex_target=[to_base(str(a)), to_base(str(b))]) if graph_product else None
    return dict(monic_constant=A.text(), linear_combination=weights,
                leading_ideal_certificate=witness, quotients=quotients, residues=residues,
                graph_units=graph_units, graph_product=graph_product.text(),
                graph_cancelled_factor=str(cancelled), target_input=target_input,
                graph_disjoint_from_supplied_open=not bool(graph_product),
                monic_combination_and_division_identities='PASS',
                limits='For a nonempty graph, the exported target membership remains to be certified.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', required=True)
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    result = prepare(json.loads(Path(args.input).read_text()))
    Path(args.output).write_text(json.dumps(result))
    print('PREPARED_EXACT_MONIC_GRAPH', len(result['residues']))
