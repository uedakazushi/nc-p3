#!/usr/bin/env python3
"""Uniform four-character rank bounds for externally supplied graded relations.

Input JSON: six length-16 `relations` over Q(i)(parameters), `parameters`,
`unit_polynomials`, a universally invertible six-column `rank_columns`
(or a 6-by-16 `rank_projection` whose pairing with the relations is a unit),
four `expected_ranks` in character order 1,i,-1,-i, `prime`,
`sqrt_minus_one`, and `samples` (parameter values and optional shuffle seed).
Each sample may instead specify explicit `rows` and `columns` for its minor;
the exact determinant, not its value at the sample, supplies the certificate.
Explicit minors that are identically zero are checked and skipped.
Only the explicitly inverted polynomials may occur in denominators.
Optional `rational_character_blocks` requires rational coefficients and uses
three blocks in order 1,{i,-i},-1 with dimensions70,120,66 and column counts
96,192,96. Their ranks sum to the full relation-span rank after any base change.
`expected_ranks` then has length3, and --sector uses indices0,1,2.
The middle block uses the rational action of rotation on the sigma^2=-1 space;
it does not assume equal i and -i ranks at each complex parameter point.
Optional `pencil_preserving_variable` names one parameter. Entries must be
affine in it with independent denominators. A pivot must be constant in that
variable and have either a constant row or a constant column. Only allowed
units are inverted. No extra Bezout rows are searched in this mode. The exact
rank identity with the remaining affine matrix holds on the entire allowed
domain, even when the requested full rank is not yet certified. Optional
--save-pencil exports that reduced matrix to an external temporary file.
Optional `pencil_staircase` additionally uses allowed constant row and column
operations to reduce the leading coefficient before each elimination round.
It repeats only after at least one full-matrix pivot has been removed, so it
terminates without assuming full rank of the leading coefficient. This option
requires rational blocks and localized unit arithmetic.
Optional `pencil_general_finish` follows the pencil reduction by unrestricted
allowed-unit elimination and any requested Bezout search. The last matrix
may then have higher degree; its actual degree is reported. This can reduce
the size of the remaining minors without claiming an affine remainder.
`general_elimination_from_start` applies unrestricted unit elimination
immediately, allowing a previously exported higher-degree matrix to be reused
while still reporting degrees in the specified pencil variable.
Optional `fractional_residue` keeps allowed-unit denominators until a minor
is selected, instead of clearing denominators across every remaining column.
It requires localized arithmetic and supports unit-only or selected-minor
certificates. `normalize_selected_minors` additionally removes common allowed
row and column factors, checking the exact diagonal scaling identity.
Optional `native_determinants` computes selected rational-block determinants
by exact FLINT Bareiss elimination, retaining every nonunit content factor.
Only proven allowed units are then stripped. Singular handles the remaining
ideal certificate over Q; finite samples still only select minors.
Optional `divisorial_rank_drop_only` instead checks that selected native
determinants have constant polynomial gcd, stopping once this holds. This
excludes a codimension-one rank-drop locus in the open parameter affine
space, even after extending the characteristic-zero field. It does not
certify the required rank at all points or a total quotient dimension.
Optional `minor_zero_witness`, a list of rational parameter values, verifies
that every selected minor vanishes there while every allowed unit is nonzero.
It uses exact specialized rational matrices, independently of expanded
polynomial determinants. This option requires native determinants.
Optional `compute_selected_minors_only` stops after exact native determinants
without attempting a covering ideal. `--save-minors` exports their checked
polynomials to an external temporary file, allowing subsequent ideal and
factor calculations to reuse them. Such output alone is not a full-rank
certificate; only the actual unit-pivot rank bound is reported.
Optional `input_reduced_blocks` supplies a list of {sector, matrix} records
instead of relations. All ranks and pivots then refer ONLY to those input
matrices; no prior pivot count is imported and no cyclic quotient dimension
is returned. A prior certificate connecting these matrices to relations is
a separate hypothesis. This permits reuse of already certified reductions.
For these large rational exports, `native_rational_input` uses FLINT to parse
polynomials or a single ratio of polynomials directly over Q. It rejects
decimal literals and does not change the allowed-unit or rank checks.
Optional `bounded_bezout_degree` (0 through3) searches polynomial row
combinations of bounded degree after removing unit factors from each entry.
Every successful combination is rechecked exactly before adding its row.
Optional `pair_unit_terms` first searches sums and differences of pairs of
normalized entries whose numerators have at most that many terms. A found
allowed unit yields an explicitly checked localized row combination; failure
of this bounded search asserts nothing about the entry ideal.
Optional `univariate_bezout_variable` and `univariate_bezout_degree` first
eliminate the other variables by exact coefficient linear algebra, then use
univariate gcdex to produce a localized-unit row entry. Its full row identity
and all multiplier denominators are checked just as for the bounded search.
Optional `univariate_module_certificate` uses all columns of selected row
projections over Q(i)[t]. For each projection N it verifies N*C=B exactly,
with B square. The gcd of det(B) over the projections must be a localized
unit. No assertion that C is invertible is needed for this rank lower bound.

Unit Gaussian elimination is valid over the whole localized ring. Samples
choose minors only. Singular recomputes these minors in characteristic zero
and verifies that these minors, together with u*units-1, generate
the unit ideal. Thus the result is a uniform lower bound, not extrapolation
from samples. AS regularity, cyclic identification of the four relations,
and geometric dimension lower bounds must be supplied separately.
Optional `localized_elimination_certificate` computes a standard basis in
reverse parameter order with lex order, without an auxiliary inverse variable.
It certifies coverage only when a computed basis element becomes a nonzero
constant after removing factors of the explicitly allowed units.
With `verify_localized_lift`, an explicit polynomial ideal-membership lift
is also reconstructed and checked before accepting that basis element.
Optional `all_residual_minors` forms every minor of the requested residual
size, with the exact combinatorial count capped at 50000;
no sampling is used for that residual certificate.
Optional `factor_unit_polynomials` factors the allowed units once, verifies
all factor-product identities, and uses exact divisions to strip their factors.
This avoids repeated multivariate gcds without enlarging the allowed domain.
Optional `localized_unit_arithmetic` requires rational_character_blocks and
factor_unit_polynomials. Gaussian arithmetic then tracks only the allowed
irreducible denominator factors and restores the canonical primitive rational
fraction after each step. No general multivariate gcd is needed in these steps.
Optional `unit_elimination_only` stops after the uniformly valid row steps.
It reports the actual lower bounds and PARTIAL if the requested bounds are
not reached; it never substitutes the requested ranks into the quotient bound.
No external presentation or private coefficient table is stored here.
The --triangular-rows/--triangular-columns mode accepts a previously exported
residual matrix. It checks its upper-right zero block and certifies that each
diagonal block has a unit entry ideal. The resulting rank lower bound is two
for that residual matrix only; its prior reduction is a separate dependency.
"""
import argparse
from contextlib import nullcontext
from itertools import product
from math import comb, gcd
import json
from pathlib import Path
import random
import subprocess
import tempfile

import sympy as sp
from sympy.polys.matrices import DomainMatrix


def normalize_unit_minor(matrix, factors):
    """Remove only supplied polynomial factors and check both diagonal scales."""
    size = len(matrix)
    assert size and all(len(row) == size for row in matrix)
    ring = matrix[0][0].ring
    original = [row[:] for row in matrix]
    matrix = [row[:] for row in matrix]
    row_scale, column_scale = [ring.one]*size, [ring.one]*size
    for factor in factors:
        assert factor.ring == ring and factor and not factor.is_ground
        for i in range(size):
            while any(matrix[i]):
                divisions = [value.div(factor) for value in matrix[i]]
                if any(remainder for _, remainder in divisions):
                    break
                matrix[i] = [quotient for quotient, _ in divisions]
                row_scale[i] *= factor
        for j in range(size):
            while any(matrix[i][j] for i in range(size)):
                divisions = [matrix[i][j].div(factor) for i in range(size)]
                if any(remainder for _, remainder in divisions):
                    break
                for i, (quotient, _) in enumerate(divisions):
                    matrix[i][j] = quotient
                column_scale[j] *= factor
    assert all(original[i][j] == row_scale[i]*matrix[i][j]*column_scale[j]
               for i in range(size) for j in range(size))
    return matrix, row_scale, column_scale


def certificate(data, save_bezout=None, sectors=None, save_pencil=None, save_minors=None):
    rational_blocks = data.get('rational_character_blocks', False)
    number_of_blocks = 3 if rational_blocks else 4
    selected = set(range(number_of_blocks)) if sectors is None else set(sectors)
    assert selected and selected <= set(range(number_of_blocks))
    assert save_minors is None or data.get('native_determinants', False)
    parameters = tuple(sp.Symbol(p) for p in data['parameters'])
    assert parameters and len(set(parameters)) == len(parameters)
    pencil_name = data.get('pencil_preserving_variable')
    pencil_index = None if pencil_name is None else data['parameters'].index(pencil_name)
    assert save_pencil is None or pencil_index is not None
    ground = sp.QQ if rational_blocks else sp.QQ_I
    field = ground.frac_field(*parameters)
    ring = field.field.ring
    names = {str(p): p for p in parameters} | {'I': sp.I}
    native_input = data.get('native_rational_input', False)
    if native_input:
        assert rational_blocks
        from flint import fmpq_mpoly, fmpq_mpoly_ctx
        input_context = fmpq_mpoly_ctx.get([str(p) for p in parameters], ordering='lex')

    def parse(value):
        if native_input and isinstance(value, str):
            assert '.' not in value
            parts = value.replace('**', '^').split('/')
            assert len(parts) <= 2
            polys = [ring.from_dict(fmpq_mpoly(part, input_context).to_dict()) for part in parts]
            assert len(polys) == 1 or polys[1]
            return field.field.new(polys[0], polys[1] if len(polys) == 2 else ring.one)
        expression = sp.sympify(value, locals=names)
        assert not expression.has(sp.Float)
        return field.from_sympy(expression)

    units = [parse(v) for v in data['unit_polynomials']]
    assert all(v and v.denom.is_ground for v in units)
    absent_variables = [j for j in range(len(parameters))
                        if all(v.numer.degree(j) <= 0 for v in units)]

    unit_factors = None
    if data.get('factor_unit_polynomials', False):
        unit_factors = set()
        for value in units:
            coefficient, factors = value.numer.factor_list()
            factor_product = ring.ground_new(coefficient)
            for factor, exponent in factors:
                factor_product *= factor**exponent
                if not factor.is_ground:
                    unit_factors.add(factor.monic())
            assert factor_product == value.numer
        unit_factors = sorted(unit_factors, key=str)

    def strip_unit_factors(poly):
        if not poly:
            return poly, ring.one
        removed = ring.one
        if unit_factors is not None:
            for factor in unit_factors:
                while True:
                    quotient, remainder = poly.div(factor)
                    if remainder:
                        break
                    poly = quotient
                    removed *= factor
            return poly, removed
        for value in units:
            while True:
                if max(map(sum, value.numer)) == 1:
                    quotient, remainder = poly.div(value.numer)
                    if remainder:
                        break
                    poly = quotient
                    removed *= value.numer
                    continue
                common = poly.gcd(value.numer)
                if common.is_ground:
                    break
                poly = poly.exquo(common)
                removed *= common
        return poly, removed

    def polynomial_unit(poly):
        if not poly:
            return False
        if any(poly.degree(j) > 0 for j in absent_variables):
            return False
        return strip_unit_factors(poly)[0].is_ground

    unit_cache = {}
    replay_queue = None
    recorded_combinations = []

    def localized_unit(value):
        if value not in unit_cache:
            unit_cache[value] = (polynomial_unit(value.numer)
                                 and polynomial_unit(value.denom))
        return unit_cache[value]

    supplied_blocks = data.get('input_reduced_blocks')
    reduced_matrices = {}
    if supplied_blocks is not None:
        assert 'relations' not in data and supplied_blocks
        for block in supplied_blocks:
            sector = block['sector']
            assert sector in range(number_of_blocks) and sector not in reduced_matrices
            matrix = [[parse(v) for v in row] for row in block['matrix']]
            assert matrix and matrix[0] and all(len(row) == len(matrix[0]) for row in matrix)
            assert all(polynomial_unit(v.denom) for row in matrix for v in row)
            reduced_matrices[sector] = matrix
        assert selected <= set(reduced_matrices)
    else:
        relations = [[parse(v) for v in row] for row in data['relations']]
        assert len(relations) == 6 and all(len(row) == 16 for row in relations)
        assert all(polynomial_unit(v.denom) for row in relations for v in row)
        relation_matrix = DomainMatrix(relations, (6, 16), field)
        if 'rank_projection' in data:
            projection = [[parse(v) for v in row] for row in data['rank_projection']]
            assert len(projection) == 6 and all(len(row) == 16 for row in projection)
            assert all(polynomial_unit(v.denom) for row in projection for v in row)
            projection = DomainMatrix(projection, (6, 16), field)
            assert localized_unit((relation_matrix*projection.transpose()).det())
        else:
            chart = data['rank_columns']
            assert len(chart) == len(set(chart)) == 6 and all(0 <= j < 16 for j in chart)
            assert localized_unit(relation_matrix.extract(range(6), chart).det())
    words = list(product(range(4), repeat=4))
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

    def fourier(zeta):
        if zeta is None:
            basis = [orbit for orbit in orbits if len(orbit) == 4]
            index = {word: (2*i+j % 2, (-1)**(j//2))
                     for i, orbit in enumerate(basis) for j, word in enumerate(orbit)}
            rows = {i: {} for i in range(2*len(basis))}
            for a, b, c, d in words:
                if (a, b, c, d) not in index:
                    continue
                i, sign = index[a, b, c, d]
                for ell in range(6):
                    col = 16*ell+4*c+d
                    rows[i][col] = rows[i].get(col, field.zero)+sign*relations[ell][4*a+b]
            # Add sigma times the first96 columns: e0 maps to e1, e1 to -e0.
            for i in range(0, len(rows), 2):
                even, odd = dict(rows[i]), dict(rows[i+1])
                rows[i].update({96+j: -v for j, v in odd.items()})
                rows[i+1].update({96+j: v for j, v in even.items()})
            return {i: {j: v for j, v in row.items() if v}
                    for i, row in rows.items()}, 2*len(basis)
        basis = [orb for orb in orbits if zeta**len(orb) == field.one]
        index = {word: (i, j) for i, orb in enumerate(basis) for j, word in enumerate(orb)}
        rows = {i: {} for i in range(len(basis))}
        for a, b, c, d in words:
            if (a, b, c, d) not in index:
                continue
            i, j = index[a, b, c, d]
            for ell in range(6):
                col = 16*ell+4*c+d
                rows[i][col] = rows[i].get(col, field.zero)+zeta**j*relations[ell][4*a+b]
        return {i: {j: v for j, v in row.items() if v} for i, row in rows.items()}, len(basis)

    def univariate_combination(rows, candidates):
        variable = parameters.index(sp.Symbol(data['univariate_bezout_variable']))
        bound = data.get('univariate_bezout_degree', 1)
        assert isinstance(bound, int) and 0 <= bound <= 3
        for degree in range(bound+1):
            powers = [tuple(a if j == variable else 0 for j in range(len(parameters)))
                      for a in range(degree+1)]
            for _, _, column, ids, entries in sorted(candidates):
                polynomials = [poly.mul_monom(e) for poly, _ in entries for e in powers]
                def pure(e):
                    return all(v == 0 for j, v in enumerate(e) if j != variable)
                exponents = sorted({e for poly in polynomials for e in poly},
                                   key=lambda e: (pure(e), tuple(v for j, v in enumerate(e)
                                                                 if j != variable), e[variable]))
                index = {e: k for k, e in enumerate(exponents)}
                n, d = len(polynomials), len(index)
                coefficients = {k: {index[e]: v for e, v in poly.items()}
                                for k, poly in enumerate(polynomials)}
                for k in range(n):
                    coefficients[k][d+k] = ground.one
                matrix = DomainMatrix.from_dod(coefficients, (n, d+n), ground)
                reduced, pivots = matrix.rref()
                coefficients = reduced.to_dod()
                gcd, weights = sp.Poly(0, parameters[variable], domain=ground), {}
                for k, pivot in enumerate(pivots):
                    if pivot >= d:
                        continue
                    values = coefficients.get(k, {})
                    poly = ring.from_dict({e: values[index[e]] for e in exponents
                                           if values.get(index[e])})
                    if any(not pure(e) for e in poly):
                        continue
                    provenance = {q: values[d+q] for q in range(n) if values.get(d+q)}
                    polynomial = sp.Poly(poly.as_expr(), parameters[variable], domain=ground)
                    if not gcd:
                        gcd = polynomial
                        weights = {q: parse(ground.to_sympy(v)) for q, v in provenance.items()}
                    else:
                        aa, bb, gcd = sp.gcdex(gcd, polynomial)
                        aa, bb = parse(aa.as_expr()), parse(bb.as_expr())
                        weights = {q: aa*v for q, v in weights.items()}
                        for q, value in provenance.items():
                            weights[q] = weights.get(q, field.zero)+bb*parse(ground.to_sympy(value))
                    if localized_unit(parse(gcd.as_expr())):
                        break
                divisor = parse(gcd.as_expr())
                if not localized_unit(divisor):
                    continue
                row, record = {}, []
                for q, value in weights.items():
                    if not value:
                        continue
                    source, power = divmod(q, len(powers))
                    monomial = field.new(ring.from_dict({powers[power]: ground.one}))
                    multiplier = value/divisor*monomial*entries[source][1]
                    assert polynomial_unit(multiplier.denom)
                    record.append([ids[source], str(field.to_sympy(multiplier))])
                    for col, value in rows[ids[source]].items():
                        row[col] = row.get(col, field.zero)+multiplier*value
                row = {col: value for col, value in row.items() if value}
                assert row[column] == field.one
                recorded_combinations.append([column, degree, record])
                return row
        return None

    def bounded_combination(rows, active):
        if replay_queue is not None:
            if not replay_queue:
                return None
            record = replay_queue.pop(0)
            j, _, coefficients = record
            row = {}
            for i, text in coefficients:
                assert i in active
                multiplier = parse(text)
                assert polynomial_unit(multiplier.denom)
                for col, value in rows[i].items():
                    row[col] = row.get(col, field.zero)+multiplier*value
            row = {col: value for col, value in row.items() if value}
            assert row[j] == field.one
            recorded_combinations.append(record)
            return row
        bound = data.get('bounded_bezout_degree')
        pair_limit = data.get('pair_unit_terms', 0)
        assert isinstance(pair_limit, int) and 0 <= pair_limit <= 500
        if pair_limit:
            for j in sorted({j for i in active for j in rows[i]}):
                ids = sorted(i for i in active if j in rows[i] and len(rows[i][j].numer) <= pair_limit)
                entries = []
                for i in ids:
                    value = rows[i][j]
                    poly, removed = strip_unit_factors(value.numer)
                    multiplier = field.new(value.denom)/field.new(removed)/field.convert(poly.LC)
                    entries.append((i, poly.monic(), multiplier))
                for a in range(len(entries)):
                    for b in range(a):
                        ia, pa, ma = entries[a]
                        ib, pb, mb = entries[b]
                        for sign in (-1, 1):
                            unit = pa+sign*pb
                            if not polynomial_unit(unit):
                                continue
                            aa, bb = ma/field.new(unit), sign*mb/field.new(unit)
                            assert polynomial_unit(aa.denom) and polynomial_unit(bb.denom)
                            row = {col: aa*rows[ia].get(col, field.zero)+bb*rows[ib].get(col, field.zero)
                                   for col in set(rows[ia]) | set(rows[ib])}
                            row = {col: value for col, value in row.items() if value}
                            assert row[j] == field.one
                            record = [j, 0, [[ia, str(field.to_sympy(aa))], [ib, str(field.to_sympy(bb))]]]
                            recorded_combinations.append(record)
                            print(json.dumps({'sector': sector, 'stage': 'pair_unit_row', 'column': j}), flush=True)
                            return row
        if bound is None and 'univariate_bezout_variable' not in data:
            return None
        assert bound is None or (isinstance(bound, int) and 0 <= bound <= 3)
        candidates = []
        for j in sorted({j for i in active for j in rows[i]}):
            ids = sorted(i for i in active if j in rows[i])
            entries = []
            for i in ids:
                poly, removed = strip_unit_factors(rows[i][j].numer)
                multiplier = field.new(rows[i][j].denom)/field.new(removed)
                assert polynomial_unit(multiplier.denom)
                entries.append((poly, multiplier))
            candidates.append((max(sum(e) for poly, _ in entries for e in poly),
                               sum(len(poly) for poly, _ in entries), j, ids, entries))
        if 'univariate_bezout_variable' in data:
            row = univariate_combination(rows, candidates)
            if row is not None or bound is None:
                return row
        zero = (0,)*len(parameters)
        for degree in range(bound+1):
            monomials = [e for e in product(range(degree+1), repeat=len(parameters)) if sum(e) <= degree]
            for _, _, j, ids, entries in sorted(candidates):
                polynomials = [poly.mul_monom(e) for poly, _ in entries for e in monomials]
                exponents = sorted({zero} | {e for poly in polynomials for e in poly})
                index = {e: k for k, e in enumerate(exponents)}
                n = len(polynomials)
                coefficients = {k: {} for k in range(len(index))}
                for col, poly in enumerate(polynomials):
                    for e, value in poly.items():
                        coefficients[index[e]][col] = value
                coefficients[index[zero]][n] = ground.one
                matrix = DomainMatrix.from_dod(coefficients, (len(index), n+1), ground)
                reduced, pivots = matrix.rref()
                if n in pivots:
                    continue
                result, row, record = reduced.to_dod(), {}, []
                for k, col in enumerate(pivots):
                    value = result.get(k, {}).get(n, ground.zero)
                    if not value:
                        continue
                    entry, power = divmod(col, len(monomials))
                    poly = ring.from_dict({monomials[power]: value})
                    multiplier = field.new(poly)*entries[entry][1]
                    record.append([ids[entry], str(field.to_sympy(multiplier))])
                    for col, value in rows[ids[entry]].items():
                        row[col] = row.get(col, field.zero)+multiplier*value
                row = {col: value for col, value in row.items() if value}
                assert row[j] == field.one
                recorded_combinations.append([j, degree, record])
                return row
        return None

    localized_arithmetic = data.get('localized_unit_arithmetic', False)
    assert not localized_arithmetic or (rational_blocks and unit_factors is not None)
    fractional_residue = data.get('fractional_residue', False)
    assert not fractional_residue or (localized_arithmetic
                                     and not data.get('univariate_module_certificate', False)
                                     and not data.get('all_residual_minors', False))
    zero_powers = (0,)*len(unit_factors or [])
    monomials = {zero_powers: ring.one}
    profiles = {ring.one: (ground.one, zero_powers)}
    def unit_monomial(powers):
        if powers not in monomials:
            value = ring.one
            for factor, exponent in zip(unit_factors, powers):
                assert exponent >= 0
                value *= factor**exponent
            monomials[powers] = value
            profiles[value] = (ground.one, powers)
        return monomials[powers]
    def unit_profile(poly):
        if poly not in profiles:
            coefficient = poly.LC
            value = poly.quo_ground(coefficient)
            powers = []
            for factor in unit_factors:
                exponent = 0
                while True:
                    q,r = value.div(factor)
                    if r:
                        break
                    value = q
                    exponent += 1
                powers.append(exponent)
            assert value == ring.one
            profiles[poly] = (coefficient, tuple(powers))
        return profiles[poly]
    def unit_fraction(numerator, powers):
        if not numerator:
            return field.zero
        powers = list(powers)
        for j,factor in enumerate(unit_factors):
            while powers[j]:
                q,r = numerator.div(factor)
                if r:
                    break
                numerator = q
                powers[j] -= 1
        denominator = unit_monomial(tuple(powers))
        # Restore the ordinary Q-fraction normal form: primitive integral pair.
        cn, numerator = numerator.clear_denoms()
        cd, denominator = denominator.clear_denoms()
        numerator = numerator.mul_ground(cd)
        denominator = denominator.mul_ground(cn)
        common = gcd(int(numerator.content()), int(denominator.content()))
        numerator = numerator.quo_ground(common)
        denominator = denominator.quo_ground(common)
        if denominator.LC < 0:
            numerator, denominator = -numerator, -denominator
        profiles[denominator] = (denominator.LC, tuple(powers))
        return field.field.raw_new(numerator, denominator)
    def prepare_fraction(value):
        coefficient, powers = unit_profile(value.denom)
        return unit_fraction(value.numer.quo_ground(coefficient), powers)
    def divide_by_unit(value, unit):
        vc,vp = unit_profile(value.denom)
        dc,dp = unit_profile(unit.denom)
        nc,np = unit_profile(unit.numer)
        powers = tuple(a+b-c for a,b,c in zip(vp,np,dp))
        numerator = value.numer.mul_ground(dc/(vc*nc))
        numerator *= unit_monomial(tuple(max(-e,0) for e in powers))
        return unit_fraction(numerator,tuple(max(e,0) for e in powers))
    def subtract_product(value, left, right):
        vc,vp = unit_profile(value.denom)
        lc,lp = unit_profile(left.denom)
        rc,rp = unit_profile(right.denom)
        pp = tuple(a+b for a,b in zip(lp,rp))
        powers = tuple(max(a,b) for a,b in zip(vp,pp))
        numerator = (value.numer.quo_ground(vc)*unit_monomial(tuple(a-b for a,b in zip(powers,vp)))
                     -left.numer.quo_ground(lc)*right.numer.quo_ground(rc)*unit_monomial(tuple(a-b for a,b in zip(powers,pp))))
        return unit_fraction(numerator,powers)

    def leading_coefficient(value):
        numerator = ring.from_dict({powers[:pencil_index]+(0,)+powers[pencil_index+1:]: coefficient
                                    for powers, coefficient in value.numer.items()
                                    if powers[pencil_index] == 1})
        return (prepare_fraction(field.field.raw_new(numerator, value.denom))
                if numerator else field.zero)

    def reduce_leading_coefficient(rows, depth):
        active_rows = set(rows)
        active_columns = {j for row in rows.values() for j in row}
        count = 0
        while active_rows and active_columns:
            leading = {}
            for i in active_rows:
                leading[i] = {}
                for j, value in rows[i].items():
                    if j in active_columns:
                        coefficient = leading_coefficient(value)
                        if coefficient:
                            leading[i][j] = coefficient
            columns = {j for row in leading.values() for j in row}
            counts = {j: sum(j in row for row in leading.values()) for j in columns}
            choices = sorted(((len(leading[i])-1)*(counts[j]-1), len(v.numer)+len(v.denom), i, j)
                             for i in active_rows for j, v in leading[i].items())
            choice = next((entry for entry in choices
                           if localized_unit(leading[entry[2]][entry[3]])), None)
            if choice is None:
                break
            _, _, i, j = choice
            pivot = leading[i][j]
            rows[i] = {k: divide_by_unit(value, pivot) for k, value in rows[i].items()}
            assert leading_coefficient(rows[i][j]) == field.one
            for a in list(rows):
                if a == i:
                    continue
                factor = leading_coefficient(rows[a].get(j, field.zero))
                if not factor:
                    continue
                for k, value in rows[i].items():
                    new = subtract_product(rows[a].get(k, field.zero), factor, value)
                    if new:
                        rows[a][k] = new
                    else:
                        rows[a].pop(k, None)
            column_factors = {k: leading_coefficient(value) for k, value in rows[i].items()
                              if k != j and leading_coefficient(value)}
            for a in list(rows):
                value = rows[a].get(j, field.zero)
                if not value:
                    continue
                for k, factor in column_factors.items():
                    new = subtract_product(rows[a].get(k, field.zero), value, factor)
                    if new:
                        rows[a][k] = new
                    else:
                        rows[a].pop(k, None)
            assert all(leading_coefficient(rows[a].get(j, field.zero)) ==
                       (field.one if a == i else field.zero) for a in rows)
            assert all(leading_coefficient(value) == (field.one if k == j else field.zero)
                       for k, value in rows[i].items())
            active_rows.remove(i)
            active_columns.remove(j)
            count += 1
        assert all(v.numer.degree(pencil_index) <= 1 and v.denom.degree(pencil_index) <= 0
                   for row in rows.values() for v in row.values())
        remaining = sum(bool(leading_coefficient(rows[i].get(j, field.zero)))
                        for i in active_rows for j in active_columns)
        leading_history.append({'round': depth, 'leading_unit_pivots': count,
                                'remaining_leading_entries': remaining})
        print(json.dumps({'sector': sector, 'stage': 'pencil_leading_reduction',
                          **leading_history[-1]}), flush=True)
        return rows

    def unit_elimination(rows, staircase_depth=0, general_finish=False):
        preserving = pencil_index is not None and not general_finish
        if preserving:
            assert all(v.numer.degree(pencil_index) <= 1 and v.denom.degree(pencil_index) <= 0
                       for row in rows.values() for v in row.values())
        rows = {i: {j: prepare_fraction(v) if localized_arithmetic else v
                    for j,v in row.items()} for i,row in rows.items() if row}
        if data.get('pencil_staircase', False) and not general_finish:
            assert pencil_index is not None and rational_blocks and localized_arithmetic
            rows = reduce_leading_coefficient(rows, staircase_depth)
            rows = {i: row for i, row in rows.items() if row}
        active = set(rows)
        pivots, combinations = 0, 0
        while active:
            columns = {j for i in active for j in rows[i]}
            counts = {j: sum(j in rows[i] for i in active) for j in columns}
            if preserving:
                constant_rows = {i for i in active
                                 if all(v.numer.degree(pencil_index) <= 0 for v in rows[i].values())}
                constant_columns = {j for j in columns
                                    if all(rows[i][j].numer.degree(pencil_index) <= 0
                                           for i in active if j in rows[i])}
            choices = sorted(((len(rows[i])-1)*(counts[j]-1), len(v.numer)+len(v.denom), i, j)
                             for i in active for j, v in rows[i].items()
                             if not preserving or
                             (v.numer.degree(pencil_index) <= 0
                              and (i in constant_rows or j in constant_columns)))
            # Scan in the same pivot order, stopping at the first certified unit.
            choice = next((item for item in choices
                           if localized_unit(rows[item[2]][item[3]])), None)
            if choice is None:
                if preserving:
                    break
                row = bounded_combination(rows, active)
                if row is None:
                    break
                new_index = max(rows, default=-1)+1
                rows[new_index] = ({j: prepare_fraction(v) for j,v in row.items()}
                                   if localized_arithmetic else row)
                active.add(new_index)
                combinations += 1
                continue
            _, _, i, j = choice
            pivot = rows[i][j]
            row = {k: divide_by_unit(v,pivot) if localized_arithmetic else v/pivot
                   for k,v in rows[i].items() if k != j}
            active.remove(i)
            pivots += 1
            for a in list(active):
                factor = rows[a].pop(j, None)
                if factor is None:
                    continue
                for k, v in row.items():
                    old = rows[a].get(k, field.zero)
                    new = subtract_product(old,factor,v) if localized_arithmetic else old-factor*v
                    if preserving:
                        assert new.numer.degree(pencil_index) <= 1 and new.denom.degree(pencil_index) <= 0
                    if new:
                        rows[a][k] = new
                    else:
                        rows[a].pop(k, None)
                if not rows[a]:
                    active.remove(a)
        if data.get('pencil_staircase', False):
            print(json.dumps({'sector': sector, 'stage': 'general_unit_finish' if general_finish
                              else 'pencil_constant_reduction',
                              'round': staircase_depth, 'removed_unit_pivots': pivots}), flush=True)
        if data.get('pencil_staircase', False) and pivots and active and not general_finish:
            next_pivots, next_combinations, matrix = unit_elimination(
                {i: rows[i] for i in active}, staircase_depth+1)
            return pivots+next_pivots, combinations+next_combinations, matrix
        if data.get('pencil_general_finish', False) and active and not general_finish:
            assert pencil_index is not None
            next_pivots, next_combinations, matrix = unit_elimination(
                {i: rows[i] for i in active}, staircase_depth+1, True)
            return pivots+next_pivots, combinations+next_combinations, matrix
        ids = [i for i in sorted(active) if rows[i]]
        columns = sorted({j for i in ids for j in rows[i]})
        matrix = []
        for i in ids:
            row = [rows[i].get(j, field.zero) for j in columns]
            if fractional_residue:
                matrix.append(row)
                continue
            if localized_arithmetic:
                powers = tuple(max(unit_profile(v.denom)[1][j] for v in row)
                               for j in range(len(unit_factors)))
                denominator = unit_monomial(powers)
                row = [v.numer.quo_ground(unit_profile(v.denom)[0])
                       *unit_monomial(tuple(a-b for a,b in zip(powers,unit_profile(v.denom)[1])))
                       for v in row]
                for factor in unit_factors:
                    while True:
                        divisions = [v.div(factor) for v in row]
                        if any(remainder for _,remainder in divisions):
                            break
                        row = [q for q,_ in divisions]
                matrix.append(row)
                continue
            denominator = ring.one
            for value in row:
                assert polynomial_unit(value.denom)
                denominator = denominator.lcm(value.denom)
            row = [v.numer*denominator.exquo(v.denom) for v in row]
            # Remove only common units, preserving every allowed fiber.
            _, divisor = strip_unit_factors(next(v for v in row if v))
            for value in row:
                if divisor.is_ground:
                    break
                if value:
                    divisor = divisor.gcd(value)
            assert polynomial_unit(divisor)
            matrix.append([v.exquo(divisor) for v in row])
        if preserving:
            assert all((v.numer.degree(pencil_index) <= 1 and v.denom.degree(pencil_index) <= 0)
                       if fractional_residue else v.degree(pencil_index) <= 1
                       for row in matrix for v in row)
        return pivots, combinations, matrix

    prime, imag = data['prime'], data['sqrt_minus_one']
    assert sp.isprime(prime) and prime > 3 and (imag*imag+1) % prime == 0

    def scalar_mod(value):
        return int(value.numerator)*pow(int(value.denominator), -1, prime) % prime

    def evaluate(poly, values):
        answer = 0
        for powers, c in poly.items():
            term = scalar_mod(c) if rational_blocks else (scalar_mod(c.x)+imag*scalar_mod(c.y)) % prime
            for a, e in zip(values, powers):
                term = term*pow(a, e, prime) % prime
            answer += term
        return answer % prime

    def evaluate_entry(value, values):
        if not fractional_residue:
            return evaluate(value, values)
        return evaluate(value.numer, values)*pow(evaluate(value.denom, values), -1, prime) % prime

    def prepare_minor(matrix):
        if fractional_residue:
            cleared = []
            for row in matrix:
                powers = tuple(max(unit_profile(value.denom)[1][j] for value in row)
                               for j in range(len(unit_factors)))
                denominator = unit_monomial(powers)
                new_row = [value.numer.quo_ground(unit_profile(value.denom)[0])
                           *unit_monomial(tuple(a-b for a,b in zip(powers,unit_profile(value.denom)[1])))
                           for value in row]
                assert all(a*value.denom == value.numer*denominator for a,value in zip(new_row,row))
                cleared.append(new_row)
            matrix = cleared
        terms_before = sum(len(value) for row in matrix for value in row)
        if data.get('normalize_selected_minors', False):
            assert unit_factors is not None
            matrix, _, _ = normalize_unit_minor(matrix, unit_factors)
        return matrix, {'terms_before_unit_normalization': terms_before,
                        'terms_after_unit_normalization': sum(len(value) for row in matrix for value in row)}

    def rank_chart(matrix):
        matrix = [row[:] for row in matrix]
        ids = list(range(len(matrix)))
        rows, columns = [], []
        n = 0
        for j in range(len(matrix[0])):
            i = next((i for i in range(n, len(matrix)) if matrix[i][j]), None)
            if i is None:
                continue
            matrix[n], matrix[i] = matrix[i], matrix[n]
            ids[n], ids[i] = ids[i], ids[n]
            rows.append(ids[n])
            columns.append(j)
            inverse = pow(matrix[n][j], -1, prime)
            matrix[n] = [a*inverse % prime for a in matrix[n]]
            for k in range(n+1, len(matrix)):
                value = matrix[k][j]
                if value:
                    matrix[k] = [(a-value*b) % prime for a, b in zip(matrix[k], matrix[n])]
            n += 1
            if n == len(matrix):
                break
        return rows, columns

    def singular_poly(poly):
        terms = []
        for powers, c in sorted(poly.items()):
            term = '('+str(c)+')' if rational_blocks else '('+str(c.x)+'+('+str(c.y)+')*i)'
            for j, e in enumerate(powers):
                if e:
                    term += f'*(p{j}^{e})'
            terms.append(term)
        return '+'.join(terms) or '0'

    unit_product = ring.one
    for value in units:
        unit_product *= value.numer
    expected = data['expected_ranks']
    assert len(expected) == number_of_blocks
    results = []
    pencil_records = []
    pencil_exports = []
    minor_exports = []
    recorded_by_sector = {}
    characters = ([field.one, None, -field.one] if rational_blocks
                  else [field.one, parse('I'), -field.one, parse('-I')])
    for sector, zeta in enumerate(characters):
        if sector not in selected:
            continue
        replay_queue = (list(data['bezout_certificate'][str(sector)])
                        if 'bezout_certificate' in data else None)
        recorded_combinations = []
        character_label = '{i,-i}' if zeta is None else str(field.to_sympy(zeta))
        if supplied_blocks is None:
            rows, dimension = fourier(zeta)
        else:
            supplied = reduced_matrices[sector]
            rows = {i: {j: value for j, value in enumerate(row) if value}
                    for i, row in enumerate(supplied)}
            dimension = len(supplied)
        leading_history = []
        pivots, combinations, matrix = unit_elimination(
            rows, general_finish=data.get('general_elimination_from_start', False))
        if pencil_index is not None:
            numerator_degree = max((int(value.numer.degree(pencil_index) if fractional_residue
                                        else value.degree(pencil_index)) for row in matrix
                                    for value in row if value), default=0)
            denominator_degree = max((int(value.denom.degree(pencil_index)) for row in matrix
                                      for value in row if value), default=0) if fractional_residue else 0
            pencil_records.append({'sector': sector, 'unit_pivots': pivots,
                                   'rows': len(matrix), 'columns': len(matrix[0]) if matrix else 0,
                                   'degree_bound': numerator_degree if denominator_degree == 0 else None,
                                   'numerator_degree': numerator_degree, 'denominator_degree': denominator_degree,
                                   'matrix_representation': 'rational_functions' if fractional_residue else 'polynomials',
                                   'target_residual_rank': max(expected[sector]-pivots, 0),
                                   'leading_stages': leading_history})
            if save_pencil:
                pencil_exports.append(pencil_records[-1] | {
                    'matrix': [[str(value) for value in row] for row in matrix]})
        assert replay_queue is None or not replay_queue
        recorded_by_sector[str(sector)] = recorded_combinations
        if save_bezout:
            Path(save_bezout).write_text(json.dumps(recorded_by_sector, indent=2)+'\n')
        residual = expected[sector]-pivots
        if residual <= 0 or data.get('unit_elimination_only', False):
            results.append({'character': character_label, 'dimension': dimension,
                            'unit_pivots': pivots, 'bezout_combinations': combinations,
                            'rank_lower_bound': pivots, 'residual_minor_size': max(residual, 0),
                            'minor_cover': []})
            print(json.dumps({'sector': sector, 'unit_pivots': pivots,
                              'bezout_combinations': combinations,
                              'remaining_rank': max(residual, 0),
                              'result': 'PASS' if residual <= 0 else 'PARTIAL'}), flush=True)
            continue
        assert 0 < residual <= min(len(matrix), len(matrix[0]))
        if data.get('univariate_module_certificate', False):
            assert len(parameters) == 1
            script = ('ring base=(0,i),(p0),dp; minpoly=i^2+1; option(redSB);\n'
                      + 'poly certificate_gcd=0;\n')
            projections = []
            for k, sample in enumerate(data['samples']):
                values = sample['values']
                assert len(values) == 1 and evaluate(unit_product, values)
                ii = list(range(len(matrix)))
                if 'shuffle_seed' in sample:
                    random.Random(sample['shuffle_seed']).shuffle(ii)
                a, b = rank_chart([[evaluate(matrix[i][j], values)
                                   for j in range(len(matrix[0]))] for i in ii])
                assert len(b) == residual
                a = [ii[i] for i in a]
                entries = [singular_poly(matrix[i][j]) for i in a
                           for j in range(len(matrix[0]))]
                script += f'matrix N{k}[{residual}][{len(matrix[0])}]='+','.join(entries)+';\n'
                script += (f'module M{k}=N{k}; module B{k}=std(M{k});\n'
                           f'if(size(B{k})!={residual}){{print("UNCERTIFIED basis size");exit;}}\n'
                           f'matrix C{k}=lift(M{k},B{k}); matrix E{k}=N{k}*C{k}-matrix(B{k});\n'
                           f'ideal J{k}=ideal(E{k});'
                           f'if(size(J{k})!=0){{print("UNCERTIFIED product identity");exit;}}\n'
                           f'poly d{k}=det(matrix(B{k}));'
                           f'certificate_gcd=gcd(certificate_gcd,d{k});\n'
                           'poly unit_common=gcd(certificate_gcd,('
                           + singular_poly(unit_product)+'));\n'
                           'while(deg(unit_common)>0){certificate_gcd=certificate_gcd/unit_common;'
                           'unit_common=gcd(certificate_gcd,('+singular_poly(unit_product)+'));}\n'
                           f'if(deg(certificate_gcd)==0 && certificate_gcd!=0)'
                           f'{{print("CERTIFIED {k+1}");exit;}}\n'
                           'kill unit_common;\n')
                projections.append(a)
            script += 'print("UNCERTIFIED");exit;\n'
            print(json.dumps({'sector': sector, 'unit_pivots': pivots,
                              'residual_rank': residual, 'stage': 'univariate_module_cover'}), flush=True)
            with tempfile.TemporaryDirectory(prefix='nc-p3-fourier-module-') as temporary:
                path = Path(temporary)/'certificate.sing'
                path.write_text(script)
                result = subprocess.run(['Singular', '-q', str(path)], capture_output=True,
                                        text=True, check=True)
            assert '?' not in result.stdout and 'UNCERTIFIED' not in result.stdout, result.stdout
            markers = [line for line in result.stdout.splitlines() if line.startswith('CERTIFIED ')]
            assert len(markers) == 1, result.stdout+result.stderr
            count = int(markers[0].split()[1])
            results.append({'character': character_label, 'dimension': dimension,
                            'unit_pivots': pivots, 'bezout_combinations': combinations,
                            'rank_lower_bound': expected[sector],
                            'module_product_identities': True,
                            'univariate_module_cover': projections[:count]})
            print(json.dumps({'sector': sector, 'module_count': count,
                              'rank_lower_bound': expected[sector], 'result': 'PASS'}), flush=True)
            continue
        localized_elimination = data.get('localized_elimination_certificate', False)
        native_determinants = data.get('native_determinants', False)
        assert not native_determinants or rational_blocks
        divisorial_only = data.get('divisorial_rank_drop_only', False)
        assert not divisorial_only or (native_determinants
                                      and not data.get('all_residual_minors', False))
        compute_minors_only = data.get('compute_selected_minors_only', False)
        assert not compute_minors_only or (native_determinants
                                          and not data.get('all_residual_minors', False)
                                          and not divisorial_only)
        zero_witness = data.get('minor_zero_witness')
        if zero_witness is not None:
            assert native_determinants and len(zero_witness) == len(parameters)
            from flint import fmpq, fmpq_mat, fmpq_mpoly_ctx
            witness_context = fmpq_mpoly_ctx.get([str(g) for g in ring.gens], ordering='lex')
            witness_values = {j: fmpq(str(sp.Rational(value)))
                              for j, value in enumerate(zero_witness)}

            def at_witness(poly):
                specialized = witness_context.from_dict(dict(poly)).subs(witness_values).to_dict()
                assert all(not any(powers) for powers in specialized)
                return specialized.get((0,)*len(parameters), fmpq(0))

            assert all(at_witness(unit.numer) for unit in units)
        coefficients = '0' if native_determinants else '(0,i)'
        extension = '' if native_determinants else 'minpoly=i^2+1;'
        if localized_elimination:
            variables = ','.join(f'p{j}' for j in reversed(range(len(parameters))))
            script = f'ring base={coefficients},({variables}),lp; {extension}\nideal cert=0;\n'
        else:
            script = (f'ring base={coefficients},('+','.join(f'p{j}' for j in range(len(parameters)))
                      +f',u),dp; {extension}\n'
                      +'ideal cert=u*('+singular_poly(unit_product)+')-1;\n')
        minors = []
        exported_polynomials = []
        determinant_gcd = None
        for k, sample in enumerate([] if data.get('all_residual_minors', False) else data['samples']):
            values = sample['values']
            assert len(values) == len(parameters)
            assert evaluate(unit_product, values)
            if 'rows' in sample or 'columns' in sample:
                a, b = sample['rows'], sample['columns']
                assert len(a) == len(set(a)) == len(b) == len(set(b)) == residual
                assert all(0 <= i < len(matrix) for i in a)
                assert all(0 <= j < len(matrix[0]) for j in b)
            else:
                ii, jj = list(range(len(matrix))), list(range(len(matrix[0])))
                if 'shuffle_seed' in sample:
                    random.Random(sample['shuffle_seed']).shuffle(ii)
                    random.Random(sample['shuffle_seed']+25).shuffle(jj)
                a, b = rank_chart([[evaluate_entry(matrix[i][j], values) for j in jj] for i in ii])
                assert len(b) == residual
                a, b = [ii[i] for i in a], [jj[j] for j in b]
            selected_matrix, normalization = prepare_minor([[matrix[i][j] for j in b] for i in a])
            if zero_witness is not None:
                specialized_matrix = fmpq_mat([[at_witness(value) for value in row]
                                              for row in selected_matrix])
                assert specialized_matrix.det() == 0
                normalization['allowed_zero_witness'] = zero_witness
            if native_determinants:
                from exact_mpoly_backend import flint_determinant
                determinant = flint_determinant(selected_matrix)
                if not determinant:
                    assert 'rows' in sample and 'columns' in sample
                    print(json.dumps({'sector': sector, 'identically_zero_explicit_minor': k}), flush=True)
                    continue
                normalization['determinant_terms'] = len(determinant)
                determinant, _ = strip_unit_factors(determinant)
                normalization['stripped_determinant_terms'] = len(determinant)
                if save_minors:
                    exported_polynomials.append({'rows': a, 'columns': b,
                                                 'polynomial': str(determinant)})
                if divisorial_only:
                    determinant_gcd = (determinant if determinant_gcd is None
                                       else determinant_gcd.gcd(determinant))
                    normalization['determinant_gcd_terms'] = len(determinant_gcd)
                script += f'poly d{k}='+singular_poly(determinant)+f';\ncert=cert,d{k};\n'
            else:
                entries = [singular_poly(value) for row in selected_matrix for value in row]
                script += f'matrix N{k}[{residual}][{residual}]='+','.join(entries)+';\n'
                script += (f'poly d{k}=det(N{k}); poly h{k}=gcd(d{k},('+singular_poly(unit_product)+')); '
                           f'while(deg(h{k})>0){{d{k}=d{k}/h{k};h{k}=gcd(d{k},('
                           +singular_poly(unit_product)+'));} '
                           f'cert=cert,d{k};\n')
            minors.append({'rows': a, 'columns': b, **normalization})
            print(json.dumps({'sector': sector, 'selected_minor': k, **normalization}), flush=True)
            if divisorial_only and determinant_gcd.is_ground:
                break
        if save_minors:
            minor_exports.append({'sector': sector, 'unit_pivots': pivots,
                                  'required_residual_rank': residual,
                                  'minors': exported_polynomials})
            Path(save_minors).write_text(json.dumps({
                'parameters': data['parameters'], 'unit_polynomials': data['unit_polynomials'],
                'blocks': minor_exports,
                'limits': 'Exact selected determinants up to allowed units; no full covering claim.'}, indent=2)+'\n')
        if compute_minors_only:
            results.append({'character': character_label, 'dimension': dimension,
                            'unit_pivots': pivots, 'rank_lower_bound': pivots,
                            'residual_minor_size': residual, 'selected_minors': minors,
                            'full_rank_at_every_point': 'not_certified'})
            print(json.dumps({'sector': sector, 'selected_minor_count': len(minors),
                              'result': 'PARTIAL_SELECTED_MINORS'}), flush=True)
            continue
        if divisorial_only:
            assert determinant_gcd is not None and determinant_gcd.is_ground and determinant_gcd
            results.append({'character': character_label, 'dimension': dimension,
                            'unit_pivots': pivots, 'rank_lower_bound': pivots,
                            'residual_minor_size': residual, 'selected_minors': minors,
                            'divisorial_rank_drop_excluded': True,
                            'full_rank_at_every_point': 'not_certified'})
            print(json.dumps({'sector': sector, 'selected_minor_count': len(minors),
                              'result': 'PASS_NO_DIVISOR'}), flush=True)
            continue
        all_minor_count = 0
        if data.get('all_residual_minors', False):
            all_minor_count = comb(len(matrix), residual)*comb(len(matrix[0]), residual)
            assert all_minor_count <= 50000
            entries = [singular_poly(value) for row in matrix for value in row]
            script += f'matrix allN[{len(matrix)}][{len(matrix[0])}]='+','.join(entries)+';\n'
            script += f'ideal allMinors=minor(allN,{residual}); cert=cert+allMinors;\n'
        if localized_elimination:
            lift_check = ''
            if data.get('verify_localized_lift', False):
                lift_check = ('matrix witness=lift(cert,ideal(covered[j])); poly reconstructed=0; int q;'
                              'for(q=1;q<=nrows(witness);q++){reconstructed=reconstructed+cert[q]*witness[q,1];}'
                              'if(reconstructed!=covered[j]){print("UNCERTIFIED lift identity");exit;}')
            script += ('ideal covered=std(cert); int j; poly g; poly factor;\n'
                       'for(j=1;j<=size(covered);j++){g=covered[j];if(g==0){continue;}\n'
                       'factor=gcd(g,('+singular_poly(unit_product)+'));\n'
                       'while(deg(factor)>0){g=g/factor;factor=gcd(g,('
                       +singular_poly(unit_product)+'));}\n'
                       f'if(deg(g)==0){{{lift_check}print("CERTIFIED {len(minors)} LOCALIZED "+string(deg(covered[j])));exit;}}}}\n'
                       'print("UNCERTIFIED");exit;\n')
        else:
            script += ('ideal covered=std(cert);if(size(covered)==1 && covered[1]==1)'
                       +f'{{print("CERTIFIED {len(minors)}");exit;}}'
                       +'print("UNCERTIFIED");exit;\n')
        print(json.dumps({'sector': sector, 'unit_pivots': pivots,
                          'bezout_combinations': combinations,
                          'residual_minor_size': residual, 'stage': 'exact_minor_cover'}), flush=True)
        with tempfile.TemporaryDirectory(prefix='nc-p3-fourier-') as temporary:
            path = Path(temporary)/'certificate.sing'
            path.write_text(script)
            result = subprocess.run(['Singular', '-q', str(path)], capture_output=True, text=True, check=True)
        assert '?' not in result.stdout and 'UNCERTIFIED' not in result.stdout, result.stdout
        markers = [line for line in result.stdout.splitlines() if line.startswith('CERTIFIED ')]
        assert len(markers) == 1, result.stdout+result.stderr
        count = int(markers[0].split()[1])
        results.append({'character': character_label, 'dimension': dimension,
                        'unit_pivots': pivots, 'rank_lower_bound': expected[sector],
                        'bezout_combinations': combinations,
                        'residual_minor_size': residual, 'minor_cover': minors[:count],
                        'all_residual_minor_count_upper_bound': all_minor_count,
                        'localized_basis_unit_degree': int(markers[0].split()[3])
                        if localized_elimination else None,
                        'localized_lift_identity': bool(localized_elimination
                                                       and data.get('verify_localized_lift', False))})
        print(json.dumps({'sector': sector, 'selected_minor_count': count,
                          'all_minor_count_upper_bound': all_minor_count, 'result': 'PASS'}), flush=True)
    upper = 256-sum(record['rank_lower_bound'] for record in results)
    complete = all(record['rank_lower_bound'] >= expected[sector]
                   for sector, record in zip(sorted(selected), results))
    no_divisor = all(record['rank_lower_bound'] >= expected[sector]
                     or record.get('divisorial_rank_drop_excluded', False)
                     for sector, record in zip(sorted(selected), results))
    if save_bezout:
        Path(save_bezout).write_text(json.dumps(recorded_by_sector, indent=2)+'\n')
    if save_pencil:
        Path(save_pencil).write_text(json.dumps({
            'parameters': data['parameters'], 'unit_polynomials': data['unit_polynomials'],
            'pencil_variable': pencil_name, 'blocks': pencil_exports,
            'identity': 'rank(input)=unit_pivots+rank(matrix) on the entire allowed domain',
            'input_kind': 'supplied_matrix' if supplied_blocks is not None else 'relation_fourier_block',
            'limits': 'Target residual ranks are required ranks, not certified ranks.'}, indent=2)+'\n')
    return {'field': 'Q' if rational_blocks else 'Q(i)', 'parameters': data['parameters'],
            'unit_polynomials': data['unit_polynomials'], 'character_certificates': results,
            'certified_sectors': sorted(selected),
            'pencil_reduction': pencil_records,
            'four_vertex_cyclic_quotient_dimension_upper_bound': upper
            if supplied_blocks is None and len(selected) == number_of_blocks
            and not data.get('divisorial_rank_drop_only', False) else None,
            'input_kind': 'supplied_matrix' if supplied_blocks is not None else 'relation_fourier_block',
            'limits': 'Rank lower bounds only; no AS or component membership inferred from finite calculations.',
            'result': 'PASS' if complete else ('PASS_NO_DIVISOR' if no_divisor else 'PARTIAL')}


def triangular_rank_two(data, sector, upper_rows, upper_columns, values):
    blocks = [b for b in data['blocks'] if b['sector'] == sector]
    assert len(blocks) == 1
    matrix = blocks[0]['matrix']
    assert matrix and matrix[0] and all(len(row) == len(matrix[0]) for row in matrix)
    upper_rows, upper_columns = sorted(set(upper_rows)), sorted(set(upper_columns))
    assert upper_rows and all(0 <= i < len(matrix) for i in upper_rows)
    assert upper_columns and all(0 <= j < len(matrix[0]) for j in upper_columns)
    lower_rows = [i for i in range(len(matrix)) if i not in upper_rows]
    lower_columns = [j for j in range(len(matrix[0])) if j not in upper_columns]
    assert lower_rows and lower_columns
    assert all(matrix[i][j] == '0' for i in upper_rows for j in lower_columns)
    records = []
    for name, rows, columns in [('upper', upper_rows, upper_columns),
                                ('lower', lower_rows, lower_columns)]:
        rows = [i for i in rows if any(matrix[i][j] != '0' for j in columns)]
        columns = [j for j in columns if any(matrix[i][j] != '0' for i in rows)]
        small = [[matrix[i][j] for j in columns] for i in rows]
        assert small and small[0]
        samples = [{'values': values, 'rows': [i], 'columns': [j]}
                   for i, row in enumerate(small) for j, value in enumerate(row) if value != '0']
        request = dict(parameters=data['parameters'], unit_polynomials=data['unit_polynomials'],
                       input_reduced_blocks=[{'sector': 0, 'matrix': small}], expected_ranks=[1, 0, 0],
                       rational_character_blocks=True, factor_unit_polynomials=True,
                       localized_unit_arithmetic=True, fractional_residue=True,
                       native_rational_input=True, native_determinants=True,
                       normalize_selected_minors=True, localized_elimination_certificate=True,
                       verify_localized_lift=True, prime=97, sqrt_minus_one=22, samples=samples)
        answer = certificate(request, sectors=[0])
        assert answer['result'] == 'PASS'
        record = answer['character_certificates'][0]
        records.append({'block': name, 'rows': rows, 'columns': columns,
                        'rank_lower_bound': record['rank_lower_bound'],
                        'unit_pivots': record['unit_pivots'],
                        'localized_basis_unit_degree': record.get('localized_basis_unit_degree'),
                        'localized_lift_identity': record.get('localized_lift_identity', False)})
    return {'result': 'PASS', 'input_sector': sector, 'zero_block': 'PASS',
            'supplied_residual_rank_lower_bound': 2, 'blocks': records,
            'limits': 'Prior reduction is a separate dependency; no AS or original quotient inference.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', required=True)
    parser.add_argument('--save-bezout', help='Write optional exact row-combination replay data outside the repository.')
    parser.add_argument('--save-pencil', help='Write checked reduced pencils to an external temporary file.')
    parser.add_argument('--save-minors', help='Write checked native selected determinants to an external temporary file.')
    parser.add_argument('--sector', action='append', type=int, choices=range(4),
                        help='Verify only this character, repeatable; partial runs assert no total quotient bound.')
    parser.add_argument('--flint', action='store_true',
                        help='Use exact FLINT multivariate Q/ZZ polynomial arithmetic (optional dependency).')
    parser.add_argument('--triangular-rows', nargs='+', type=int)
    parser.add_argument('--triangular-columns', nargs='+', type=int)
    parser.add_argument('--triangular-values', nargs='+', type=int)
    args = parser.parse_args()
    if args.flint:
        from exact_mpoly_backend import flint_polynomials
    with flint_polynomials() if args.flint else nullcontext():
        data = json.loads(Path(args.input).read_text())
        if args.triangular_rows is not None:
            assert args.sector is not None and len(args.sector) == 1
            assert args.triangular_columns is not None and args.triangular_values is not None
            assert not (args.save_bezout or args.save_pencil or args.save_minors)
            answer = triangular_rank_two(data, args.sector[0], args.triangular_rows,
                                         args.triangular_columns, args.triangular_values)
        else:
            assert args.triangular_columns is None and args.triangular_values is None
            answer = certificate(data, args.save_bezout, args.sector, args.save_pencil, args.save_minors)
        print(json.dumps(answer, indent=2))
