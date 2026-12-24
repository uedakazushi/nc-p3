"""Geometric indexed comparison and minimum period from rational edges alone.

One input asks for the period. Two inputs ask for isomorphism without a shift.
Use --up-to-shift with two inputs to list all matching target offsets modulo four.
Each input is a JSON object with a six by sixteen array named rows. An edge
must admit AS completion. Point fields need not agree, even up to isomorphism.
"""
from __future__ import annotations

import argparse
from functools import cached_property, lru_cache
import json
from pathlib import Path

from flint import fmpq, fmpq_poly, fmpq_mat

from edge_adjoint import adjoint_maps, operator, signed_pairs
from edge_classes import classify
from edge_completion import complete
from edge_corner import (ID, PAIRS, compare, constraints, equations, partner,
                         transpose as matrix_transpose)
from edge_etale import _symmetrizers, finite_maps
from edge_field import I, ZERO, Linear, edges_of, rotate, transpose
from edge_odd import OddMaps, graded_relations, odd_maps
from edge_opposite import OppositeMaps, descend, two_relations
from edge_outer import minimal_window
from edge_sites import load_rows
from edge_spectrum import Maps, spectrum
from edge_two_classes import two_classes as classify_two
from indexed_comparison import polar


RATIONAL = Linear(fmpq_poly([0, 1]))


def _entry(v):
    return fmpq_poly([fmpq(x) for x in v])


def _rational(x):
    if x.degree() > 0:
        raise ArithmeticError('Inconsistent descent to the input field')
    return x[0]


def _equations(a, b):
    # Unknown u with u*a = b*u. Each matrix is a list in row-major order.
    for i, j in PAIRS:
        yield [(a[4*d+j] if i == c else ZERO)-(b[4*i+c] if j == d else ZERO)
               for c, d in PAIRS]


def _intertwiners(source, target, field):
    rows = (row for a, b in zip(source, target, strict=True) for row in _equations(a, b))
    return field.kernel(rows, 16)


def _inner(rows):
    return [{i: fmpq_poly(fmpq(str(c))) for i, c in enumerate(row) if c} for row in rows.tolist()]


def _dimension(edge):
    # Infinitesimal orbit of the edge under the two inner frame changes.
    a = constraints(edge, edge, RATIONAL)
    # Use the same annihilator basis for both sides, transposed for the second test.
    right = equations(ID, a, RATIONAL)
    left = equations(ID, [(matrix_transpose(x), matrix_transpose(y)) for x, y in a], RATIONAL)
    return fmpq_mat([[_rational(x) for x in l+r] for l, r in zip(left, right)]).rank()


def _product(a, bt, modulus):
    return [[sum((x*y for x, y in zip(row, col)), ZERO) % modulus for col in bt] for row in a]


class Edge:
    """The indices of the given six-plane are always 1 and 2."""

    def __init__(self, rows, *, use_places=True):
        data = complete(rows, use_places=use_places, window=True)
        if not data['geometric_as']:
            raise ValueError('Input edge does not admit geometric AS completion')
        self.inner = _inner(rows)
        self.field = Linear(_entry(data['modulus']))
        self.top = [_entry(x) for x in data['tensor']]
        self.edges = edges_of(self.top, self.field)
        self.finite = data['finite']
        self.degree = self.field.degree

    @cached_property
    def dimension(self):
        return _dimension(self.inner)

    @cached_property
    def dual(self):
        return [x % self.field.q for x in polar(self.top)]

    @cached_property
    def quartic(self):
        return sum((x*y for x, y in zip(self.top, self.dual)), ZERO) % self.field.q

    @lru_cache(maxsize=8)
    def polar_cut(self, i):
        if not self.quartic:
            return ()
        field = self.field
        v, dual = self.top, self.dual
        for _ in range(i):
            v, dual = rotate(v), rotate(dual)

        def square(x):
            return [x[j:j+16] for j in range(0, 256, 16)]

        inv = field.inverse(self.quartic)
        m = _product(square(v), square(dual), field.q)
        return [[field.times(x, inv) for x in row] for row in m]

    @lru_cache(maxsize=8)
    def matrices(self, i):
        m = self.polar_cut(i)
        if not m:
            return ()
        field = self.field
        mt = transpose(m)
        power, result = m, []
        for _ in (2, 3, 4):
            power = _product(power, mt, field.q)
            c = [sum((power[4*a+k][4*b+k] for k in I), ZERO) for a, b in PAIRS]
            if i in (1, 2):
                for x in c:
                    _rational(x)
            result.append(c)
        return result

    @lru_cache(maxsize=8)
    def signature(self, i):
        entries = []
        for c in self.matrices(i):
            entries.append(_rational(sum((c[5*k] for k in I), ZERO)))
            entries.append(_rational(sum((c[4*a+b]*c[4*b+a] for a, b in PAIRS), ZERO)
                                     % self.field.q))
        return tuple(entries)

    def _spaces(self, other):
        if self.finite != other.finite or self.dimension != other.dimension:
            return None
        if not all(self.signature(i) == other.signature(i) for i in I):
            return None
        return [_intertwiners(self.matrices(i), other.matrices(i), RATIONAL) for i in (1, 2)]

    def _rational_maps(self, other, i, spaces):
        """At position 1 use the original rational frame, even for a larger point field."""
        target = other.inner if i == 1 else other.edges[i]
        if i != 1 and other.degree != 1:
            raise ValueError('A split target edge is required')
        data = spectrum(self.inner, target, *spaces, RATIONAL)
        if data is not None or not self.quartic or not other.quartic:
            return data
        inverse = _intertwiners(other.matrices(i), self.matrices(1), RATIONAL)
        return adjoint_maps(operator(self, 1), operator(other, i), self.inner, target,
                            spaces[0], inverse, RATIONAL,
                            mixed=lambda: (operator(self, 1, True), operator(other, i, True)))

    def _shift_test(self, other, i, spaces):
        if not all(spaces):
            return False
        if other.degree == 1:
            result = self._rational_maps(other, i, spaces)
            if result is not None:
                return bool(result.count)
        elif len(spaces[0]) > 1:
            pairs = signed_pairs(operator(self, 1), operator(other, i), self.inner,
                                 other.edges[i], spaces[0], other.field)
            if pairs is not None:
                return bool(pairs)
        return None

    @cached_property
    def _group(self):
        return self._projective_maps(self)

    def projective_maps(self, other):
        """All geometric maps, or None if the isomorphism scheme has positive dimension."""
        return self._group if self is other else self._projective_maps(other)

    def _projective_maps(self, other):
        spaces = self._spaces(other)
        if spaces is None:
            return Maps.empty()
        if self.dimension < 30:
            return None if self.isomorphic(other) else Maps.empty()
        answer = self._rational_maps(other, 1, spaces)
        if answer is not None:
            return answer
        return finite_maps(self.inner, other.inner, RATIONAL, *spaces)

    def isomorphic(self, other):
        """All comparisons between the two completed edges take place over QQ."""
        if partner(ID, constraints(self.inner, other.inner, RATIONAL), RATIONAL) is not None:
            return True
        spaces = self._spaces(other)
        if spaces is None:
            return False
        if min(map(len, spaces)) > 1:
            data = self._rational_maps(other, 1, spaces)
            if data is not None:
                return bool(data.count)
        return compare(self.inner, other.inner, RATIONAL, *spaces)

    def neighbor_maps(self, other, shift=1):
        """All odd-shift maps on the common input position, or None for positive dimension."""
        if shift not in (1, 3):
            raise ValueError('Expected 1 or 3 as the neighbor offset')
        if (self.finite != other.finite or self.dimension != other.dimension
                or not all(self.signature(i) == other.signature((i+shift) % 4) for i in I)):
            return OddMaps.empty(shift)
        if self.dimension < 30:
            same = self.minimum_period() == 1 if self is other else self._matches_offset(other, shift)
            return None if same else OddMaps.empty(shift)
        # If the target is symmetrizable, one constant symmetric window
        # supplies both odd shifts directly in the two input frames.
        sym = _symmetrizers(other.inner)
        if len(sym) == 1 and sym[0].det():
            return OddMaps.from_pair(shift, self.projective_maps(other), sym[0])
        spaces = [_intertwiners(self.matrices(i), other.matrices((i+shift) % 4), other.field)
                  for i in (1, 2)]
        if other.degree == 1:
            data = self._rational_maps(other, (1+shift) % 4, spaces)
            if data is not None:
                return OddMaps.from_pair(shift, data)
        return odd_maps(self.inner, other.edges[(1+shift) % 4], other.field, *spaces, shift)

    def opposite_maps(self, other):
        """All two-shift comparisons, without a marked point in their residue fields."""
        if (self.finite != other.finite or self.dimension != other.dimension
                or not all(self.signature(i) == other.signature((i+2) % 4) for i in I)):
            return OppositeMaps.empty()
        if self.dimension < 30:
            same = self.minimum_period() != 4 if self is other else self._matches_offset(other, 2)
            return None if same else OppositeMaps.empty()
        sym = _symmetrizers(other.inner)
        if len(sym) == 1 and sym[0].det():
            return OppositeMaps.split(self.projective_maps(other), other.inner, 'alternating')
        spaces = [_intertwiners(self.matrices(i), other.matrices((i+2) % 4), other.field)
                  for i in (1, 2)]
        if not all(spaces):
            return OppositeMaps.empty()
        if other.degree == 1:
            data = self._rational_maps(other, 3, spaces)
            if data is None:
                data = finite_maps(self.inner, other.edges[3], RATIONAL, *spaces)
            return OppositeMaps.split(data, other.edges[3])
        pairs = signed_pairs(operator(self, 1), operator(other, 3), self.inner,
                             other.edges[3], spaces[0], other.field) if len(spaces[0]) > 1 else None
        return descend(self.inner, other, *spaces, pairs)

    def period_degrees(self, *, neighbors=None, opposite=None):
        """Minimum extension degree for each period, with the given six-plane fixed."""
        if self.dimension < 30:
            return None

        def degree(maps):
            return min((q.degree() for q, _ in maps.polynomial.factor()[1]), default=None)

        if neighbors is None:
            neighbors = self.neighbor_maps(self)
        one = degree(neighbors)
        if one == 1:
            return [1, 1, 1]
        if opposite is None:
            opposite = self.opposite_maps(self)
        two = degree(opposite)
        if one is not None and (two is None or two > one):
            raise ArithmeticError('A one-periodic presentation must also be two-periodic')
        four = 1 if two == 1 else minimal_window(self.field, self.top)[0].degree
        if two is not None and two < four:
            raise ArithmeticError('A two-periodic presentation must also be four-periodic')
        return [one, two, four]

    def two_classes(self, shift=1):
        """Two-periodic structures, rotation and squaring on the graded quotient."""
        return self._two_classes(self.neighbor_maps(self, shift), self.opposite_maps(self))

    def _two_classes(self, neighbors, opposite):
        group = self._group.record() if opposite is not None and opposite.count else None
        return classify_two(self, group, neighbors, opposite)

    def graded_classes(self, shift=1):
        """The geometric graded quotient of the one-shift maps, with fields."""
        return self._classes(self.neighbor_maps(self, shift))

    def _classes(self, shifts):
        group = self._group.record() if shifts is not None and shifts.count else None
        return classify(group, shifts)

    def _matches_offset(self, other, shift):
        # The left edge and both its intertwining matrices have descended to QQ.
        # Only the target needs an outer frame, even for the opposite edge.
        if not all(self.signature(i) == other.signature((i+shift) % 4) for i in I):
            return False
        field = other.field
        target = other.edges[(1+shift) % 4]
        if partner(ID, constraints(self.inner, target, field), field) is not None:
            return True
        spaces = [_intertwiners(self.matrices(i), other.matrices((i+shift) % 4), field)
                  for i in (1, 2)]
        if min(map(len, spaces)) > 1:
            found = self._shift_test(other, (1+shift) % 4, spaces)
            if found is not None:
                return found
        return compare(self.inner, target, field, *spaces)

    def _offsets(self, other, indexed):
        # Reversing source and target negates all offsets. Work in the
        # smaller field, keeping the original orientation in the result.
        if self.degree < other.degree:
            return sorted(-j % 4 for j in other._offsets(self, indexed))
        if indexed:
            return list(range(0, 4, other.minimum_period()))
        if self.finite != other.finite or self.dimension != other.dimension:
            return []
        # A nonempty answer is one coset. With zero already excluded, an
        # even offset excludes both odd offsets, and conversely.
        if self._matches_offset(other, 1):
            return [1, 3] if self._matches_offset(other, 3) else [1]
        if self._matches_offset(other, 2):
            return [2]
        return [3] if self._matches_offset(other, 3) else []

    def matching_shifts(self, other):
        """Sorted j in {0,1,2,3} with source[i] isomorphic to target[i+j]."""
        return self._offsets(other, self.isomorphic(other))

    def _fixed_frame(self, shift):
        return any(partner(ID, constraints(self.edges[i], self.edges[(i+shift) % 4],
                                            self.field), self.field) is not None for i in I)

    def _shift(self, shift):
        if not all(self.signature(i) == self.signature((i+shift) % 4) for i in I):
            return False
        spaces = [_intertwiners(self.matrices(i), self.matrices((i+shift) % 4), self.field)
                  for i in I]
        i = min((1, 2, 3, 0), key=lambda k: len(spaces[k])*len(spaces[(k+1) % 4]))
        if len(spaces[i]) > 1 and len(spaces[(i+1) % 4]) > 1:
            found = self._shift_test(self, (1+shift) % 4, spaces[1:3])
            if found is not None:
                return found
        return compare(self.edges[i], self.edges[(i+shift) % 4], self.field,
                       spaces[i], spaces[(i+1) % 4])

    def minimum_period(self):
        if self._fixed_frame(1) or self._shift(1):
            return 1
        return 2 if self._fixed_frame(2) or self._shift(2) else 4


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', type=Path)
    parser.add_argument('target', type=Path, nargs='?')
    parser.add_argument('--up-to-shift', action='store_true',
                        help='list the target offsets modulo four giving an indexed isomorphism')
    parser.add_argument('--neighbor-maps', type=int, choices=(1, 3),
                        help='enumerate maps on the shared input position for this target offset')
    parser.add_argument('--opposite-maps', action='store_true',
                        help='enumerate the two-shift maps with residue fields')
    parser.add_argument('--period-degrees', action='store_true',
                        help='one input, minimum degrees for marked periods 1, 2 and 4')
    parser.add_argument('--two-classes', action='store_true',
                        help='one input, two-periodic isomorphism classes, rotation and squaring')
    parser.add_argument('--two-lifts', action='store_true',
                        help='one input, give the second six-plane of each two-periodic presentation')
    parser.add_argument('--graded-lifts', action='store_true',
                        help='one input, give ordinary relations at every shift root before quotienting')
    parser.add_argument('--graded-classes', action='store_true',
                        help='one input, compute the geometric graded quotient and its residue fields')
    parser.add_argument('--maps', action='store_true',
                        help='enumerate the unshifted projective maps when the stabilizer is finite')
    parser.add_argument('--exact', action='store_true', help='disable residue trials in AS recognition')
    args = parser.parse_args()
    if args.period_degrees and args.target:
        parser.error('--period-degrees requires exactly one input edge')
    if args.two_classes and args.target:
        parser.error('--two-classes requires exactly one input edge')
    if args.two_lifts and args.target:
        parser.error('--two-lifts requires exactly one input edge')
    if (args.graded_lifts or args.graded_classes) and args.target:
        parser.error('--graded-lifts and --graded-classes require exactly one input edge')
    if args.up_to_shift and not args.target:
        parser.error('--up-to-shift requires two input edges')
    try:
        source = Edge(load_rows(args.source), use_places=not args.exact)
        if args.target:
            target = Edge(load_rows(args.target), use_places=not args.exact)
            maps = source.projective_maps(target) if args.maps else None
            if args.maps:
                same = maps is None or bool(maps.count)
            else:
                same = source.isomorphic(target)
            result = dict(indexed_isomorphic=same, completion_degrees=[source.degree, target.degree])
            if args.up_to_shift:
                offsets = source._offsets(target, same)
                result.update(matching_shifts=offsets, isomorphic_up_to_shift=bool(offsets))
        else:
            result = dict(minimum_period=source.minimum_period(), completion_degree=source.degree)
            maps = source.projective_maps(source) if args.maps else None
        if args.maps:
            result['projective_maps'] = None if maps is None else maps.record()
        neighbors = opposite = None
        if args.opposite_maps or args.two_lifts or args.two_classes:
            opposite = source.opposite_maps(target if args.target else source)
            result['opposite_maps'] = None if opposite is None else opposite.record()
            if args.two_lifts:
                rows = two_relations(source, opposite)
                result['second_relations'] = None if rows is None else [
                    [[str(v[i]) for i in range(opposite.count)] for v in row] for row in rows]
        if args.neighbor_maps is not None or args.graded_lifts or args.graded_classes or args.two_classes:
            neighbors = source.neighbor_maps(target if args.target else source, args.neighbor_maps or 1)
            result['neighbor_maps'] = None if neighbors is None else neighbors.record()
            if args.two_classes:
                data = source._two_classes(neighbors, opposite)
                result['two_classes'] = data
            if args.graded_classes:
                result['graded_classes'] = (data['graded'] if args.two_classes and data is not None
                                            else source._classes(neighbors))
            if args.graded_lifts:
                rows = graded_relations(source.inner, neighbors)
                result['graded_relations'] = None if rows is None else [
                    [[str(v[i]) for i in range(neighbors.count)] for v in row] for row in rows]
        if args.period_degrees:
            result['period_degrees'] = source.period_degrees(neighbors=neighbors, opposite=opposite)
    except (ValueError, KeyError, TypeError, OSError, ZeroDivisionError, RuntimeError) as exc:
        parser.error(str(exc))
    print(json.dumps(result))


if __name__ == '__main__':
    main()
