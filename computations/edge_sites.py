"""Choose a closed point of an unmarked ordered six-plane over QQ.

The incidence must pass both graph evaluations. On a finite edge we retain
the entire support. On a positive-dimensional edge we cut a nonempty finite
section first. A point pair is not by itself a certificate of AS regularity.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
from itertools import combinations, combinations_with_replacement, product
import json
from math import comb, gcd, lcm
from pathlib import Path

from flint import fmpq, fmpq_mat, fmpq_poly, fmpz_mat, fmpz_poly
import sympy as sp

from finite_rank_recognition import (I, finite_edge_by_minors, maximal_minors,
                                     rank_three_everywhere, reduction, sparse)


def _piece(minors, size, degree):
    """Degree piece of the ideal in size homogeneous coordinates."""
    words = list(combinations_with_replacement(range(size), degree))
    index = {w: i for i, w in enumerate(words)}
    rows = ({index[tuple(sorted(m+w))]: a for w, a in f.items()}
            for m in combinations_with_replacement(range(size), degree-4)
            for f in minors if f)
    free, images = reduction(rows, len(words))
    return [words[i] for i in free], {w: images[i] for w, i in index.items()}


def section_maps(minors, size, degree):
    free, _ = _piece(minors, size, degree)
    if not free:
        return None
    target, im = _piece(minors, size, degree+1)
    if len(target) != len(free):
        return None
    m = len(free)
    return [fmpq_mat([[im[tuple(sorted((j,)+w))].get(i, 0) for w in free]
                      for i in range(m)]) for j in range(size)]


def _unit(maps):
    m = maps[0].nrows()
    zero = fmpq_mat(m, m)
    for t in range(3*m+1):
        trial = sum((n*t**i for i, n in enumerate(maps)), zero)
        if trial.rank() == m:
            return t, trial.inv()
    return None


def _slices():
    # The two standard graph charts are dense in the spaces of lines and planes.
    # A product of maximal minors has degree at most 4*(66+78+78).
    for radius in range(445):
        for a, b, c, d in product(range(-radius, radius+1), repeat=4):
            if max(map(abs, (a, b, c, d))) == radius:
                yield sp.Matrix([[1, 0], [0, 1], [a, b], [c, d]])
        for a, b, c in product(range(-radius, radius+1), repeat=3):
            if max(map(abs, (a, b, c))) == radius:
                yield sp.Matrix.vstack(sp.eye(3), sp.Matrix([[a, b, c]]))


@dataclass
class Section:
    basis: sp.Matrix
    linear: int
    maps: list

    @property
    def length(self):
        return self.maps[0].nrows()

    @property
    def entire_finite_edge(self):
        return self.basis.cols == 4


def _section(basis, maps):
    result = _unit(maps)
    if result is not None:
        t, inverse = result
        return Section(basis, t, [inverse*m for m in maps])
    return None


class LowEvaluationRank(ValueError):
    """Some projective evaluation has rank less than three."""


def section(rows, *, finite_only=False):
    if (rows.shape != (6, 16) or rows.rank() != 6
            or any(x.is_Rational is not True for x in rows)):
        raise ValueError('Expected six independent rational relations')
    rel = [sparse(v) for v in rows.tolist()]
    if finite_edge_by_minors(rel):
        maps = section_maps(maximal_minors(rel), 4, 4)
        if not maps or maps[0].nrows() != 20:
            raise ArithmeticError('Unexpected finite section')
        return _section(sp.eye(4), maps)
    if finite_only:
        return None
    if not all(rank_three_everywhere(rel, rev) for rev in (False, True)):
        raise LowEvaluationRank('Evaluation rank below three: no geometric AS completion')
    if not any(maximal_minors(rel)):
        return _section(sp.eye(4)[:, :1], [fmpq_mat([[1]])]+[fmpq_mat(1, 1) for _ in range(3)])
    for a in _slices():
        restricted = rows*sp.kronecker_product(a, sp.eye(4))
        minors = maximal_minors([sparse(v) for v in restricted.tolist()])
        raw = section_maps(minors, a.cols, 10)
        if raw is None:
            continue
        m = raw[0].nrows()
        if m > 4**(a.cols-1):
            continue
        maps = [sum((raw[j]*int(a[i, j]) for j in range(a.cols)), fmpq_mat(m, m))
                for i in I]
        data = _section(a, maps)
        if data is not None:
            return data
    raise ArithmeticError('No finite section found')


def _combination(maps, t, zero):
    return sum((x*t**i for i, x in enumerate(maps)), zero)


def _rescale(h, bary, den):
    """Return to the unscaled primitive element and cancel common integer content."""
    d = h.degree()
    modulus = fmpq_poly([fmpq(h[j], den**(d-j)) for j in range(d+1)])
    scaled = [[int(p[j])*den**j for j in range(d)] for p in bary]
    content = gcd(*(z for row in scaled for z in row))
    return modulus, [fmpq_poly([z//content for z in row]) for row in scaled]


@dataclass
class Support:
    section: Section
    separator: int
    modulus: fmpq_poly
    first: list

    def normalized_first(self):
        normal = _combination(self.first, self.section.linear, fmpq_poly())
        return _normalize(normal, self.first, self.modulus)

    def factors(self):
        """Residue fields of this finite section, including local lengths."""
        m = self.section.length
        f = _combination(self.section.maps, self.separator, fmpq_mat(m, m)).charpoly()
        factors = [(g/g[g.degree()], e) for g, e in f.factor()[1]]
        if sum(x.degree() for x, e in factors) != self.modulus.degree():
            raise ArithmeticError('Distinct-point count')
        return sorted(factors, key=lambda v: v[0].degree())


def support(s):
    """Simultaneous resolvent residues, retaining local lengths before reduction."""
    m = s.length
    den = lcm(*(int(z.denominator) for a in s.maps for z in a.entries()))
    maps = [(den*a).numer_denom()[0] for a in s.maps]
    unit = fmpz_mat([[int(i == j) for i in range(m)] for j in range(m)])
    zero = fmpz_mat(m, m)
    vec = fmpz_mat([a.transpose().entries() for a in maps])

    for t in range(3*comb(m, 2)+1):
        if m > 1 and t == s.linear:
            continue  # the constant value is unnecessary even with one site
        g = _combination(maps, t, zero)
        f = g.charpoly()
        h = f//f.gcd(f.derivative())
        d = h.degree()
        powers = [unit]
        for _ in range(d-1):
            powers.append(powers[-1]*g)
        moments = (vec*fmpz_mat([a.entries() for a in powers]).transpose()).tolist()
        bary = [fmpz_poly([sum(h[k+j+1]*seq[j] for j in range(d-k))
                           for k in range(d)]) for seq in moments]
        if d < m:
            def value(p):
                return sum((a*p[j] for j, a in enumerate(powers)), zero)

            normal = value(_combination(bary, s.linear, fmpz_poly()))
            if any((normal*a-value(p)*den).charpoly() != zero.charpoly()
                   for a, p in zip(maps, bary)):
                continue
        modulus, first = _rescale(h, bary, den)
        return Support(s, t, modulus, first)
    raise ArithmeticError('Failed to separate the support')


def _normalize(x, values, modulus):
    d, inv, _ = x.xgcd(modulus)
    if d.degree() != 0:
        raise ArithmeticError('Point coordinate does not generate a unit')
    return [(a*inv/d[0]) % modulus for a in values]


def _evaluate(p, matrix):
    n = matrix.nrows()
    eye = fmpq_mat([[int(i == j) for i in range(n)] for j in range(n)])
    value = fmpq_mat(n, n)
    for j in reversed(range(p.degree()+1)):
        value = value*matrix + p[j]*eye
    return value


def _span(images):
    """Basis for a sum of column spaces."""
    block = fmpq_mat([row for img in images for row in img.transpose().tolist()])
    echelon, rank = block.rref()
    return fmpq_mat(echelon.tolist()[:rank]).transpose() if rank else None


def local_layers(data, factor, exponent):
    """Dimensions of successive maximal-ideal quotients at one geometric point."""
    if exponent == 1:
        return [1]
    s = data.section
    t = _combination(s.maps, data.separator, fmpq_mat(s.length, s.length))
    f = t.charpoly()
    cofactor, remainder = divmod(f, factor**exponent)
    if remainder or cofactor % factor == 0:
        raise ValueError('Expected a whole primary factor')
    basis = _span([_evaluate(cofactor, t)])
    normal = _evaluate(_combination(data.first, s.linear, fmpq_poly()), t)
    generators = [normal*a-_evaluate(p, t) for a, p in zip(s.maps, data.first)]
    generators.append(_evaluate(data.modulus, t))
    d = factor.degree()
    if basis is None or basis.ncols() != d*exponent:
        raise ArithmeticError('Primary space dimension')
    profile = []
    while basis is not None:
        next_basis = _span([n*basis for n in generators])
        diff = basis.ncols()-(next_basis.ncols() if next_basis is not None else 0)
        if diff <= 0 or diff % d:
            raise ArithmeticError('Invalid local layer')
        profile.append(diff//d)
        basis = next_basis
    if profile[0] != 1:
        raise ArithmeticError('Invalid residue degree')
    return profile


def _determinant(a):
    x, y, z = a
    return (x[0]*(y[1]*z[2]-y[2]*z[1])-x[1]*(y[0]*z[2]-y[2]*z[0])
            + x[2]*(y[0]*z[1]-y[1]*z[0]))


def pair(rows, data, modulus):
    """Recover a point over one of the residue fields returned by factors()."""
    first = [x % modulus for x in data.first]
    first = _normalize(_combination(first, data.section.linear, fmpq_poly()), first, modulus)
    e = [[sum(first[i]*fmpq(str(row[4*i+j])) for i in I) for j in I]
         for row in rows.tolist()]
    for triple in combinations(e, 3):
        second = [(-1)**j*_determinant([row[:j]+row[j+1:] for row in triple]) % modulus
                  for j in I]
        if any(second):
            second = _normalize(next(x for x in second if x), second, modulus)
            if any(sum(a*b for a, b in zip(row, second)) % modulus for row in e):
                raise ArithmeticError('Point pair failed an original relation')
            return first, second
    raise ArithmeticError('Evaluation rank below three')


def _row(p, length):
    return [str(p[i]) for i in range(length)]


def _record(rows, data, h, length):
    first, second = pair(rows, data, h)
    d = h.degree()
    return dict(modulus=_row(h, d+1), local_length=length,
                first=[_row(x, d) for x in first], second=[_row(x, d) for x in second])


def describe(rows, data, *, all_pairs=False, hilbert=False):
    split = data.factors()
    result = dict(entire_finite_edge=data.section.entire_finite_edge,
                  slice_basis=[[int(x) for x in row] for row in data.section.basis.tolist()],
                  length=data.section.length, support_size=data.modulus.degree(),
                  denominator_parameter=data.section.linear, separator=data.separator,
                  residue_degrees_and_lengths=[[f.degree(), n] for f, n in split])
    if hilbert:
        result['local_hilbert_functions'] = [local_layers(data, *item) for item in split]
    first = _record(rows, data, *split[0])
    result['chosen'] = first
    if all_pairs:
        result['pairs'] = [first]+[_record(rows, data, *item) for item in split[1:]]
    if split[0][0].degree() == 1:
        result['transport_input'] = dict(rows=[[str(x) for x in r] for r in rows.tolist()],
                                         second=[v[0] for v in first['second']])
    return result


def load_rows(path):
    values = json.loads(Path(path).read_text())['rows']
    if (not isinstance(values, list) or len(values) != 6
            or any(not isinstance(row, list) or len(row) != 16 for row in values)
            or any(type(x) not in (str, int) for row in values for x in row)):
        raise ValueError('Expected six rows of 16 integers or rational strings')
    return sp.Matrix([[sp.Rational(x) for x in row] for row in values])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('file', type=Path)
    parser.add_argument('--all-pairs', action='store_true',
                        help='give one exact pair for every irreducible factor of the section')
    parser.add_argument('--hilbert', action='store_true',
                        help='give local Hilbert functions for all factors, in the same order')
    args = parser.parse_args()
    try:
        rows = load_rows(args.file)
        result = describe(rows, support(section(rows)), all_pairs=args.all_pairs, hilbert=args.hilbert)
    except (ValueError, TypeError, KeyError, OSError, ZeroDivisionError) as exc:
        parser.error(str(exc))
    print(json.dumps(result))


if __name__ == '__main__':
    main()
