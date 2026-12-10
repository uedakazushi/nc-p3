#!/usr/bin/env python3
"""Paired unit elimination for an external i-character Fourier block.

Use six rational length16 relations, or a supplied complex matrix whose entries
are triples [real numerator, imaginary numerator, common real denominator].
The coefficient field is Q(i), implemented by exact FLINT Q-polynomial pairs.
Only elements with allowed-unit norm are inverted. Every reciprocal identity
is checked. Over Q the corresponding two-by-two pivot is therefore invertible.

Input parameters and unit_polynomials define the entire allowed open set.
expected_rank refers ONLY to the supplied matrix or the i-character matrix.
No earlier pivot count is imported. Optional pencil_variable preserves an
affine pencil by constant whole pivots and leading-coefficient row/column
operations; leading pivots never count as whole-matrix rank contributions.
--general-finish adds unrestricted unit elimination after this affine phase.
Optional row_combinations contains column, terms=[{row, coefficient:[a,b,d]}]
and optional replace_row. Each complete row identity is checked by polynomial
cross multiplication. Replacement requires a unit coefficient on that row;
otherwise a dependent row is appended. The indicated entry must have unit norm.
Optional max_whole_pivots stops after that many certified whole pivots and
exports the exact residual. Reaching this limit says nothing about further
unit pivots; it never changes the meaning of expected_rank.

Output stores the remaining complex matrix and exact complex/realification
rank offsets. For rational source relations the realification is the middle
rational Fourier block. Pointwise equality of the i and -i ranks is not used.
A .checkpoint output contains the last completed affine round. No external
coefficient table is embedded, and no AS or full-rank assertion is inferred.
"""
import json, time, itertools, argparse
from pathlib import Path
from flint import fmpq_mpoly_ctx, fmpq_mpoly
ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument('--input', required=True)
ap.add_argument('--output', required=True)
ap.add_argument('--general-finish', action='store_true')
args = ap.parse_args()
data = json.loads(Path(args.input).read_text())
assert data['parameters'] and len(set(data['parameters'])) == len(data['parameters'])
assert isinstance(data['expected_rank'], int) and data['expected_rank'] >= 0
ctx = fmpq_mpoly_ctx.get(data['parameters'], ordering='lex')
one = ctx.constant(1)
zero = ctx.constant(0)

def poly(s):
    assert isinstance(s, str) and '.' not in s
    return fmpq_mpoly(s.replace('**', '^'), ctx)
factors = []
for text in data['unit_polynomials']:
    q = poly(text)
    assert q
    c, ff = q.factor()
    r = ctx.constant(c)
    for f, e in ff:
        r *= f ** e
        f = f / f.leading_coefficient()
        if f not in factors:
            factors.append(f)
    assert r == q
factors.sort(key=lambda x: (x.total_degree(), len(x.to_dict()), str(x)))

def unit(q):
    if not q:
        return False
    for f in factors:
        if q.is_constant():
            return True
        while True:
            v, r = divmod(q, f)
            if r:
                break
            q = v
    return q.is_constant()

class C:
    __slots__ = ('a', 'b', 'd')

    def __init__(self, a=zero, b=zero, d=one):
        assert d
        if not a and (not b):
            self.a, self.b, self.d = (zero, zero, one)
            return
        g = d.gcd(a).gcd(b)
        a, b, d = (a / g, b / g, d / g)
        c = d.leading_coefficient()
        self.a, self.b, self.d = (a / c, b / c, d / c)

    def __bool__(self):
        return bool(self.a or self.b)

    def __add__(self, o):
        if self.d == o.d:
            return C(self.a + o.a, self.b + o.b, self.d)
        return C(self.a * o.d + o.a * self.d, self.b * o.d + o.b * self.d, self.d * o.d)

    def __neg__(self):
        return C(-self.a, -self.b, self.d)

    def __sub__(self, o):
        return self + -o

    def __mul__(self, o):
        return C(self.a * o.a - self.b * o.b, self.a * o.b + self.b * o.a, self.d * o.d)

    def mul_i(self, k):
        k %= 4
        return [lambda: C(self.a, self.b, self.d), lambda: C(-self.b, self.a, self.d), lambda: C(-self.a, -self.b, self.d), lambda: C(self.b, -self.a, self.d)][k]()

    def is_unit(self):
        return unit(self.a) if not self.b else unit(self.b) if not self.a else unit(self.a * self.a + self.b * self.b)

    def inv(self):
        assert self.is_unit()
        q = C(self.a * self.d, -self.b * self.d, self.a * self.a + self.b * self.b)
        z = self * q
        assert z.a == one and z.b == zero and (z.d == one)
        return q

    def cost(self):
        return len(self.a.to_dict()) + len(self.b.to_dict()) + len(self.d.to_dict())

    def text(self):
        return [str(self.a), str(self.b), str(self.d)]

def parse(s):
    import sympy as sp
    expr = sp.sympify(s)
    assert not expr.has(sp.Float)
    n, d = sp.fraction(sp.cancel(expr))
    a = poly(str(n))
    d = poly(str(d))
    assert unit(d)
    return C(a, zero, d)
if 'relations' in data:
    relations = [[parse(s) for s in row] for row in data['relations']]
    assert len(relations) == 6 and all((len(row) == 16 for row in relations))
    seen = set()
    orbits = []
    for word in itertools.product(range(4), repeat=4):
        if word in seen:
            continue
        orbit = []
        w = word
        while w not in orbit:
            orbit.append(w)
            seen.add(w)
            w = w[1:] + w[:1]
        if len(orbit) == 4:
            orbits.append(orbit)
    index = {w: (i, j) for i, orb in enumerate(orbits) for j, w in enumerate(orb)}
    rows = {i: {} for i in range(len(orbits))}
    for word, (i, j) in index.items():
        a, b, c, d = word
        for k in range(6):
            col = 16 * k + 4 * c + d
            v = relations[k][4 * a + b].mul_i(j)
            v = rows[i].get(col, C()) + v
            if v:
                rows[i][col] = v
            else:
                rows[i].pop(col, None)
    assert len(rows) == 60
    source_kind = 'relation_fourier_i'
else:
    assert 'matrix' in data and data['matrix']
    assert all((len(v) == 3 for row in data['matrix'] for v in row))
    parsed = [[C(poly(v[0]), poly(v[1]), poly(v[2])) for v in row] for row in data['matrix']]
    rows = {i: {j: v for j, v in enumerate(row) if v} for i, row in enumerate(parsed)}
    assert all((len(row) == len(data['matrix'][0]) for row in data['matrix']))
    assert all((unit(v.d) for row in rows.values() for v in row.values()))
    source_kind = 'supplied_complex_matrix'
verified_combinations = 0
for combination in data.get('row_combinations', []):
    weights = {}
    for term in combination['terms']:
        row_id = term['row']
        assert row_id in rows and row_id not in weights and len(term['coefficient']) == 3
        weight = C(*(poly(value) for value in term['coefficient']))
        assert unit(weight.d)
        weights[row_id] = weight
    assert weights
    columns = sorted({j for row_id in weights for j in rows[row_id]})
    new_row = {}
    for column in columns:
        value = C()
        raw = []
        for row_id, weight in weights.items():
            entry = rows[row_id].get(column, C())
            value = value + weight * entry
            raw.append((weight.a * entry.a - weight.b * entry.b,
                        weight.a * entry.b + weight.b * entry.a, weight.d * entry.d))
        common = one
        for a, b, denominator in raw:
            common *= denominator
        real, imaginary = zero, zero
        for a, b, denominator in raw:
            quotient, remainder = divmod(common, denominator)
            assert not remainder
            real += a * quotient
            imaginary += b * quotient
        assert value.a * common == real * value.d and value.b * common == imaginary * value.d
        if value:
            new_row[column] = value
    assert new_row.get(combination['column']) and new_row[combination['column']].is_unit()
    if 'expected_entry' in combination:
        expected = C(*(poly(value) for value in combination['expected_entry']))
        entry = new_row[combination['column']]
        assert entry.a * expected.d == expected.a * entry.d
        assert entry.b * expected.d == expected.b * entry.d
    replacement = combination.get('replace_row')
    if replacement is not None:
        assert replacement in weights and weights[replacement].is_unit()
    else:
        replacement = max(rows, default=-1) + 1
    rows[replacement] = new_row
    verified_combinations += 1
variable = data.get('pencil_variable')
xi_index = data['parameters'].index(variable) if variable else None
pivots = []
pivot_limit = data.get('max_whole_pivots')
assert pivot_limit is None or (isinstance(pivot_limit, int) and pivot_limit >= 0)
t0 = time.monotonic()
stages = []

def constant(v):
    return all((q.degrees()[xi_index] <= 0 for q in (v.a, v.b, v.d)))

def leading(v):
    assert v.d.degrees()[xi_index] <= 0 and all((q.degrees()[xi_index] <= 1 for q in (v.a, v.b)))

    def coeff(q):
        return ctx.from_dict({e[:xi_index] + (0,) + e[xi_index + 1:]: c for e, c in q.to_dict().items() if e[xi_index] == 1})
    return C(coeff(v.a), coeff(v.b), v.d)

def save(suffix):
    cols = sorted({j for row in rows.values() for j in row})
    mat = [[row.get(j, C()).text() for j in cols] for row in rows.values()]
    Path(args.output + suffix).write_text(json.dumps(dict(parameters=data['parameters'], unit_polynomials=data['unit_polynomials'], complex_pivots=pivots, matrix=mat, shape=[len(mat), len(cols)], needed_rank=max(0, data['expected_rank'] - len(pivots)), leading_stages=stages, field='Q(i)', source_kind=source_kind, complex_rank_offset=len(pivots), realification_rank_offset=2 * len(pivots), row_combinations_verified=verified_combinations, whole_pivot_limit=pivot_limit, stopped_at_pivot_limit=bool(rows) and pivot_limit is not None and len(pivots) >= pivot_limit, limits='Offsets concern only this supplied matrix or Fourier block; no AS or full-indexed smoothness assertion. A pivot limit does not exclude additional unit pivots.')))

def whole(preserve=True):
    count = 0
    while rows and (pivot_limit is None or len(pivots) < pivot_limit):
        counts = {}
        for row in rows.values():
            for j in row:
                counts[j] = counts.get(j, 0) + 1
        cr = {i: all((constant(v) for v in row.values())) for i, row in rows.items()} if preserve else {}
        cc = {j: all((constant(row[j]) for row in rows.values() if j in row)) for j in counts} if preserve else {}
        candidates = sorted(((v.cost() * len(row) * counts[j], v.cost(), i, j) for i, row in rows.items() for j, v in row.items() if not preserve or (constant(v) and (cr[i] or cc[j]))))
        selected = next(((i, j) for _, __, i, j in candidates if rows[i][j].is_unit()), None)
        if selected is None:
            break
        i, j = selected
        row = rows.pop(i)
        inv = row[j].inv()
        row = {k: v * inv for k, v in row.items()}
        for h, other in rows.items():
            if j not in other:
                continue
            v = other[j]
            for k, x in row.items():
                q = other.get(k, C()) - v * x
                if q:
                    other[k] = q
                else:
                    other.pop(k, None)
        empty = [i for i, row in rows.items() if not row]
        for empty_id in empty:
            del rows[empty_id]
        count += 1
        pivots.append([i, j])
        print('whole pivot', len(pivots), 'rows', len(rows), 'sec', round(time.monotonic() - t0, 1), flush=True)
    return count
while rows and variable and (pivot_limit is None or len(pivots) < pivot_limit):
    whole()
    save('.checkpoint')
    if pivot_limit is not None and len(pivots) >= pivot_limit:
        break
    used_rows = set()
    used_cols = set()
    lp = []
    while True:
        lead = {i: {j: leading(v) for j, v in row.items() if leading(v)} for i, row in rows.items()}
        counts = {}
        for row in lead.values():
            for j in row:
                counts[j] = counts.get(j, 0) + 1
        cand = sorted(((v.cost() * len(lead[i]) * counts[j], v.cost(), i, j) for i, row in lead.items() if i not in used_rows for j, v in row.items() if j not in used_cols))
        choice = next(((i, j) for _, __, i, j in cand if lead[i][j].is_unit()), None)
        if choice is None:
            break
        i, j = choice
        inv = lead[i][j].inv()
        rows[i] = {k: v * inv for k, v in rows[i].items()}
        pivot = rows[i]
        for h, row in rows.items():
            if h == i or not lead[h].get(j):
                continue
            v = lead[h][j]
            for k, x in pivot.items():
                q = row.get(k, C()) - v * x
                if q:
                    row[k] = q
                else:
                    row.pop(k, None)
        top = {k: leading(v) for k, v in rows[i].items() if k != j and leading(v)}
        for h, row in rows.items():
            if j not in row:
                continue
            v = row[j]
            for k, x in top.items():
                q = row.get(k, C()) - v * x
                if q:
                    row[k] = q
                else:
                    row.pop(k, None)
        assert leading(rows[i][j]).a == one and (not leading(rows[i][j]).b)
        used_rows.add(i)
        used_cols.add(j)
        lp.append([i, j])
        print('leading pivot', len(lp), 'sec', round(time.monotonic() - t0, 1), flush=True)
    stages.append(dict(leading_pivots=len(lp), full_pivots_before=len(pivots)))
    added = whole()
    save('.checkpoint')
    print('round complete', 'new whole', added, flush=True)
    if not added:
        break
if not variable or args.general_finish:
    whole(False)
save('')
print('complete', 'paired whole', len(pivots), flush=True)
