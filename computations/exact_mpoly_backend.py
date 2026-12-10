"""Optional exact FLINT operations for SymPy multivariate Q/ZZ polynomials.

The variable order and lex order are preserved by coefficient dictionaries.
Other coefficient domains, univariate rings and multi-divisor division retain
the original methods. This context is for the single-threaded verifier CLI;
it restores every replaced method when leaving the context.
"""
from contextlib import contextmanager
from functools import lru_cache

import sympy as sp
from sympy.polys.rings import PolyElement


def flint_determinant(matrix):
    """Exact Q-polynomial determinant by content extraction and Bareiss.

    Nonunit contents are multiplied back. Every Bareiss division is checked
    for zero remainder: it computes a polynomial identity and does not remove
    parameter points where an intermediate pivot vanishes.
    """
    from flint import fmpq_mpoly_ctx

    size = len(matrix)
    assert size and all(len(row) == size for row in matrix)
    ring = matrix[0][0].ring
    assert ring.domain == sp.QQ and all(value.ring == ring for row in matrix for value in row)
    ctx = fmpq_mpoly_ctx.get([str(g) for g in ring.gens], ordering='lex')
    original = [[ctx.from_dict(dict(value)) for value in row] for row in matrix]
    work = [row[:] for row in original]
    row_scale, column_scale = [ctx.constant(1)]*size, [ctx.constant(1)]*size
    for i in range(size):
        nonzero = [value for value in work[i] if value]
        if not nonzero:
            return ring.zero
        common = nonzero[0]
        for value in nonzero[1:]:
            common = common.gcd(value)
        row_scale[i] = common
        for j in range(size):
            work[i][j], remainder = divmod(work[i][j], common)
            assert not remainder
    for j in range(size):
        nonzero = [work[i][j] for i in range(size) if work[i][j]]
        if not nonzero:
            return ring.zero
        common = nonzero[0]
        for value in nonzero[1:]:
            common = common.gcd(value)
        column_scale[j] = common
        for i in range(size):
            work[i][j], remainder = divmod(work[i][j], common)
            assert not remainder
    assert all(original[i][j] == row_scale[i]*work[i][j]*column_scale[j]
               for i in range(size) for j in range(size))
    previous, sign = ctx.constant(1), 1
    for k in range(size-1):
        choices = [(len(work[i][j].to_dict()), i, j)
                   for i in range(k, size) for j in range(k, size) if work[i][j]]
        if not choices:
            return ring.zero
        _, i, j = min(choices)
        if i != k:
            work[k], work[i] = work[i], work[k]
            sign = -sign
        if j != k:
            for row in work:
                row[k], row[j] = row[j], row[k]
            sign = -sign
        pivot = work[k][k]
        for i in range(k+1, size):
            for j in range(k+1, size):
                numerator = pivot*work[i][j]-work[i][k]*work[k][j]
                work[i][j], remainder = divmod(numerator, previous)
                assert not remainder
            work[i][k] = ctx.constant(0)
        previous = pivot
    determinant = sign*work[-1][-1]
    for value in row_scale+column_scale:
        determinant *= value
    return ring.from_dict({tuple(int(e) for e in powers): coefficient
                           for powers, coefficient in determinant.to_dict().items()})


@contextmanager
def flint_polynomials():
    from flint import fmpq_mpoly_ctx, fmpz_mpoly_ctx

    originals = {name: getattr(PolyElement, name)
                 for name in ('_gcd', 'div', '__mul__', '__pow__')}

    @lru_cache(None)
    def context(ring):
        if (str(ring.order) != 'lex' or len(ring.gens) < 2
                or ring.domain not in (sp.ZZ, sp.QQ)):
            return None
        factory = fmpz_mpoly_ctx if ring.domain == sp.ZZ else fmpq_mpoly_ctx
        return factory.get([str(g) for g in ring.gens], ordering='lex')

    def pair(a, b):
        ctx = context(a.ring)
        if ctx is None or not isinstance(b, PolyElement) or b.ring != a.ring:
            return None
        return ctx.from_dict(dict(a)), ctx.from_dict(dict(b))

    def decode(ring, poly):
        # FLINT returns fmpz exponents; SymPy's polynomial/field power methods
        # require Python ints even when the numerical values are identical.
        return ring.from_dict({tuple(int(e) for e in powers): coefficient
                               for powers, coefficient in poly.to_dict().items()})

    def gcd_cofactors(a, b):
        values = pair(a, b)
        if values is None:
            return originals['_gcd'](a, b)
        aa, bb = values
        common = aa.gcd(bb)
        if not common:
            return (a.ring.zero,)*3
        return tuple(decode(a.ring, p) for p in (common, aa/common, bb/common))

    def divide(a, b):
        values = pair(a, b)
        if values is None:
            return originals['div'](a, b)
        quotient, remainder = divmod(*values)
        # Over ZZ, the libraries use different stopping rules once a leading
        # coefficient is not divisible. Exact division agrees; otherwise keep
        # SymPy's remainder convention for its callers.
        if a.ring.domain == sp.ZZ and remainder:
            return originals['div'](a, b)
        return tuple(decode(a.ring, p) for p in (quotient, remainder))

    def multiply(a, b):
        values = pair(a, b)
        if values is None:
            return originals['__mul__'](a, b)
        return decode(a.ring, values[0]*values[1])

    def power(a, exponent):
        ctx = context(a.ring)
        if ctx is None or not isinstance(exponent, int) or exponent < 0:
            return originals['__pow__'](a, exponent)
        return decode(a.ring, ctx.from_dict(dict(a))**exponent)

    try:
        PolyElement._gcd = gcd_cofactors
        PolyElement.div = divide
        PolyElement.__mul__ = multiply
        PolyElement.__pow__ = power
        yield
    finally:
        for name, method in originals.items():
            setattr(PolyElement, name, method)
