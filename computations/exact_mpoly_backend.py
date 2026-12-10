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

    def gcd_cofactors(a, b):
        values = pair(a, b)
        if values is None:
            return originals['_gcd'](a, b)
        aa, bb = values
        common = aa.gcd(bb)
        if not common:
            return (a.ring.zero,)*3
        return tuple(a.ring.from_dict(p.to_dict())
                     for p in (common, aa/common, bb/common))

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
        return tuple(a.ring.from_dict(p.to_dict()) for p in (quotient, remainder))

    def multiply(a, b):
        values = pair(a, b)
        if values is None:
            return originals['__mul__'](a, b)
        return a.ring.from_dict((values[0]*values[1]).to_dict())

    def power(a, exponent):
        ctx = context(a.ring)
        if ctx is None or not isinstance(exponent, int) or exponent < 0:
            return originals['__pow__'](a, exponent)
        return a.ring.from_dict((ctx.from_dict(dict(a))**exponent).to_dict())

    try:
        PolyElement._gcd = gcd_cofactors
        PolyElement.div = divide
        PolyElement.__mul__ = multiply
        PolyElement.__pow__ = power
        yield
    finally:
        for name, method in originals.items():
            setattr(PolyElement, name, method)
