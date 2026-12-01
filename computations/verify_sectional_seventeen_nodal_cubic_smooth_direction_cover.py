"""Cover all nonaligned smooth-quadric kernel directions by exact specialization charts."""
from functools import lru_cache
from itertools import product
from random import Random

from flint import fmpz_mpoly_ctx
from sympy import Poly, QQ, symbols
from sympy.polys.rings import ring
from verify_sectional_seventeen_nodal_cubic_intrinsic_relations import PolynomialElimination, RING, certificate

CTX = fmpz_mpoly_ctx.get(["t", "u"])
T, U = CTX.gens()
ONE = CTX.constant(1)


def key(value):
    sign = -1 if value.leading_coefficient() < 0 else 1
    return tuple((tuple(map(int, m)), int(c)*sign) for m, c in value.terms())


@lru_cache(maxsize=None)
def unpack(terms):
    return CTX.from_dict(dict(terms))


class Chart(PolynomialElimination):
    def __init__(self, seed):
        super().__init__(one=ONE, shuffle=Random(seed).shuffle)

    def record(self, value):
        if not value.is_constant():
            self.factors.update(key(f) for f, _ in value.factor()[1])


def guards(t, u, seed):
    chart = Chart(seed)
    certificate(False, t, u, chart)
    return chart.factors


def transform(terms, swap, invert):
    degree = unpack(terms).degrees()
    order = (1, 0) if swap else (0, 1)
    return key(CTX.from_dict({tuple((degree[i]-m[i] if invert else m[i]) for i in order): c
                              for m, c in terms}))


def projection(charts):
    """Project the intersection of unions of curves using univariate resultants."""
    excluded = {key(T), key(T-1)}
    charts = sorted(charts, key=len)
    roots = set()
    for f in charts[0]:
        p = unpack(f)
        if p.degrees()[1] == 0:
            roots.add(f)
            continue
        candidates = None
        for chart in charts[1:]:
            if f in chart:
                continue
            hits = set()
            for g in chart:
                resultant = p.resultant(unpack(g), 1)
                assert resultant  # distinct irreducible factors
                if candidates is None:
                    hits.update(key(q) for q, _ in resultant.factor()[1])
                else:
                    hits.update(h for h in candidates-hits if not (resultant % unpack(h)))
                    if hits == candidates:
                        break
            candidates = hits-excluded
            if not candidates:
                break
        assert candidates is not None
        roots.update(candidates)
    return roots


def check_finite_grid(charts, roots):
    # The chart family is symmetric, so the same list contains both coordinates.
    z = symbols("z")
    for f in roots:
        coeff = {m[0]: c for m, c in f}
        if max(coeff) == 1:
            field = QQ
            alpha = QQ(-coeff.get(0, 0), coeff[1])
        else:
            modulus = Poly(sum(c*z**k for k, c in coeff.items()), z)
            field = QQ.alg_field_from_poly(modulus, alias="a")
            alpha = field.unit
        polynomials, x = ring("x", field)
        possible = polynomials.one
        for h in roots:
            possible *= sum((c*x**m[0] for m, c in h), polynomials.zero)
        possible = possible//possible.gcd(x*alpha-1)
        for chart in charts:
            hit = polynomials.one
            for g in chart:
                evaluated = sum((polynomials.ground_new(field(c)*alpha**i)*x**j for (i, j), c in g),
                                polynomials.zero)
                hit = hit.lcm(possible.gcd(evaluated))
                if hit.monic() == possible.monic():
                    break
            possible = possible.gcd(hit)
            if possible == polynomials.one:
                break
        assert possible == polynomials.one


def verify():
    omitted = {key(f) for f in (T, U, T-1, U-1, T*U-1)}
    charts = []
    for seed in range(1, 10):
        factors = guards(T, U, seed)
        charts.extend({transform(g, swap, invert) for g in factors}-omitted
                      for swap, invert in product((False, True), repeat=2))
    check_finite_grid(charts, projection(charts))

    # A ruling direction can be put at the first point with slope zero.
    remaining = set.intersection(*(guards(0*ONE, U, seed) for seed in range(1, 5)))
    for f in remaining:
        coeff = {m[1]: c for m, c in f}
        assert max(coeff) == 1
        numerator, denominator = -coeff.get(0, 0), coeff[1]
        if numerator == denominator:
            continue  # tangent to the distinguished conic
        # For rational slopes use the original QQ polynomial ring.
        certificate(False, RING.zero, RING(QQ(numerator, denominator)), PolynomialElimination())
    print("All nonaligned smooth kernel directions covered, including the ruling boundary.")


if __name__ == "__main__":
    verify()
