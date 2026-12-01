"""Exact full projection pencils when one or both conductor branch parameters coincide."""
from itertools import product
from random import Random

from verify_sectional_seventeen_nodal_cubic_direction_incidence import (
    P, chart, combine, kernel, matrix,
)
from verify_sectional_seventeen_nodal_cubic_projection_flags import verify_flag


def verify():
    for cone in (False, True):
        first = (1, 5) if cone else (2, 5)
        matching = first if cone else tuple(pow(x, -1, P) for x in first)
        for double in (False, True):
            second = matching if double else (matching[0], 7)
            assert len(set(second).intersection(matching)) == 1+int(double)
            equations = [(2, a+b, 2*a*b) for a, b in (first, second)]
            for slope, meeting in [(3, False), (3, True), (int(not cone), False)]:
                rng = Random(139)
                weights = [[rng.randrange(23) for _ in range(6)] for _ in range(4)]
                w, h, y, jets = chart(cone, slope, meeting, equations, weights)
                rng = Random(485)
                inputs = w+[combine([rng.randrange(27) for _ in h], h)]
                if meeting:
                    inputs[1], inputs[3] = inputs[3], inputs[1]
                assert matrix([[f[k] for f in inputs] for k in sorted(w[0])]).rank() == 5
                for t, u in product(first, second):
                    directions = [[(x+v*z) % P for x, z in zip(a, b)]
                                  for v, a, b in [(t, *jets[:2]), (u, *jets[2:])]]
                    yy = [combine(vector, y) for vector in kernel(directions, 6)]
                    ambient = 19 if double and slope == int(not cone) else 16
                    verify_flag(inputs, yy, expected_dimension=ambient)
    print("48 projection pencils verified on the single- and double-coincidence conductor strata.")


if __name__ == "__main__":
    verify()
