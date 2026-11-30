"""Check the rank-one residual quadratic and all socle support partitions."""
from itertools import combinations_with_replacement

import sympy as sp


def verify():
    x, y, a, b, c, d, u, v = sp.symbols("x y a b c d u v")
    w = sp.Matrix([x, y])
    j = sp.Matrix([[a, b], [c, d]])
    n = sp.Matrix([u, v])
    form = (n.T * j.T * (w*w.T).adjugate() * j * n)[0]
    assert sp.expand(form - ((y*a-x*c)*u + (y*b-x*d)*v)**2) == 0
    partitions = {parts for k in range(2, 5)
                  for parts in combinations_with_replacement(range(1, 4), k)
                  if sum(parts) == 4}
    assert partitions == {(1, 3), (2, 2), (1, 1, 2), (1, 1, 1, 1)}
    assert all(max(parts) <= 2 or parts == (1, 3) for parts in partitions)


if __name__ == "__main__":
    verify()
    print("Jump-rank square and all multisupport length-four partitions verified")
