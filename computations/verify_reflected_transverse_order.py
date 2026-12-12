"""All 12 transverse determinant orders at both reflected collisions over QQ[s,c]."""
from itertools import product

import sympy as sp

from verify_split_repeated_surface import S, C, surface, tangent_blocks


def verify():
    blocks = tangent_blocks(surface(S, C))
    assert len(blocks) == 25 and sum(len(rows) for _, _, rows in blocks) == 200
    expected = {(i*a, j*(4-a)) for i, j, a in product((-1, 1), (-1, 1), (1, 2, 3))}
    for h, words, rows in blocks:
        if sum(map(abs, h)) != 4 or 0 in h:
            continue
        expected.remove(h)
        size = 6 if abs(h[0]) == 2 else 4
        assert len(words) == len(rows) == size
        matrix = sp.Matrix([[sp.sympify(v.replace('^', '**'), locals={'s': S, 'c': C})
                             for v in row] for row in rows])
        unit = 1 if h[0]*h[1] > 0 else 2*S**2*(S**2-1)
        det = sp.factor(matrix.det(method='domain-ge'))
        assert sp.cancel(det/(unit*(C**2-1))) in (1, -1)
        print(h, size, det)
    assert not expected


if __name__ == '__main__':
    verify()
