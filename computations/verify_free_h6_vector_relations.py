#!/usr/bin/env python3
"""Original vector relation frames for the two free H6 residual charts."""
import sympy as sp

import cubic_cone_genus_two_cusp_double_joint_free_two_six as source
from cubic_cone_genus_two_prescribed_kernel import prescribed_kernel


PIVOTS = {
    'linear': {
        1: [
            (0, 6), (6, 0), (4, 7), (9, 1), (16, 3),
            (19, 17), (7, 8), (11, 10), (14, 11), (18, 5),
            (12, 9), (15, 4), (13, 2), (17, 16), (20, 21),
            (21, 23),
        ],
        2: [
            (0, 21), (10, 0), (6, 22), (13, 27), (40, 15),
            (20, 6), (15, 1), (11, 23), (33, 39), (49, 83),
            (23, 32), (24, 30), (17, 25), (25, 48), (18, 28),
            (46, 78), (31, 8), (19, 2), (27, 3), (30, 69),
            (28, 34), (29, 31), (26, 7), (36, 12), (43, 57),
            (35, 36), (41, 41), (37, 40), (38, 18), (44, 81),
            (34, 51), (39, 16), (47, 62), (45, 20), (42, 19),
            (48, 80),
        ],
    },
    'square': {
        1: [
            (22, 23), (19, 16), (21, 17), (11, 9), (14, 10),
            (17, 11), (20, 5), (15, 3), (18, 4), (12, 13),
            (4, 7), (0, 6), (6, 0), (7, 8), (9, 1),
            (13, 18),
        ],
        2: [
            (52, 83), (51, 62), (49, 61), (50, 20), (47, 41),
            (44, 40), (33, 36), (37, 37), (41, 38), (48, 19),
            (45, 17), (42, 16), (34, 31), (24, 29), (0, 21),
            (10, 0), (6, 22), (38, 15), (29, 30), (28, 33),
            (13, 27), (23, 25), (17, 24), (11, 23), (20, 6),
            (18, 28), (15, 1), (30, 8), (25, 48), (19, 2),
            (35, 9), (26, 3), (31, 4), (43, 68), (36, 5),
            (39, 10),
        ],
    },
}


def vector_frames(chart, data=None):
    if data is None:
        data = source.model(chart)
    b = source.b
    determinants = {
        'linear': (-b**2*(b + 1), -b**11*(b + 1)**3),
        'square': (-b**2, -b**10*(b + 1)),
    }
    result = {}
    for degree, rank, expected_det in zip((1, 2), (16, 36), determinants[chart]):
        original, powers, _, _ = source.relation_operator(data, degree, True)
        frame, cert = prescribed_kernel(original, data['parameters'], PIVOTS[chart][degree])
        assert cert['rank'] == rank
        assert sp.expand(cert['determinant'] - expected_det) == 0
        assert frame.shape == (len(powers)*4 - rank, len(powers)*4)
        assert all(source.common.unit_on_chart(x, data['unit_factors'])
                   for x in cert['free_coordinates'])
        result[degree] = frame, cert
    return result


if __name__ == '__main__':
    for chart in PIVOTS:
        frames = vector_frames(chart)
        print(chart, [(d, fr.rows, sp.factor(c['determinant']))
                      for d, (fr, c) in frames.items()])
