"""Linear and higher order checks of formal graph normalization."""
from unittest import TestCase

from sympy import eye, zeros

from computations.relative_formal import blocks, contraction, normalize, sample, transform


class FormalEdge(TestCase):
    def test_right_differential(self):
        for i in range(4):
            for j in range(4):
                x = zeros(4)
                x[i, j] = 1
                self.assertEqual(contraction(blocks(x)[2]), eye(4)*x.trace()/4 - x)

    def test_normalize(self):
        raw = sample(5)
        frame, graph = normalize(raw)
        self.assertTrue(all(g.trace() == 0 for g in frame[1:]))
        self.assertTrue(all(contraction(b) == zeros(4) for b in graph))
        self.assertEqual(normalize(graph)[1], graph)
        self.assertNotEqual(graph, raw)

    def test_recover_after_frame_change(self):
        raw = sample(4)
        g = eye(4)
        g[1, 2] = 2
        g[3, 0] = 3
        frame = [eye(4), g, g.T, -2*g, zeros(4)]
        moved = transform(raw, frame)
        self.assertEqual(normalize(moved)[1], normalize(raw)[1])
