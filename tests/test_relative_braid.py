import unittest

import numpy as np

from computations.relative_braid import Chords


class TraceBraid(unittest.TestCase):
    def test_reflection(self):
        self.assertEqual(Chords(8).certificate(), (80, 80, 40))

    def test_small_degrees(self):
        for n in (5, 6, 7):
            d = n*(n-3)
            self.assertEqual(Chords(n).certificate(), (2*d, 2*d, d))

    def test_transport(self):
        for size in range(5, 10):
            self.check_transport(size)

    def check_transport(self, size):
        model = Chords(size)
        data = [model.vectors(*chord) for chord in model.chords]
        v = sum((1+i)*x for i, (x, _) in enumerate(data))
        for (i, j), (x, y) in zip(model.chords, data):
            image = model.full_twist(i, j, v)
            np.testing.assert_array_equal(2*(image-v), (v*y).sum()*x)
