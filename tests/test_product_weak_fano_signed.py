import unittest

import numpy as np

from computations.product_weak_fano_signed import CASES, SignedChords


class SignedPrym(unittest.TestCase):
    def test_determinants_and_traces(self):
        for case, d in zip(CASES, (678, 568, 4, 4, 3, 5, 288, 600)):
            p, q, h = case
            self.assertEqual(SignedChords(*case).certificate(),
                             (d, 40, (-8*(1+p), -8*(1+q), -64*h)))

    def test_signed_product(self):
        for p, q, h in CASES:
            model = SignedChords(p, q, h)
            a = np.eye(8, dtype=np.int64)
            for (r, s), sign in zip(model.model.edges, model.signs):
                a[:, [r, s]] = sign * a[:, [s, r]]
            np.testing.assert_array_equal(a, p*q*np.eye(8, dtype=np.int64))

    def test_hurwitz_on_every_direction(self):
        for case in CASES:
            model = SignedChords(*case)
            x, g = model.data()
            for k, (i, j) in enumerate(model.chords):
                np.testing.assert_array_equal(
                    2*(model.full_twist(i, j, x)-x), g[k, :, None, None]*x[k])
