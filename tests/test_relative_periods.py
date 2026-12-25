import unittest

from computations.relative_periods import FRAME, SYM, certificate, delta, matrix


class RelativePeriods(unittest.TestCase):
    def test_matrices(self):
        self.assertEqual(certificate(4), (120, 726))
        self.assertEqual(certificate(5), (90, 394))

    def test_frame_term(self):
        q = [int(a == b) for a, b in SYM]
        first = delta(q)[0]
        self.assertEqual(first[FRAME.index((0, 1))], 1)
        self.assertEqual(first[FRAME.index((1, 0))], -1)
        self.assertEqual(sum(abs(a) for a in first), 2)

    def test_sharpness(self):
        for d, r, kernel in [(4, 4, 9), (5, 2, 15)]:
            joint = matrix([d] * r)
            self.assertEqual(joint.ncols() - joint.rank(), kernel)
