import unittest

from computations.relative_secants import P, certificate, intersections, points


class RelativeSecants(unittest.TestCase):
    def test_quartic(self):
        x = next(points())
        self.assertEqual(sum(z*z for z in x) % P, 0)
        self.assertEqual(sum(i*z*z for i, z in enumerate(x)) % P, 0)

    def test_normal(self):
        self.assertEqual(certificate(), (45, 17, 28))

    def test_divisor(self):
        self.assertEqual(intersections(), (20, 48, 21))
