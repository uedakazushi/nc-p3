import unittest

from computations.relative_trace import dimensions, hurwitz


class RelativeTrace(unittest.TestCase):
    def test_genus(self):
        self.assertEqual(hurwitz(), (28, 6, 21))

    def test_secant_quadrics(self):
        self.assertEqual(dimensions(6)[1], (6, 21))

    def test_plucker_quadric(self):
        self.assertEqual(dimensions(6)[0], (6, 20))
