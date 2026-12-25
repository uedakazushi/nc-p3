import unittest

from computations.relative_abel import degrees, kernels


class RelativeAbel(unittest.TestCase):
    def test_two_fibers(self):
        self.assertEqual(kernels(range(6), range(6, 12)), (9, 9, 6))

    def test_overlap(self):
        self.assertEqual(kernels(range(6), range(3, 9)), (9, 9, 6))
        self.assertEqual(kernels(range(6), range(2, 8)), (9, 9, 7))

    def test_pullback(self):
        self.assertEqual(degrees(), (8, 48, 20, 6))
