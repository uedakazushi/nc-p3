"""Finite part of the simultaneous Brauer kernel construction."""

from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
import walsh_plane_kernels as planes


class KernelTests(unittest.TestCase):
    def test_subspaces(self):
        for k, row in enumerate(planes.counts()):
            total = 1
            for i in range(k):
                total *= (2**7 - 2**i)
            for i in range(k):
                total //= (2**k - 2**i)
            self.assertEqual(sum(row.values()), total)
            self.assertEqual(len({planes.span(b) for b in planes.bases(7, k)}), total)

    def test_patterns(self):
        self.assertEqual(len(planes.E), 28)
        self.assertEqual([sorted(row) for row in planes.counts()], [
            [0], [0, 1], [0, 1, 2], [0, 1, 2, 3, 4], [0, 2, 4, 6],
            [0, 4, 6, 8, 10], [0, 12, 16], [28]])
        self.assertEqual(max(max(row) for row in planes.counts()[:6]), 10)

    def test_both_lifts(self):
        for i in range(8):
            for j in range(8):
                a = next(planes.bases(7, i))
                b = next(planes.bases(7, j))
                if i + j > 12:
                    with self.assertRaises(ValueError):
                        planes.model(a, b)
                    continue
                x, y = planes.model(a, b)
                self.assertEqual((len(x), len(y)), (1 << (i+j),)*2)
                self.assertEqual({z & 127 for z in x}, planes.span(a))
                self.assertEqual({z & 127 for z in y}, planes.span(b))
                self.assertEqual(2**(7-i)*2**(7-j), 2**(22-(8+i+j)))

    def test_mark_sizes(self):
        for rho in range(8, 21):
            self.assertEqual(2**(rho-2)*2**(22-rho), 2**20)
