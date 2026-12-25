"""Signs for the pair of dg models and the Picard-curve equivalence."""

from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from walsh_fourfold import check_cuts, composite, contraction, differential, picard, reversal


class FourfoldTests(unittest.TestCase):
    def test_cut_complex(self):
        self.assertEqual(check_cuts(9), 511)

    def test_contraction_square(self):
        for cuts in range(128):
            self.assertFalse(composite(contraction, contraction, 8, cuts))

    def test_insertion(self):
        self.assertEqual(differential(6, 0b01001),
                         {0b01011: -1, 0b01101: -1, 0b11001: 1})

    def test_cech_boundary(self):
        for i in range(10):
            for j in range(i+2):
                self.assertEqual(reversal(i+1)*(-1)**j, reversal(i)*(-1)**(i+1-j))

    def test_graded_opposite(self):
        for i in range(10):
            for j in range(10):
                self.assertEqual(reversal(i+j), reversal(i)*reversal(j)*(-1)**(i*j))

    def test_points(self):
        self.assertEqual(picard(), {1: 8, 3: 8, 5: 8, 7: 8})
        self.assertEqual({min(x, 8-x) for x in picard()}, {1, 3})
        self.assertTrue(all((9*x-x) % 8 == 0 for x in picard()))


if __name__ == '__main__':
    unittest.main()
