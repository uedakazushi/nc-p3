import sys
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))

from quantum_cuspidal import (
    branch, critical_discriminant, d, discriminant, invariants,
    reduce_d, three_isogeny, two_isogeny, x,
)


class CuspidalCover(unittest.TestCase):
    def test_singular_values(self):
        for s in (d, -d):
            self.assertEqual(critical_discriminant(s), reduce_d(-4*s*branch(s)))
            self.assertNotEqual(reduce_d(discriminant(branch(s), x)), 0)

    def test_two_isogeny(self):
        self.assertEqual(invariants(), (54000, 0, 54000))
        self.assertEqual(two_isogeny(), 0)

    def test_lattes(self):
        for s in (d, -d):
            self.assertEqual(three_isogeny(s), (0, 0, 0))
            self.assertEqual(reduce_d((3*s)**2), -3)


if __name__ == "__main__":
    unittest.main()
