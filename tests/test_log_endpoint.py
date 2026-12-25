import sys
from pathlib import Path
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from log_endpoint import Matrix, cancel, chart, d, endpoint, prod, s, u, v, values


class Endpoint(unittest.TestCase):
    def test_scheme(self):
        self.assertEqual(len(values()), 7)
        self.assertTrue(all(g.is_zero_matrix for g in values()))

    def test_square(self):
        r, f, a = chart()
        self.assertEqual(cancel(sum(r)), 0)
        self.assertEqual(cancel(prod(r[:3])/r[3]-s**2*f), 0)
        self.assertEqual(cancel(sum(a)*f+prod(a)), 0)
        self.assertEqual(f.subs({u: 0, v: 0}), 1)
        jac = Matrix(a[:2]).jacobian([u, v])
        self.assertEqual(jac.subs({u: 0, v: 0}), Matrix.eye(2))

    def test_even_generators(self):
        self.assertEqual(endpoint(), (0, d**2, [0]*9))


if __name__ == "__main__":
    unittest.main()
