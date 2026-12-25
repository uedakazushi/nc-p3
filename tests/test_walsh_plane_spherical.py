"""All invariant determinant types and the split conic test."""

from pathlib import Path
import sys
import unittest

from sympy import Matrix, eye

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from walsh_plane_spherical import K, conic, euler, inner, jets, residue, types


class SphericalTest(unittest.TestCase):
    def test_normalizations(self):
        table = types()
        self.assertEqual(set(table), {z for z in range(256) if z.bit_count() % 2})
        for z, (c2, group) in table.items():
            self.assertEqual(len(group), 8 if c2 == 0 else 1)
            for d in group:
                self.assertEqual((inner(K, d), residue(d)), (1, z))
                v = 2+inner(d, d)-c2
                self.assertEqual(euler(2, v, 2, v, 2*inner(d, d)), 2)

    def test_wall(self):
        self.assertEqual(euler(1, 0, 2, 0, -1), 1)
        self.assertEqual(euler(1, 0, 1, 0, 1), -1)
        self.assertEqual([m for m in range(6) if 4*m-6 <= 0 and 4*m-6 != -2], [0])

    def test_family(self):
        mat, (x, y, z, s) = conic()
        for m in (mat, mat.T):
            self.assertEqual(m*m.adjugate(), (x*y-s*z*z)*eye(2))
        self.assertEqual(mat.T, mat.subs({x: y, y: x}, simultaneous=True)[::-1, ::-1])
        self.assertEqual(mat.subs({s: 0, x: 0})[1, :], Matrix([[z, y]]))
        self.assertEqual(mat.subs({s: 0, y: 0})[:, 0], Matrix([x, z]))

    def test_fixed_jets(self):
        t, m, v = jets()
        self.assertEqual(v, Matrix([[0, -t*t]]))
        self.assertEqual(m.det(), t*t)
        self.assertEqual(m.inv()*Matrix([t, 0]), Matrix([1, -1/t]))


if __name__ == '__main__':
    unittest.main()
