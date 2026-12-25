import unittest

import sympy as sp

from computations import octad_branch_types as branch


class OctadBranchTypeTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.histogram, cls.parity = branch.classify()

    def test_orbits(self):
        self.assertEqual(branch.subsystems()[0], 107911)
        self.assertEqual(self.histogram, {1: 10, 2: 21, 3: 8, 4: 6, 6: 1, 8: 1})

    def test_closure(self):
        for subsystem in branch.subsystems()[1]:
            for i in subsystem:
                self.assertEqual(branch.act(subsystem, branch.REFLECT[i]), subsystem)

    def test_all_partitions(self):
        allowed = set()
        for s in branch.subsystems()[1]:
            for _, parts, sizes in branch.systems(s):
                self.assertEqual(sum(sizes), 8)
                self.assertEqual(sorted(i for p in parts for i in p), list(range(8)))
                allowed.add(sizes)
        self.assertEqual(len(allowed), 22)

    def test_torsion_classes(self):
        self.assertEqual({k for k, t in self.parity.items() if t[2]},
                         {"A3A3", "A3A3A1", "A7"})
        self.assertEqual(self.parity["A3A3A1"], (2, 18, 18, (4,)))
        self.assertEqual(self.parity["A7"], (4, 35, 35, (2,)))

    def test_cross_ratio(self):
        u = sp.symbols("u")
        a, b, c, d = u*u, -u*u, 1, -1
        lam = (a-c)*(b-d)/((a-d)*(b-c))
        self.assertEqual(sp.cancel(1-lam-4*u**2/(1+u**2)**2), 0)

    def test_quadratic_difference(self):
        # Two smooth conics at contact four and at two contacts of order two.
        s, t, u, v = sp.symbols("s t u v")
        x, y, z = s*s, s*t, t*t
        self.assertEqual(sp.expand(x*z-y*y+x*x), s**4)
        self.assertEqual(sp.expand(x*z-y*y+x*z), s**2*t**2)
        # A general line with coordinates (x,y,z)=(t,s,u*t+v*s).
        f = sp.discriminant(u*t*t+v*s*t-s*s, s)
        g = sp.discriminant((u+1)*t*t+v*s*t-s*s, s)
        self.assertEqual(sp.cancel(f/g-(4*u+v*v)/(4*u+4+v*v)), 0)


if __name__ == "__main__":
    unittest.main()
