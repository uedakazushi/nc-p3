"""Check the contact Prym at the explicit point with two polarizations."""

from importlib.util import find_spec
from pathlib import Path
import sys
import unittest

if find_spec("flint"):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
    import verify_cubic_prym_jet as jet


@unittest.skipUnless(find_spec("flint"), "requires python-flint")
class ContactPrymTests(unittest.TestCase):
    def test_branch_and_flexes(self):
        x, y, z = jet.VAR
        f = jet.F - (x**3+y**3+z**3-5*x*y*z)
        delta = 2*(x*x-z*z)**2 + x*y*z*(-x+y-8*z)
        g = 2*jet.branch(jet.ALPHA, jet.BETA) - delta
        for difference in (f, g):
            self.assertTrue(jet.sp.Poly(difference, x, y, z, modulus=jet.P).is_zero)
        for c in (1, jet.ROOT):
            sub = {x: 1, y: -c-jet.KAPPA*c*c*z}
            self.assertTrue(jet.sp.Poly(jet.tangent(c).subs(sub), z, modulus=jet.P).is_zero)
            flex = jet.sp.Poly(jet.F.subs(sub), z, modulus=jet.P)
            self.assertEqual(flex.monoms(), [(3,)])

    def test_residues(self):
        restriction, u = jet.data()
        self.assertEqual(restriction.rank(), 11)
        self.assertEqual(u.rank(), 5)
        scaling = jet.nmod_mat([[*jet.ALPHA, *(2*b for b in jet.BETA)]], jet.P)
        self.assertEqual((scaling*u).rank(), 0)

    def test_koszul(self):
        restriction, u = jet.data()
        for block, mult in ((u, restriction), (jet.exchange(u), jet.exchange(restriction))):
            dim, c = jet.relations(block)
            self.assertEqual(dim, 6)
            self.assertEqual(c.rank(), 24)
            self.assertEqual((mult*c.transpose()).rank(), 0)

    def test_intertwiners(self):
        self.assertEqual(jet.intertwiner_dimension(jet.data()[1]), 2)


if __name__ == "__main__":
    unittest.main()
