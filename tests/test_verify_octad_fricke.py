import unittest

from computations.verify_octad_fricke import (discriminant, even_signed_basis, specialization,
                                                spin_sums)


class OctadFrickeTest(unittest.TestCase):
    def test_triality(self):
        self.assertEqual(even_signed_basis(), (8, 8, 8))

    def test_conic_pencils(self):
        self.assertEqual(discriminant().subs(dict(X=8, Y=8, Z=8, W=28, t=2)), 0)
        spin_sums()

    def test_which_edge(self):
        specialization()
