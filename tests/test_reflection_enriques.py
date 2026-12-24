import unittest

from computations.reflection_enriques import (Z, permutations_to, polar_cubics,
                                              smooth, sylvester)


class ReflectionEnriques(unittest.TestCase):
    def test_signed_sums(self):
        self.assertTrue(smooth((1,1,1,1,-4)))
        self.assertFalse(smooth((1,1,2,2,8)))
        self.assertFalse(smooth((1,1,1,1,4)))
        with self.assertRaises(ValueError):
            sylvester((1,1,2,2,8))

    def test_projective_permutations(self):
        self.assertEqual(len(permutations_to((1,1,2,3,5), (10,6,4,2,2))), 2)
        self.assertEqual(permutations_to((1,1,1,1,1), (1,1,1,1,2)), [])

    def test_change_of_frame(self):
        x, y, z, w = Z
        f, j, _ = sylvester((1,2,3,5,7))
        j = [q.subs(x,x+y) for q in j]
        j[0] += j[1]
        basis = polar_cubics(j)
        self.assertEqual(len(basis), 1)
        self.assertFalse((f.subs(x,x+y)/basis[0]).cancel().free_symbols)
        self.assertEqual(len(polar_cubics([t*t for t in Z])), 4)

    def test_bad_input(self):
        for b in [(0,1,1,1,1), (1,1,1,1), (1,2,3,4,0.25)]:
            with self.assertRaises(ValueError):
                sylvester(b)
        with self.assertRaises(ValueError):
            polar_cubics([Z[0]**2]*4)
