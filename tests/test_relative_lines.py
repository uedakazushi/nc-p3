import unittest

from flint import fmpz_mat, nmod_mat

from computations.relative_lines import gram, P, webs


class RelativeLines(unittest.TestCase):
    def test_intersections(self):
        self.assertEqual(fmpz_mat(gram()).det(), -9216)
        self.assertEqual([sum(row) for row in gram()], [18] * 10)
        self.assertEqual(sum(map(sum, gram())), 9 * 20)

    def test_nine_out_of_ten(self):
        for b in webs():
            for i in range(10):
                self.assertEqual(nmod_mat(b[:i] + b[i+1:], P).rank(), 9)

    def test_independent_periods(self):
        rows = [row for b in webs() for row in b[:9]]
        self.assertEqual(nmod_mat(rows, P).rank(), 45)
