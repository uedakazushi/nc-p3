"""Independent checks of the two-point move and order-six descent."""
import unittest

from computations import octad_coupled as coupled
from research.octad_descent import EXCEPTIONS, X


class CoupledOctadTest(unittest.TestCase):
    def test_orthogonal_roots(self):
        self.assertEqual(len(list(coupled.pairings(range(6)))), 15)
        self.assertEqual(coupled.lattice(), 1)

    def test_seven_walls(self):
        self.assertEqual(coupled.wall_certificate(), (6, -6))

    def test_descent_input(self):
        exceptional = [f for f, (c, _) in EXCEPTIONS.items() if sum(c) == 12]
        self.assertEqual(len(exceptional), 1)
        names = tuple(''.join(str(i+1) for i, b in enumerate(X[j]) if b)
                      for j in exceptional[0])
        self.assertEqual(names, coupled.WALLS)

    def test_joined_planes(self):
        self.assertEqual(coupled.joined_planes(3), 4)

    def test_first_evaluation(self):
        self.assertEqual(coupled.evaluation(True, 3), (3, 2, 1, 0))

    def test_second_evaluation(self):
        self.assertEqual(coupled.evaluation(False, 3), (2, 3, 2, 0))


if __name__ == "__main__":
    unittest.main()
