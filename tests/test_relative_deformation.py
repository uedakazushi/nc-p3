"""Check the obstruction and the self-extension groups in the quiver example."""
import unittest

from sympy import Matrix, eye, zeros

from computations.relative_deformation import analyze


class RelativeDeformation(unittest.TestCase):
    def test_rigid_but_obstructed(self):
        self.assertEqual(analyze(zeros(0, 1), zeros(1, 0), eye(1)),
                         ((1, 0, 1), False))

    def test_nonzero_ext2_with_zero_obstruction(self):
        ext, lifts = analyze(zeros(0, 1), zeros(1, 0), zeros(1, 1))
        self.assertEqual(ext, (2, 1, 1))
        self.assertTrue(lifts)

    def test_mixed_obstruction(self):
        a = Matrix([[1, 0], [1, 0]])
        b = Matrix([[1, -1], [0, 0]])
        for c, answer in ((eye(2), False), (a, True), (b, True)):
            ext, lifts = analyze(a, b, c)
            self.assertEqual(ext[2], 1)
            self.assertEqual(lifts, answer)

    def test_zero_obstruction_space(self):
        self.assertEqual(analyze(eye(2), zeros(2, 2), eye(2))[0][2], 0)
