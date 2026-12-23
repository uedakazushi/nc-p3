"""Stable quotient, boundary, arithmetic and independent changes of the two frames."""
from importlib.util import find_spec
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import sys
import unittest

from sympy import Matrix, Rational, eye, zeros

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'computations'))
from sklyanin_invariants import Parameters, coefficients, parameters, section
from verify_sklyanin_invariants import branch_coefficients, quadratic, quartic


class SklyaninInvariantsTests(unittest.TestCase):
    @unittest.skipUnless(find_spec('flint'), 'requires python-flint')
    def test_cli_edge_and_equation(self):
        from verify_sklyanin_edge import rational_edge
        script = Path(__file__).resolve().parents[1]/'computations'/'sklyanin_invariants.py'
        with TemporaryDirectory() as work:
            left, right = Path(work)/'r', Path(work)/'h'
            for path, key, m in ((left, 'rows', rational_edge()), (right, 'equation', section(4, 2, 4))):
                path.write_text(json.dumps({key: [list(map(str, row)) for row in m.tolist()]}))
            data = json.loads(subprocess.check_output([sys.executable, script, left, right]))
            self.assertTrue(data['geometrically_isomorphic'])
            self.assertEqual(data['rational_marked_jacobian_scales'], ['-1/2'])

    def test_sign_and_both_discriminants(self):
        h = Matrix([[1, 0, 0], [2, -4, 1], [0, 0, 2]])
        p = parameters(h)
        self.assertEqual(p, Parameters(4, 2, 4).scaled(-2))
        self.assertEqual(p.key, ('u', 1, 2))
        self.assertEqual(p.record()['j'], '1728')
        self.assertEqual(branch_coefficients(h), [0, -4, 0, -16, 0])
        self.assertEqual(quartic(h), quartic(h.T))
        self.assertEqual(quartic(h), (-3*p.a, -27*p.b))
        self.assertEqual(parameters(-h), p.scaled(-1))

    def test_section_and_covariance(self):
        g, h = Matrix([[1, 3], [2, 0]]), Matrix([[1, 5], [0, 2]])
        for p in (Parameters(3, -2, 7), Parameters(1, 0, 2),
                  Parameters(2, 1, 0), Parameters(0, 0, 2), Parameters(-1, 0, 0)):
            x = section(p.a, p.u, p.v)
            self.assertEqual(parameters(x), p)
            m = quadratic(g).T*x*quadratic(h)/7
            target = p.scaled(g.det()*h.det()/7)
            self.assertEqual(parameters(m), target)
            self.assertEqual(target.key, p.key)
            self.assertIn(Rational(-12, 7), p.rational_scales(target))

    def test_geometric_and_rational(self):
        x = Parameters(4, 2, 4)
        self.assertEqual(x.double_x, 0)
        self.assertEqual(x.halves_x(0), (2,))
        self.assertEqual(x.halves_x(2), ())
        self.assertEqual(x.rational_period, 2)
        self.assertTrue(x.killed_by_four)
        self.assertEqual(Parameters(0, 0, 1).rational_period, 1)
        # Rational doubles need not be zero or torsion of order two.
        p = Parameters(1, 1, 3)
        c = p.double_x
        t = Parameters(p.a, c, (3*p.u**2+p.a)*(p.u-c)/(2*p.v)-p.v)
        self.assertEqual(p.b, t.b)
        self.assertFalse(t.killed_by_four)
        self.assertEqual(t.rational_period, 1)

    def test_extra_automorphisms_and_twists(self):
        for x, y, d, count in [
                ((3, 1, 0), (12, 2, 0), 2, 14),
                ((0, 0, 1), (0, 0, 2), 3, 8),
                ((1, 0, 0), (-1, 0, 0), 4, 13)]:
            p, q = Parameters(*x), Parameters(*y)
            self.assertEqual(p.key, q.key)
            self.assertFalse(p.rational_scales(q))
            self.assertEqual(p.symmetry, d)
            self.assertEqual(p.record()['indexed_projective_order'], 16*d)
            self.assertEqual(p.record()['geometric_graded_classes'], count)
        self.assertNotEqual(Parameters(1, 0, 0).key, Parameters(4, 2, 4).key)

    def test_singular_boundary_and_input(self):
        for d in (-1, 0, 1, 2):
            h = Matrix([[0, 0, 1], [0, -2*d, 0], [1, 0, 0]])
            self.assertEqual(coefficients(h)[1], Rational(4*(2+d*d), 3))
            with self.assertRaisesRegex(ValueError, 'Singular'):
                parameters(h)
        for h in (eye(2), zeros(3), Matrix.diag(0, 1, 0), eye(3)*0.75):
            with self.assertRaises(ValueError):
                parameters(h)
        with self.assertRaises(ValueError):
            Parameters(1, 0, 0.5)
