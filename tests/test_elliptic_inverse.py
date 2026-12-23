"""The distinction between a first edge and ordinary repeated relations."""
from importlib.util import find_spec
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'computations'))
HAS_FLINT = find_spec('flint') is not None
if HAS_FLINT:
    from elliptic_charts import chart, entries, field, generator, _join, _matrix
    from elliptic_inverse import (Outside, first_shift, isomorphism, load, nakayama, recover,
                                  _center, _ordinary, _rotation)
    from split_inverse import _eye, _same, _tensor
    from verify_elliptic_inverse import frames


@unittest.skipUnless(HAS_FLINT, 'requires python-flint')
class InverseTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        k = field(4)
        cls.k = k
        cls.params = (k.one, k.one, k.one)
        cls.edge = chart(4, -1, cls.params)[0]
        cls.model = recover(cls.edge)

    def test_identity(self):
        self.assertEqual(self.model.sign, -1)
        self.assertEqual(first_shift(self.model), (0, self.k.one))
        self.assertTrue(_same(nakayama(self.model), _join(generator(4, -1), self.k.one)))

    def test_independent_positions(self):
        a, b, c = frames(self.k)
        r = (_tensor(a, b)*self.edge)*c
        x = recover(r)
        self.assertIsNone(first_shift(x))
        self.assertIsNone(nakayama(x))
        u, v = isomorphism(x, self.model)
        self.assertEqual((_tensor(u, v)*r).hstack(self.edge).rank(), 6)

    def test_same_geometric_orbit_different_forms(self):
        k = self.k
        changed = recover(chart(4, -1, (k.one, k.one, 2*k.one))[0])
        self.assertEqual(changed.sign, self.model.sign)
        self.assertIsNone(isomorphism(self.model, changed))

    def test_split_limit_and_orientation(self):
        k = self.k
        split = recover(chart(4, -1, (k.one, k.one, k.zero))[0])
        conjugate = recover(chart(4, 1, self.params)[0])
        self.assertIsNone(isomorphism(self.model, split))
        self.assertIsNone(isomorphism(self.model, conjugate))

    def test_cubic_twist(self):
        k = field(3)
        q = k.unit
        params = (q+1, k.one, q+3)
        d = generator(3, 1)
        h = _join(d**2, k.one)
        r = chart(3, 1, params, [_eye(4, k), h.inv()])[0]
        x = recover(r)
        self.assertEqual(first_shift(x), (2, k.one))
        self.assertTrue(_same(nakayama(x), _eye(4, k)))

    def test_dimension_tests_do_not_suffice(self):
        # Same profile and central line as the quartic model. The ternary
        # syzygy is lost for the coefficients 2 below.
        k = self.k
        p = _matrix(k, [[-1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1],
                        [0, 0, 0, 0, 0, 0, 2, 0, 0, 1, 0, 0, 0, 0, 0, 0],
                        [0, 2, 0, 0, -2, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0]]).transpose()
        r = p.hstack(self.edge[:, 3:])
        z = _center(r, 4)
        self.assertEqual(z.hstack(_eye(4, k)[:, 3:]).rank(), 1)
        with self.assertRaises(Outside):
            _rotation(_ordinary(r, z)[2])
        with self.assertRaises(Outside):
            recover(r)

    def test_rank_failure(self):
        with self.assertRaises(Outside):
            recover(self.edge[:, :5])
        with self.assertRaises(Outside):
            recover(self.edge[:, :5].hstack(self.edge[:, :1]))

    def test_input_claims_ignored(self):
        with TemporaryDirectory() as directory:
            p = Path(directory)/'edge.json'
            p.write_text(json.dumps({'order': 4, 'edge': entries(self.edge), 'sign': 1,
                                     'split': True, 'parameters': []}))
            self.assertTrue(_same(load(p), self.edge))
            self.assertEqual(recover(load(p)).sign, -1)
            p.write_text(json.dumps({'order': 4, 'edge': [[0]]}))
            with self.assertRaises(ValueError):
                load(p)


if __name__ == '__main__':
    unittest.main()
