"""Representative tensors for strata with specified support and period."""
from importlib.util import find_spec
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'computations'))
if find_spec('flint'):
    import verify_incidence_fields as models


@unittest.skipUnless(find_spec('flint'), 'requires python-flint')
class IncidenceFieldTests(unittest.TestCase):
    def test_pencils(self):
        with self.assertRaises(ValueError):
            models.pencil(4)
        a, b = (models.pencil(period) for period in (1, 2))
        self.assertNotEqual(a.columnspace(), b.columnspace())
        for w in (a, b):
            self.assertEqual(models.recognize(w), ['B', 'W'])

    def test_negative(self):
        points = list(models.negative())
        self.assertEqual([(name, i) for name, i, w in points],
                         [('C', 1), ('C', 2), ('CW', 1), ('CW', 2)])
        for _, _, w in points:
            self.assertTrue(models.recognize(w, as_only=True))

    def test_cyclic(self):
        w = models.cyclic_walsh()
        self.assertEqual(list(w), [w[64*(i % 4)+i//4] for i in range(256)])
        self.assertEqual(models.recognize(w), ['W'])
