"""Arithmetic shifts on incidence strata with a given least period."""
from importlib.util import find_spec
from pathlib import Path
import sys
import unittest

from sympy import eye, zeros

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'computations'))
if find_spec('flint'):
    from incidence_charts import window
    from incidence_shifts import extra_matrix, is_shift, mixed
    from split_representatives import representative
    from verify_incidence_fields import pencil
    from verify_incidence_shifts import bell, negative_two


@unittest.skipUnless(find_spec('flint'), 'requires python-flint')
class ShiftTests(unittest.TestCase):
    def test_symbols(self):
        bell()
        negative_two()

    def test_mixed(self):
        for q in (-1, 1, 2):
            self.assertTrue(is_shift(window(mixed(q)), 1, eye(4), eye(4)))
        with self.assertRaisesRegex(ValueError, 'nonzero'):
            mixed(0)
        with self.assertRaisesRegex(ValueError, 'rational'):
            mixed(1.5)

    def test_extra(self):
        w = representative('extra', 2, window=True)
        self.assertTrue(is_shift(w, 2, eye(4), extra_matrix(2)))
        self.assertFalse(is_shift(w, 2, eye(4), extra_matrix(-2)))
        self.assertFalse(is_shift(w, 2, eye(4), zeros(4)))
        with self.assertRaisesRegex(ValueError, 'rational'):
            is_shift(w, 2, eye(4), extra_matrix(2.0))

    def test_bw(self):
        from sympy import diag

        d = diag(1, 1, -1, -1)
        self.assertTrue(is_shift(pencil(1), 1, d, d))
        w = pencil(2)
        self.assertFalse(is_shift(w, 1, d, d))
        self.assertTrue(is_shift(w, 2, eye(4), eye(4)))
