from pathlib import Path
import sys
import unittest

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from septic_two_split import directions, graphs, isogeny


class SplitPencil(unittest.TestCase):
    def test_fricke(self):
        w, fixed = isogeny()
        z = sp.Symbol("z")
        self.assertEqual(set(sp.solve(fixed, z)), {0, 8})
        self.assertEqual(w.subs(z, 0), 0)

    def test_graph(self):
        self.assertEqual(set(directions()), {(1, 0, 1), (0, 1, 1), (1, 1, 2)})

    def test_units(self):
        self.assertEqual(sorted(graphs(2).values()), [2, 2, 3])
        self.assertEqual(sorted(graphs(3).values()), [2, 2, 2])
        self.assertEqual(sorted(graphs(1).values()), [2, 2, 2])


if __name__ == "__main__":
    unittest.main()
