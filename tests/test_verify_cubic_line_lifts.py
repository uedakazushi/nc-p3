"""Reproduce the lifted line and contraction covers of the cyclic pencil."""

from collections import Counter
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
import verify_cubic_line_lifts as lift


class CubicLineLiftTests(unittest.TestCase):
    def test_rotations(self):
        word = lift.word()
        for x, y in lift.PAIRS:
            self.assertEqual(abs(lift.dot(x, y)), 1)
        self.assertTrue(lift.free_rotation(lift.total(word)))
        self.assertEqual(len(lift.central_elements()), 2)
        self.assertEqual(len(lift.group(word[:3])), 648)
        self.assertEqual(lift.group(word[:3]), lift.group(word))

    def test_local_conditions(self):
        self.assertEqual(len(lift.characters()), 3**7)
        self.assertEqual(len(lift.kernel()), 3**6)
        for g in lift.word():
            self.assertEqual(len(lift.supported(g)), 9)
            self.assertEqual(lift.supported(g),
                             {lift.sub(x, lift.linear(g, x)) for x in lift.characters()})
        self.assertEqual(lift.normal_form_size(), 9**3)

    def test_translation_module(self):
        self.assertEqual(lift.translation_summary(), Counter({
            (False, 72, 729, False): 6, (True, 24, 27, True): 2,
        }))

    def test_sixes(self):
        self.assertEqual(len(lift.sixes()), 72)
        self.assertEqual(Counter(lift.levels().values()), Counter({i: 243 for i in range(3)}))
        self.assertEqual(len(lift.orbit(
            lift.sixes()[0], lambda x: (lift.move_six(g, x) for g in lift.word())
        )), 72)

    def test_components(self):
        # Check all nonzero normalized cocycles, including all label shifts
        # and all three levels of the anticanonical class.
        base = Counter({(i, 17496, 11233, (324,)*4, 0): 1 for i in range(3)})
        special = Counter({(0, 648, 385, (36,)*4, 0): 9,
                           (0, 5832, 3889, (0,)*4, 0): 2})
        for i in (1, 2):
            special[i, 1944, 1225, (54,)*4, 0] = 6
            special[i, 5832, 3889, (0,)*4, 0] = 1
        w = min(lift.central_elements())
        for z in lift.supported(lift.word()[-1]) - {lift.ZERO}:
            expected = special if lift.linear(w, z) == z else base
            self.assertEqual(lift.component_table(z), expected)


if __name__ == "__main__":
    unittest.main()
