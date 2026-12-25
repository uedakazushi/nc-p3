from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
import cubic_luroth_icosahedral as t


class Icosahedral(unittest.TestCase):
    def test_letters(self):
        self.assertEqual(len(t.klein()), 5)
        self.assertTrue(all(len(k) == 4 for k in t.klein()))
        self.assertEqual(t.letters(), t.S)

    def test_fifths(self):
        a, b = t.fifths()
        self.assertEqual((len(a), len(b), len(a & b)), (12, 12, 0))
        x = (1, 0, 2, 3, 4)
        self.assertEqual({t.conjugate(x, g) for g in a}, b)

    def test_lift_and_net(self):
        self.assertEqual(t.signs().total(), 128)
        self.assertEqual(t.Counter(t.signs().values()), {2: 64})
        self.assertEqual(t.alternating(t.net()).det() % t.P, 47)


if __name__ == '__main__':
    unittest.main()
