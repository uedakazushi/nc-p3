from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
from reflection_six_fibers import fibers
from reflection_six_marks import SixMarks


class SixFibers(unittest.TestCase):
    def test_profiles(self):
        self.assertEqual(fibers(2), [4, 2, 2, 1, 1])
        for m in range(3, 33):
            expected = [8, 3, 3, 1, 1] if m % 2 == 0 else [2]*3+[1]*10
            self.assertEqual(fibers(m), expected)

    def test_extra(self):
        self.assertEqual(fibers(3, True), [2, 1, 1, 1, 1])
        self.assertEqual(fibers(2, True), [2, 2, 1])

    def test_mixed(self):
        for m in range(2, 19):
            count = 0
            for group in SixMarks(m).groups().values():
                choices = {g is None for g, h in group}
                count += int(len(choices) == 2)
            self.assertEqual(count, 2 if m % 2 == 0 else 0)


if __name__ == "__main__":
    unittest.main()
