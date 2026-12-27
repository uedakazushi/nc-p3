"""Check the branch geometry independently of the order on individual double curves."""
from collections import Counter
import unittest

from computations.verify_igusa_sextic_geometry import (
    branch_change, branch_flats, identity, sextic_incidence,
)


class MarkedIgusaSexticTest(unittest.TestCase):
    def test_segre_and_heron(self):
        self.assertEqual(identity(), (0, 0))

    def test_line_graph(self):
        self.assertEqual(sextic_incidence(),
                         (60, {6: 20}, {3: 40}, {2: 10}))

    def test_original_flats(self):
        flats = branch_flats()
        self.assertEqual(len(flats[2]), 10)
        self.assertEqual(Counter(map(len, flats[1])), {2: 26, 3: 4})
        self.assertEqual(Counter(map(len, flats[0])), {3: 12, 4: 9, 5: 2})

    def test_branch_blowups(self):
        self.assertEqual(branch_change(),
                         ({4: 1, 5: 2}, [3]*4, 60, 56, 142, 144, 140, 70))


if __name__ == "__main__":
    unittest.main()
