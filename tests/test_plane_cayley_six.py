import sys
import unittest
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from plane_cayley_six import (
    incidence, graph, distances, E, LINE, PAIRS, TRIPLES,
    vertex, change, contacts,
)


class SixContactTest(unittest.TestCase):
    def test_blocks(self):
        p, w = incidence()
        self.assertEqual((len(p), len(w)), (288, 1008))
        self.assertTrue(all(len(s) == len(markings) == 6 for s, markings in w.items()))
        self.assertEqual(set(Counter(v for vs in w.values() for v in vs).values()), {21})

    def test_three(self):
        g = graph()
        self.assertTrue(all(Counter(d.values()) == {3: 35} for d in g.values()))
        self.assertEqual(len(distances()), 288)

    def test_triangles(self):
        _, w = incidence()
        b = {pair: w[contacts(LINE, E, pair)] for pair in PAIRS}
        for triple in TRIPLES:
            h, a = change(LINE, E, triple)
            self.assertEqual(change(h, a, triple), (LINE, E))
            target = vertex(a)
            self.assertEqual([p for p in PAIRS if target in b[p]],
                             [p for p in PAIRS if set(p) <= set(triple)])
