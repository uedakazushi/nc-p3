"""Connected arrangements of indexed AS windows and lifting through a base locus."""
from importlib.util import find_spec
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'computations'))
HAS_SYMPY = find_spec('sympy') is not None
if HAS_SYMPY:
    import sympy as sp
    from as_connections import interpolate, network, parse, shortest


@unittest.skipUnless(HAS_SYMPY, 'requires sympy')
class ConnectionTests(unittest.TestCase):
    def test_support_validation(self):
        self.assertEqual(parse('WC:2'), 'CW')
        for text in ('', 'LQE', 'LQNP', 'NP', 'C:4', 'W:3', 'W:', 'W:01',
                     'W::1', 'WW', 'X', 'WE', 'W?:1', 'BW:4'):
            with self.subTest(text=text), self.assertRaises(ValueError):
                parse(text)
        with self.assertRaises(ValueError):
            network([])

    def test_chains(self):
        self.assertEqual(shortest('BW:2', 'CW:1')['length'], 1)
        self.assertEqual(shortest('W:4', 'E:1')['length'], 3)
        self.assertIsNone(shortest('h:2', 'W:1'))
        path = shortest('h:2', 't:2')
        self.assertEqual(path['components'], 'hMt')
        self.assertEqual(path['generic_periods'], [2, 1, 2])
        self.assertEqual(path['period_one_joints'], [('h', 'M', 'Mh'), ('M', 't', 'Mt')])
        self.assertEqual(shortest('a', 'a')['length'], 1)

    def test_connected_cover(self):
        self.assertEqual(network(['S', 'B', 'C', 'E', 'W'])['length'], 6)
        self.assertEqual(network(['CW', 'BW:2', 'W:4'])['length'], 1)
        self.assertIsNone(network(['S', 'h', 'M']))
        self.assertIsNone(network(['b', 'c']))

    def test_different_orders(self):
        t, x, y = sp.symbols('t x y')
        forms = [x**2, x*y, y**2, 0]
        nodes = [(0, (t, t**2), 2), (1, (t**3, t**2), 1), (-1, (1, 1), 0)]
        params, values, orders = interpolate(t, [x, y], forms, nodes)
        self.assertEqual(orders, (2, 4, 0))
        a, b, c, z = values
        self.assertEqual(z, 0)
        self.assertNotEqual(a.subs(t, 0), 0)
        self.assertNotEqual(c.subs(t, 1), 0)
        self.assertEqual(sp.expand(a*c-b*b), 0)
        self.assertEqual(sp.rem(b-t*a, t**3, t), 0)
        self.assertEqual(sp.rem(b-(t-1)*c, (t-1)**2, t), 0)
        self.assertEqual([p.subs(t, -1) for p in params], [1, 1])

    def test_invalid_lifts(self):
        t, h = sp.symbols('t h')
        node = (0, (t,), 0)
        for nodes in ([], [node, node], [(0, (0,), 1)], [(1, (t,), -1)],
                      [(1, (t, t), 1)]):
            with self.subTest(nodes=nodes), self.assertRaises(ValueError):
                interpolate(t, [h], [h, h**3], nodes)
