from importlib.util import find_spec
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'computations'))

HAS_FLINT = find_spec('flint') is not None
if HAS_FLINT:
    import elliptic_charts as ec
    from split_inverse import _eye, _same, _tensor


@unittest.skipUnless(HAS_FLINT, 'requires python-flint')
class EllipticTests(unittest.TestCase):
    def test_two_quadratic_fields(self):
        for m in (3, 4):
            k = ec.field(m)
            self.assertEqual(ec.root(m, -1)*ec.root(m, 1), k.one)
            for x in ('1', '2/5,-3/7', '0', '3/4', [2, 7]):
                self.assertEqual(ec.coeff(k, x), ec.coeff(k, ec.pair(ec.coeff(k, x))))

    def test_cubic_power_class(self):
        k = ec.field(3)
        a, b = k.one, k.zero
        for s in (-1, 1):
            src, dst = [a, b, b], [a*3, b, b]
            g = ec.compare(3, s, src, dst)
            r, W, key = ec.chart(3, s, src, [g]*4)
            t, V, other = ec.chart(3, s, dst)
            self.assertEqual(other[0], key[0]*27)
            self.assertEqual(W.hstack(V).rank(), 1)
            self.assertEqual(r.hstack(t).rank(), 6)
            self.assertIsNone(ec.compare(3, s, src, [b, a, b]))

    def test_cubic_nonconstant_frame(self):
        k = ec.field(3)
        a, b = k.one, k.zero
        # (1+d)(1+q*d)^(-1), multiplied by N(1+d)
        q = k.unit
        src, dst = [a, b, b], [a+q**3, a-q, q**2-q]
        g = ec.compare(3, 1, src, dst)
        self.assertIsNotNone(g)
        self.assertTrue(g.det())
        r, W, _ = ec.chart(3, 1, src, [g]*4)
        t, V, _ = ec.chart(3, 1, dst)
        self.assertEqual(r.hstack(t).rank(), 6)
        self.assertEqual(W.hstack(V).rank(), 1)

    def test_quartic_frame(self):
        k = ec.field(4)
        a, q = k.one, k.unit
        for w in (k.zero, q):
            src, dst = (a, q, w), (q, q*16, w*4)
            g = ec.compare(4, -1, src, dst)
            self.assertTrue(g.det())
            r, W, _ = ec.chart(4, -1, src, [g]*4)
            t, V, _ = ec.chart(4, -1, dst)
            self.assertEqual(W.hstack(V).rank(), 1)
            self.assertEqual(r.hstack(t).rank(), 6)

    def test_specialization(self):
        k = ec.field(4)
        a, b = k.one, k.zero
        closed, base = (a, a, b), (a, a, a)
        for s in (-1, 1):
            self.assertIsNone(ec.compare(4, s, closed, base))
            self.assertIsNone(ec.compare(4, s, base, closed))
            self.assertIsNone(ec.compare(4, s, base, (a, a, 2*a)))
            self.assertIsNone(ec.compare(4, s, closed, (a, 4*a, b)))
            x = ec.chart(4, s, closed)[1]
            y = ec.chart(4, s, base)[1]
            z = ec.chart(4, s, (a, a, 9*a))[1]
            self.assertTrue(_same(z-x, (y-x).scalarmul(9*a)))

    def test_independent_frames(self):
        for m in (3, 4):
            k = ec.field(m)
            f = ec.normalized_frame(m, _eye(4, k)[1:, :].to_list_flat())
            g = ec._join(ec.generator(m), k.one)
            values = [k.one, k.one, k.zero]
            r, W, _ = ec.chart(m, 1, values)
            a, X, _ = ec.chart(m, 1, values, [f, g])
            b, Y, _ = ec.chart(m, 1, values, [f, g, g, f])
            self.assertTrue(_same(_tensor(f, g)*r, a) and _same(a, b))
            self.assertTrue(_same(W, X))
            self.assertEqual(X.hstack(Y).rank(), 2)
            self.assertEqual(b.hstack(ec._matrix(k, [Y.to_list_flat()[16*i:16*(i+1)]
                                                     for i in range(16)])).rank(), 6)

    def test_exclusions(self):
        with self.assertRaises(ValueError):
            ec.field(5)
        with self.assertRaises(ValueError):
            ec.root(3, 0)
        for m in (3, 4):
            k = ec.field(m)
            z, a = k.zero, k.one
            for vals in [(z, z, z), (z, z)]:
                with self.assertRaises(ValueError):
                    ec.chart(m, -1, vals)
            with self.assertRaises(ValueError):
                ec.chart(m, 1, [a, a, z], [_eye(4, k)])
            with self.assertRaises(ValueError):
                ec.normalized_frame(m, [z]*12)
        with self.assertRaises(ValueError):
            ec.chart(4, 1, [a, z, a])


if __name__ == '__main__':
    unittest.main()
