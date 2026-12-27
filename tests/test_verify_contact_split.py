"""The sign patterns with a fixed cubic, and the two marked exchange factors."""
import unittest

from computations.verify_contact_split import exchange, signed_spectra


class TestContactSplit(unittest.TestCase):
    def test_signed_spectra(self):
        self.assertEqual(signed_spectra(), [0, 0, 36, 12, 72])

    def test_exchange(self):
        self.assertEqual(exchange(), (0,)*3)
