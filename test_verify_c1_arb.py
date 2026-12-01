import unittest
from fractions import Fraction
from itertools import combinations

from flint import arb

from verify_c1_arb import coupled_norm_cap


class CoupledNormTest(unittest.TestCase):
    def test_all_seven_mode_off_diagonals(self):
        # PSD lower-right block M = s s^T / 14. Each two-mode bound is tight.
        signs = (1, -1, 1, -1, 1, -1, 1)
        entries = [Fraction(a * b, 14) for a, b in combinations(signs, 2)]
        self.assertEqual(len(entries), 21)
        mb_norm = sum(map(abs, entries))
        self.assertEqual(mb_norm, Fraction(3, 2))

        # S = 7/14 = 1/2 with u = 0. At K = 16, sqrt(2*K*S) = 4.
        # All terms in this accounting test, including the Arb square root, are exact.
        other_terms = 2 + 1 + 4 + Fraction(1, 2) + Fraction(1, 4) + Fraction(1, 2)
        expected = other_terms + mb_norm
        cap = coupled_norm_cap(16, arb(1) / 2)
        self.assertEqual(cap, arb(expected.numerator) / expected.denominator)


if __name__ == '__main__':
    unittest.main()
