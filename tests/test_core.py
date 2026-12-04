import unittest

from simple_elliptic_curve_operations import Curve, Point, add, scalar_mult, inverse_mod


class InverseModTests(unittest.TestCase):
    def test_basic(self):
        self.assertEqual(inverse_mod(3, 7), 5)

    def test_zero_raises(self):
        with self.assertRaises(ZeroDivisionError):
            inverse_mod(0, 7)

    def test_non_invertible_raises(self):
        with self.assertRaises(ZeroDivisionError):
            inverse_mod(4, 8)


class CurveTests(unittest.TestCase):
    def test_singular_rejected(self):
        # y^2 = x^3 + 3x + 2 over F_5 has discriminant 4*27 + 27*4 = 216 = 1 mod 5,
        # not zero; use a genuinely singular one instead.
        with self.assertRaises(ValueError):
            Curve(5, 0, 0)

    def test_non_prime_rejected(self):
        with self.assertRaises(ValueError):
            Curve(9, 1, 1)

    def test_contains(self):
        curve = Curve(7, 2, 3)
        # Find a point by brute force; 0 works: 0 = 0 + 0 + 3 mod 7? no.
        # x=1: 1 + 2 + 3 = 6, sqrt(6) mod 7 is not a square.
        # x=2: 8 + 4 + 3 = 15 = 1 mod 7, y = 1.
        self.assertTrue(curve.contains(Point(2, 1)))
        self.assertFalse(curve.contains(Point(2, 2)))

    def test_contains_infinity(self):
        curve = Curve(7, 2, 3)
        self.assertTrue(curve.contains(Point(None, None)))


class GroupLawTests(unittest.TestCase):
    def setUp(self):
        # y^2 = x^3 + 2x + 3 over F_7.
        self.curve = Curve(7, 2, 3)
        self.p = Point(2, 1)

    def test_infinity_is_identity(self):
        self.assertEqual(add(self.curve, Point(None, None), self.p), self.p)
        self.assertEqual(add(self.curve, self.p, Point(None, None)), self.p)

    def test_doubling(self):
        # Compute 2P by hand: slope = (3*4 + 2) / (2*1) = 14/2 = 7 = 0 mod 7.
        # x3 = 0 - 4 = -4 = 3, y3 = 0*(2-3) - 1 = -1 = 6.
        self.assertEqual(add(self.curve, self.p, self.p), Point(3, 6))

    def test_inverse_point_sums_to_infinity(self):
        neg = Point(2, (-1) % 7)
        self.assertEqual(add(self.curve, self.p, neg), Point(None, None))

    def test_off_curve_rejected(self):
        with self.assertRaises(ValueError):
            add(self.curve, self.p, Point(0, 0))


class ScalarMultTests(unittest.TestCase):
    def setUp(self):
        self.curve = Curve(7, 2, 3)
        self.p = Point(2, 1)

    def test_zero(self):
        self.assertEqual(scalar_mult(self.curve, 0, self.p), Point(None, None))

    def test_one(self):
        self.assertEqual(scalar_mult(self.curve, 1, self.p), self.p)

    def test_two_matches_add(self):
        self.assertEqual(scalar_mult(self.curve, 2, self.p), add(self.curve, self.p, self.p))

    def test_negative(self):
        self.assertEqual(
            scalar_mult(self.curve, -1, self.p),
            Point(2, (-1) % 7),
        )

    def test_distributive_over_addition(self):
        q = add(self.curve, self.p, self.p)
        lhs = scalar_mult(self.curve, 3, add(self.curve, self.p, q))
        rhs = add(self.curve, scalar_mult(self.curve, 3, self.p), scalar_mult(self.curve, 3, q))
        self.assertEqual(lhs, rhs)

    def test_infinity_scalar_mult(self):
        self.assertEqual(scalar_mult(self.curve, 5, Point(None, None)), Point(None, None))


if __name__ == "__main__":
    unittest.main()
