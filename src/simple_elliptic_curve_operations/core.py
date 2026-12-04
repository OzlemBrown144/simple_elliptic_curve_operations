"""Elliptic curve point addition and scalar multiplication over a prime field.

This module implements the affine Weierstrass group law for curves of the
form ``y^2 = x^3 + a*x + b`` over the prime field ``F_p``.  It is intended for
cryptographic prototyping, not for production use: it is deliberately small,
dependency free, and easy to read.  The trade-off is speed and side-channel
resistance.  In particular, scalar multiplication uses a simple double-and-add
loop whose control flow depends on the scalar bits.  If you need constant-time
behaviour, this is not the code to use.

All arithmetic is exact integer arithmetic modulo ``p``.  There is no floating
point anywhere, so no tolerance is needed when comparing values.
"""

from __future__ import annotations

from typing import Optional, Tuple


def inverse_mod(a: int, p: int) -> int:
    """Return the multiplicative inverse of ``a`` modulo ``p``.

    ``p`` must be prime and ``a`` must not be divisible by ``p``.  We use the
extended Euclidean algorithm rather than ``pow(a, -1, p)`` so that the same
    logic is available on older interpreters and so that the failure mode is
    explicit: a non-invertible input raises ``ZeroDivisionError`` instead of
    returning a value that silently breaks the group law.
    """
    if p <= 1:
        raise ValueError("modulus must be greater than 1")
    a %= p
    if a == 0:
        raise ZeroDivisionError("0 has no inverse modulo p")
    # Extended Euclidean algorithm.
    old_r, r = a, p
    old_s, s = 1, 0
    while r != 0:
        q = old_r // r
        old_r, r = r, old_r - q * r
        old_s, s = s, old_s - q * s
    if old_r != 1:
        raise ZeroDivisionError("value is not invertible modulo p")
    return old_s % p


class Curve:
    """A short Weierstrass curve ``y^2 = x^3 + a*x + b`` over ``F_p``.

    The discriminant ``4*a^3 + 27*b^2`` must be non-zero modulo ``p``;
    otherwise the curve is singular and the group law below is not valid.
    We check this in the constructor so that a bad curve fails early rather
    than producing nonsense points later.
    """

    __slots__ = ("p", "a", "b")

    def __init__(self, p: int, a: int, b: int) -> None:
        if p <= 3 or not _is_probable_prime(p):
            raise ValueError("p must be a prime greater than 3")
        self.p = p
        self.a = a % p
        self.b = b % p
        disc = (4 * self.a**3 + 27 * self.b**2) % p
        if disc == 0:
            raise ValueError("curve is singular (discriminant is zero mod p)")

    def contains(self, point: "Point") -> bool:
        """Return ``True`` if ``point`` satisfies the curve equation."""
        if point.is_infinity:
            return True
        x, y = point.x % self.p, point.y % self.p
        return (y * y - (x * x * x + self.a * x + self.b)) % self.p == 0

    def __repr__(self) -> str:  # pragma: no cover - debugging aid
        return f"Curve(p={self.p}, a={self.a}, b={self.b})"


class Point:
    """A point on a Weierstrass curve, or the point at infinity.

    The point at infinity is represented by ``Point(None, None)``.  We use
    ``None`` rather than a sentinel integer because ``0`` is a perfectly valid
    coordinate on many curves, and conflating the two is a classic source of
    bugs in toy implementations.
    """

    __slots__ = ("x", "y")

    def __init__(self, x: Optional[int], y: Optional[int]) -> None:
        if (x is None) != (y is None):
            raise ValueError("both coordinates must be None or both must be set")
        self.x = x
        self.y = y

    @property
    def is_infinity(self) -> bool:
        return self.x is None

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, Point):
            return NotImplemented
        return self.x == other.x and self.y == other.y

    def __hash__(self) -> int:
        return hash((self.x, self.y))

    def __repr__(self) -> str:  # pragma: no cover - debugging aid
        if self.is_infinity:
            return "Point(infinity)"
        return f"Point({self.x}, {self.y})"


def add(curve: Curve, p1: Point, p2: Point) -> Point:
    """Return ``p1 + p2`` on ``curve``.

    Handles the identity element, the doubling case, and the vertical-line
    case where the result is the point at infinity.  All three are common
    enough in scalar multiplication that folding them into one function keeps
    the call sites simple.
    """
    if not curve.contains(p1) or not curve.contains(p2):
        raise ValueError("point is not on the curve")
    if p1.is_infinity:
        return p2
    if p2.is_infinity:
        return p1

    x1, y1 = p1.x % curve.p, p1.y % curve.p
    x2, y2 = p2.x % curve.p, p2.y % curve.p

    if x1 == x2 and (y1 + y2) % curve.p == 0:
        # Vertical line: p1 + (-p1) = O.
        return Point(None, None)

    if x1 == x2 and y1 == y2:
        # Doubling: slope = (3*x^2 + a) / (2*y).
        if y1 == 0:
            # Tangent is vertical; the point has order 2.
            return Point(None, None)
        slope = (3 * x1 * x1 + curve.a) * inverse_mod(2 * y1, curve.p) % curve.p
    else:
        slope = (y2 - y1) * inverse_mod(x2 - x1, curve.p) % curve.p

    x3 = (slope * slope - x1 - x2) % curve.p
    y3 = (slope * (x1 - x3) - y1) % curve.p
    return Point(x3, y3)


def scalar_mult(curve: Curve, k: int, point: Point) -> Point:
    """Return ``k * point`` using a left-to-right double-and-add loop.

    ``k`` may be negative; ``-k * P`` is computed as ``k * (-P)``.  A scalar
    of zero returns the point at infinity, which is the group identity.
    """
    if not curve.contains(point):
        raise ValueError("point is not on the curve")
    if point.is_infinity:
        return Point(None, None)
    if k < 0:
        return scalar_mult(curve, -k, Point(point.x, (-point.y) % curve.p))
    if k == 0:
        return Point(None, None)

    result = Point(None, None)
    addend = point
    while k:
        if k & 1:
            result = add(curve, result, addend)
        addend = add(curve, addend, addend)
        k >>= 1
    return result


def _is_probable_prime(n: int) -> bool:
    """Deterministic Miller-Rabin for the range we care about.

    The set of witnesses below is known to be deterministic for all
    ``n < 3_317_044_064_679_887_385_961_981``.  Cryptographic prototyping
    uses primes far smaller than that, so this is exact for our purposes and
    avoids pulling in a dependency.
    """
    if n < 2:
        return False
    small_primes = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for sp in small_primes:
        if n % sp == 0:
            return n == sp
    d = n - 1
    r = 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True
