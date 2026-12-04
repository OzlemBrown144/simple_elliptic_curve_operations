# simple_elliptic_curve_operations

Point addition and scalar multiplication on a short Weierstrass curve
`y^2 = x^3 + a*x + b` over a prime field, for cryptographic prototyping.

## Usage

```python
from simple_elliptic_curve_operations import Curve, Point, add, scalar_mult

curve = Curve(p=7, a=2, b=3)
P = Point(2, 1)
Q = Point(3, 6)

R = add(curve, P, Q)
S = scalar_mult(curve, 5, P)

assert curve.contains(R)
assert curve.contains(S)
```

## Why this exists

Implementing the group law is a small amount of code, but the edge cases —
the point at infinity, doubling a point whose `y` is zero, adding a point to
its own negative — are exactly where prototypes go wrong.  This library keeps
those cases in one place and tests them directly.

The trade-off is deliberate: the code is short and dependency free, but it is
not constant time.  `scalar_mult` uses a double-and-add loop whose branches
depend on the scalar bits.  That is fine for prototyping and teaching; it is
not safe against timing attacks.

## What to watch for

The point at infinity is represented as `Point(None, None)`, not as a point
with coordinates `(0, 0)`.  Zero is a valid coordinate on many curves, so
using it as a sentinel would silently break the group law.  Functions that
take a point raise `ValueError` if the point is not on the curve, and
`inverse_mod` raises `ZeroDivisionError` when the input is not invertible.

The constructor rejects non-prime `p` and singular curves (where
`4*a^3 + 27*b^2 == 0 mod p`).  Primality is checked with a deterministic
Miller-Rabin test whose witness set is exact for all integers below
3.3e24, which covers any prime you would use in a prototype.
