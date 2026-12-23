"""Independent upper certificate on [0,1] using derivative brackets.

All operations use integers. This module needs no mixture weights or
generation code. Its power recurrence and polynomial evaluation differ
from those in pairs.py and propose.py.
"""


def power(a, bits, N, h):
    """Enclose (a/2^bits)^N at scale 2^h from the leading exponent bit."""
    lo = hi = 1 << h
    for b in bin(N)[2:]:
        lo = lo*lo >> h
        hi = -((-hi*hi) >> h)
        if b == "1":
            lo = lo*a >> bits
            hi = -((-hi*a) >> bits)
    return lo, hi


def chebyshev(a, bits, coeff, h, second):
    """Sum coeff[j] times T_j or U_j (second=True) at 2a/2^bits-1.

    Return bounds at scale 2^h, before the common coefficient divisor.
    """
    z = 2*a - (1 << bits)
    u = v = 0
    yl = yh = 1 << h
    lo = hi = coeff[0] << h
    for j in range(1, len(coeff)):
        # T_1(z) = z and U_1(z) = 2z. Both obey the same recurrence.
        g = z if j == 1 and not second else 2*z
        p, r = (g*yl, g*yh) if g >= 0 else (g*yh, g*yl)
        u, v, yl, yh = yl, yh, (p >> bits)-v, -((-r) >> bits)-u
        k = coeff[j]
        lo += k*(yl if k >= 0 else yh)
        hi += k*(yh if k >= 0 else yl)
    return lo, hi


def certify(N, B, bits, x, t, c):
    """Return an upper bound and an alternation lower bound in units 2^-t."""
    if not all(type(v) is int for v in [N, B, bits, t, *x, *c]):
        raise ValueError("Integer data required")
    if not (1 <= B < N and bits >= 1 and t >= 1
            and len(x) == B+2 and len(c) == B+1 and x[0] == 0
            and x[-1] == 1 << bits and all(b-a > 2 for a, b in zip(x, x[1:]))):
        raise ValueError("Bracket constraints")

    # Extra precision protects the forward recurrence. Sign tests apply
    # to the resulting intervals, without assuming any rounding rate.
    h = max(t, bits) + 2*B + N.bit_length() + 32
    d = [2*j*c[j] for j in range(1, B+1)]

    def residual(a, prime):
        pl, ph = power(a, bits, N-int(prime), h)
        yl, yh = chebyshev(a, bits, d if prime else c, h, prime)
        k = N if prime else 1
        lo = k*pl + ((-yh) >> t)
        hi = k*ph - (yl >> t)
        if lo > hi:
            raise ArithmeticError("Invalid interval")
        return lo, hi

    minimum = 1 << h
    maximum = 0
    for i, a in enumerate(x):
        lo, hi = residual(a, False)
        maximum = max(maximum, abs(lo), abs(hi))
        positive = (B+1-i) % 2 == 0
        minimum = min(minimum, lo if positive else -hi)
        if 0 < i < B+1:
            l0, l1 = residual(a-1, True)
            r0, r1 = residual(a+1, True)
            crossed = (l0 > 0 and r1 < 0) if positive else (l1 < 0 and r0 > 0)
            if not crossed:
                raise ArithmeticError(("Derivative bracket", N, B, i))
    if minimum <= 0:
        raise ArithmeticError("Alternation failed")

    # The factor two from diameter cancels the factor 1/2 from Taylor.
    curvature = (N*(N-1) << t) + sum(4*j**4*abs(v) for j, v in enumerate(c))
    upper = -((-2*maximum) >> (h-t)) - ((-curvature) >> (2*bits))
    alternation = 2*minimum >> (h-t)
    return upper, alternation
