"""The rational mixtures and bounds on their two targets.

This module depends only on the dyadic sites, the horizon and a requested
output precision. It never reads an approximating polynomial.
"""
from math import prod


def check_sites(N, B, bits, x):
    if not all(type(v) is int for v in [N, B, bits, *x]):
        raise ValueError("Integer data required")
    if not (1 <= B < N and bits >= 1 and len(x) == B+2
            and x == sorted(set(x)) and x[0] >= 0 and x[-1] <= 1 << bits):
        raise ValueError("Site constraints")


def product(block):
    """A balanced product keeps large site sets inexpensive."""
    n = len(block)
    if n < 20:
        return prod(block)
    return product(block[:n//2]) * product(block[n//2:])


def signed_denominators(x):
    """Raw signed masses are 1/d_i, then normalized within each sign."""
    return [product([a-b for j, b in enumerate(x) if j != i])
            for i, a in enumerate(x)]


def power(a, bits, N, h):
    """Bracket (a/2^bits)^N with denominator 2^h by binary powering."""
    lower = upper = 1 << h
    base_lo = base_hi = a << (h-bits)
    while N:
        if N & 1:
            lower = (lower*base_lo) >> h
            upper = -((-upper*base_hi) >> h)
        base_lo = base_lo**2 >> h
        base_hi = -((-base_hi**2) >> h)
        N >>= 1
    return lower, upper


def targets(N, B, bits, x, t):
    """Return bounds on the two failure means with denominator 2^t."""
    check_sites(N, B, bits, x)
    d = signed_denominators(x)
    scale = min(map(abs, d))
    h = max(t, bits) + N.bit_length() + B.bit_length() + 32
    totals = [[0, 0, 0, 0], [0, 0, 0, 0]]
    for a, z in zip(x, d):
        weight_lo = (scale << h) // abs(z)
        weight_hi = -((-scale << h) // abs(z))
        lo, hi = power(a, bits, N, h)
        slot = totals[int(z < 0)]
        slot[0] += weight_lo*lo
        slot[1] += weight_hi*hi
        slot[2] += weight_lo
        slot[3] += weight_hi
    out = []
    for yl, yh, wl, wh in totals:
        if wl <= 0:
            raise ArithmeticError("Increase h to separate the mass from zero")
        # The weighted sum uses scale 2^(2h), the mass scale 2^h.
        out.append((yl // (wh << (h-t)), -((-yh) // (wl << (h-t)))))
    return out
