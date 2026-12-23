"""Produce dyadic candidates by high precision Remez exchange.

Only the candidate search uses Decimal arithmetic. Neither verifier
imports this file. A proposal has no guarantee until both checks pass.
"""
from decimal import Decimal as D, localcontext
import argparse
import csv
import json
from pathlib import Path

ONE, HALF, ZERO = D(1), D(".5"), D(0)
# This approximation only seeds the first iteration.
PI = D("3.141592653589793238462643383279502884197169399375105820974944592307816406286208998628")


def seed(B):
    """Start near the Chebyshev extrema, in increasing order."""
    m = B+1
    z = PI/m
    diff = -z*z
    term = value = ONE
    for j in range(1, 25):
        term = term*diff/((2*j-1)*(2*j))
        value += term
    pts = [ZERO]
    u, r = ONE, value
    for _ in range(1, m):
        pts.append((1-r)/2)
        u, r = r, 2*value*r-u
    pts.append(ONE)
    return pts


def interpolate(xs, N):
    """Find the polynomial with constant alternating residual on xs."""
    ys = [x**N for x in xs]
    m = len(xs)-1
    num = den = ZERO
    signs = []
    for i, x in enumerate(xs):
        v = ONE
        for j, y in enumerate(xs):
            if i != j:
                v *= x-y
        w = 1/v
        signs.append(1 if (m-i) % 2 == 0 else -1)
        num += ys[i]*w
        den += abs(w)
    E = num/den
    if E <= 0:
        raise ArithmeticError("Insufficient precision")

    # The final site is redundant once the residual magnitude is known.
    dd = [y-s*E for s, y in zip(signs, ys[:-1])]
    for k in range(1, m):
        for i in range(m-1, k-1, -1):
            dd[i] = (dd[i]-dd[i-1])/(xs[i]-xs[i-k])

    # Convert the Newton form to coefficients of T_j(2p-1).
    c = [dd[-1]]
    for k in range(m-2, -1, -1):
        d = 4*(HALF-xs[k])
        c = [t/4 for t in c] + [ZERO, ZERO]
        new = [d*c[j]+c[j+1]+c[j-1] for j in range(len(c)-1)]
        new[1] += c[0]
        new[0] += dd[k]
        c = new
    return E, c


def prime(c):
    b = [ZERO]*(len(c)+1)
    for j in range(len(c)-1, 0, -1):
        b[j-1] = b[j+1]+(4*j)*c[j]
    b[0] /= 2
    return b[:-2]


def clenshaw(x, c):
    z = 2*x-1
    z2 = z+z
    u = v = ZERO
    for y in c[:0:-1]:
        u, v = z2*u-v+y, u
    return c[0]+z*u-v if c else ZERO


def update(N, xs, c, tol):
    d = prime(c)
    d2 = prime(d)

    def slope(x):
        return N*x**(N-1)-clenshaw(x, d)

    def value(x):
        return x**N-clenshaw(x, c)

    def find(a, b, sg):
        # Locate a derivative with the sign of the current secant.
        while True:
            y = (a+b)/2
            if not a < y < b:
                raise ArithmeticError("No derivative witness")
            if sg*slope(y) > 0:
                return y
            if sg*(value(y)-value(a)) > 0:
                b = y
            else:
                a = y

    sg = [1 if (len(xs)-2-i) % 2 == 0 else -1 for i in range(len(xs)-1)]
    mids = [find(x, y, s) for x, y, s in zip(xs, xs[1:], sg)]
    out = [ZERO]
    for i, x in enumerate(xs[1:-1]):
        a, b = mids[i], mids[i+1]
        if not a < x < b:
            x = (a+b)/2
        for it in range(4096):
            v = N*x**(N-1)
            f = v-clenshaw(x, d)
            if not f:
                break
            g = (N-1)*v/x-clenshaw(x, d2)
            if sg[i]*f > 0:
                a = x
            else:
                b = x
            t = x-f/g if g else None
            if t is not None and abs(t-x) < tol:
                break
            x = t if t is not None and a < t < b and it < 60 else (a+b)/2
            if b-a < tol:
                break
        else:
            raise ArithmeticError("Stationary point failed")
        out.append(x)
    out.append(ONE)
    return out


def make(N, B):
    if not 1 <= B < N:
        raise ValueError("Require 1 <= B < N")
    # Working precision and dyadic denominators are search parameters.
    C = N.bit_length()+B.bit_length()*3+4+(2*(B+1)**2+N-1)//N
    bits = 120+C//2+N.bit_length()+3*B.bit_length()
    coeff = C+bits+64
    with localcontext() as ctx:
        ctx.prec = 32+((coeff+2*B+24)*302)//1000
        Q, P = 1 << bits, 1 << coeff
        tol = ONE/(Q << 28)
        xs = seed(B)
        for _ in range(128):
            _, c = interpolate(xs, N)
            replace = update(N, xs, c, tol)
            drift = max(abs(x-y) for x, y in zip(replace, xs))
            if drift < tol*256:
                break
            xs = replace
        else:
            raise ArithmeticError("Exchange failed")
        return {
            "N": N, "B": B, "bits": bits, "coeff": coeff,
            "nodes": [int((x*Q).to_integral_value()) for x in xs],
            "c": [int((y*P).to_integral_value()) for y in c],
        }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pairs", nargs="*", help="Cases as N,B separated by spaces")
    parser.add_argument("--cases", type=Path, default=Path("cases.csv"))
    args = parser.parse_args()
    if args.pairs:
        jobs = [tuple(map(int, v.split(","))) for v in args.pairs]
    else:
        with args.cases.open() as f:
            jobs = [(int(r["N"]), int(r["B"])) for r in csv.DictReader(f)]
    for N, B in jobs:
        print(json.dumps(make(N, B), separators=(",", ":")), flush=True)


if __name__ == "__main__":
    main()
