#!/usr/bin/env python3
"""Rational enclosures and algebraic coefficients for the Appendix.
Normalization A(s) uses the target exp(-x*x/4).

Python 3.9+. Interval endpoints are integers in units 1/S. All
calculations after input parameters use integers or fractions.
"""
from fractions import Fraction as F
from math import comb, factorial, isqrt

S = 10**145
ONE = (S,S)
ZERO = (0,0)


def rational(x):
    a = F(x)*S
    return a.numerator//a.denominator, -((-a.numerator)//a.denominator)


def add(a,b):
    return a[0]+b[0], a[1]+b[1]


def mul(a,b):
    p = a[0]*b[0], a[0]*b[1], a[1]*b[0], a[1]*b[1]
    return min(p)//S, -((-max(p))//S)


def divide(a,b):
    if b[0] <= 0:
        raise ArithmeticError('nonpositive divisor')
    return mul(a,(S*S//b[1], -((-S*S)//b[0])))


def isqrt_interval(a):
    lo, hi = a
    return isqrt(lo*S), isqrt(hi*S)+1


def dot(a,b):
    lo = hi = 0
    for x,y in zip(a,b):
        t,u = mul(x,y)
        lo += t
        hi += u
    return lo, hi


def exponential(x):
    """An enclosure of exp(x), x >= 0, by geometric majorization."""
    x = F(x)
    assert x >= 0
    t = F(1)
    a = F(1)
    for k in range(1,10000):
        t *= x/k
        a += t
        if k > 2*x and t < F(1,S):
            # Sum beyond k is smaller than t for x>0.
            return rational(a)[0], rational(a+t)[1]
    raise ArithmeticError('Taylor truncation too short')


def pi_enclosure():
    # 4 atan(1/5)-atan(1/239)=pi/4 by the tangent addition formula.
    def atan(r):
        v = sum(F((-1)**k,(2*k+1)*r**(2*k+1)) for k in range(120))
        return v, v + F(1,241*r**241)
    x,y = atan(5)
    a,b = atan(239)
    return rational(16*x-4*b)[0], rational(16*y-4*a)[1]


def moments(n, M):
    # J_k = integral from 0 to infinity of
    # (s/n)^k exp(-s-s*s/(2n)) ds. Ratios are continued fractions.
    top = 100*n
    assert top > 2*M
    ratios = [None]*(top+1)
    ratios[top] = (0, S*top//n)
    for k in range(top-1,0,-1):
        ratios[k] = divide(rational(F(k,n)),add(ONE,ratios[k+1]))
    J = [divide(ONE,add(ONE,ratios[1]))]
    for k in range(1,2*M+1):
        J.append(mul(J[-1],ratios[k]))
    return J


def enclosure(sigma):
    # sigma = 2s
    n = sigma**2
    M = n
    J = moments(n,M)
    G = [J[i:i+M] for i in range(M)]
    D = [rational(F(-n,2)**i/factorial(i)) for i in range(M)]
    err = mul(rational(F(n,2)**M/factorial(M)),J[2*M])[1]
    # Restrict the kernel to M Taylor terms, using its exact Gram matrix.
    def apply(u):
        return [mul(a,dot(g,u)) for g,a in zip(G,D)]
    def norm2(u):
        return dot(u,[dot(g,u) for g in G])
    v = [ONE]+[ZERO]*(M-1)
    for _ in range(14):
        v = apply(v)
    u = apply(v)
    w = norm2(v)
    q = divide(dot(u,[dot(g,v) for g in G]),w)
    r2 = divide(norm2(u),w)[1]-mul(q,q)[0]
    assert r2 >= 0 and 4*(q[0]-err) >= 3*S and sigma >= 4
    # Spectral separation by the first-order Hilbert-Schmidt estimate.
    # The rest of the spectrum is below 1/4. Apply Temple's inequality.
    hi = q[1]+err+4*(r2+(err*err+S-1)//S)
    lo = q[0]-err
    # The normalized reflected-frequency bound is 6*n*exp(1-n).
    alias = divide(rational(6*n),exponential(F(n-1)))[1]
    normalized = lo-alias, hi+alias
    factor = mul(rational(sigma),mul(isqrt_interval(pi_enclosure()),exponential(F(n,4))))
    return normalized, divide(normalized,factor)


def show(a, digits):
    def fmt(x):
        return str(x//(10**digits))+'.'+str(x%(10**digits)).zfill(digits)
    ab = a[0]*(10**digits)//S, -((-a[1]*(10**digits))//S)
    return '['+fmt(ab[0])+', '+fmt(ab[1])+']'


def coefficients(order):
    # Vectors are stored as polynomials multiplying exp(-s/2).
    vectors = [[F(1)]]
    scalars = [F(1)]
    for j in range(1,order+1):
        t = [F()]*(2*j+1)
        for i in range(1,j+1):
            c = F((-1)**i,4**i*factorial(i))
            for k in range(2*i+1):
                a = sum(v*factorial(2*i-k+l) for l,v in enumerate(vectors[j-i]))
                t[k] += c*comb(2*i,k)*a
            if i < j:
                for k,v in enumerate(vectors[j-i]):
                    t[k] -= scalars[i]*v
        scalars.append(sum(v*factorial(k) for k,v in enumerate(t)))
        t[0] -= scalars[-1]
        vectors.append(t)
    return scalars


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O to enable the interval checks')
    c = coefficients(7)
    assert c[:3] == [1,F(-3,2),F(25,4)]
    print('normalized coefficients in powers of s^(-2)')
    print(' '.join(str(a/(4**k)) for k,a in enumerate(c)))
    for sigma in (4,5,6,8):
        a,b = enclosure(sigma)
        print('s',F(sigma,2))
        print('normalized',show(a,30))
        print('A',show(b,41))
