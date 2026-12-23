"""Independent finite-sample check using binomial powers and affinity.

Run next to certificates.jsonl. All approximations are directed integer bounds.
Here K is a scale. The two sets of relative weights lie in (0,1] and
on each side at least one relative weight equals 1. We divide interval
bounds on the numerators by opposite bounds on their normalizing masses.
No mixture weights, counts or threshold values are read from another script.
"""
from math import comb, isqrt, prod
from fractions import Fraction
from pathlib import Path
import json

if not __debug__: raise RuntimeError("Run with assertions enabled")
K = 1 << 240
# depth of the nodes, observed attempts, maximum tasks, reciprocal of tolerance
CASES = [(52,53,5*10**27,100),(51,58,5*10**22,100),
         (51,64,2*10**19,100),(51,96,10**11,100),
         (50,128,80000000,100),(50,160,900000,100),
         (49,192,30000,100),(57,58,6*10**31,200)]


def upper(a,b):
    return (a+b-1)//b


def probability(w,terms,exp):
    # Weights in [w, w+1] / K, terms / 2**exp exact.
    lo = sum(v*t for v,t in zip(w,terms))
    hi = lo + sum(terms)
    s = sum(w)
    return (K*lo)//((s+len(w))<<exp), upper(K*hi,s<<exp)


def one_law(x,D,h,B):
    q = 1<<h
    w = [(K*min(D))//v for v in D]
    target = probability(w,[p**1000 for p in x],1000*h)
    counts = []
    for k in range(B+1):
        numer = [comb(B,k)*p**k*(q-p)**(B-k) for p in x]
        counts.append(probability(w,numer,h*B)[0])
    assert sum(counts)<=K and min(counts)>0
    return target,counts


def check(row,d,B,M,rt):
    x = row['nodes']
    h = row['bits']
    assert len(x)==d+2 and sorted(set(x))==x and x[0]==0 and x[-1]==1<<h
    D = [prod(abs(p-q) for q in x if p!=q) for p in x]
    a,b = [one_law(x[i::2],D[i::2],h,B) for i in (0,1)]
    e = Fraction(max(a[0][0]-b[0][1],b[0][0]-a[0][1]),2*K)
    # Hellinger affinity is bounded below by the sum of lower radicals.
    rho = sum(isqrt(u*v) for u,v in zip(a[1],b[1]))
    h2 = Fraction(2*(K-rho),K)
    # For all m<=M both risks are at least e-(e sqrt(M)+1)*sqrt(h2).
    # Avoid rounding sqrt(M) to an integer.
    root = Fraction(1+isqrt(M*K*K-1),K)
    t = Fraction(1,rt)
    assert e>t and 0<=h2 and (e-t)**2>h2*(e*root+1)**2
    print('PASS',d,B,M,'risk > 1/'+str(rt))


if __name__ == '__main__':
    rows = {}
    with Path(__file__).with_name('certificates.jsonl').open() as src:
        for line in src:
            r=json.loads(line)
            if r['N']==1000: rows[r['B']]=r
    for d,B,M,rt in CASES:
        check(rows[d],d,B,M,rt)
    print('PASS all independent affinity checks')
