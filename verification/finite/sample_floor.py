"""Certified lower bounds for finite pass@1000 extrapolation.

Only the proposed rational sites are needed.
Run python3 -B sample_floor.py [path/to/finite/certificates.jsonl]
"""
import json,sys
from pathlib import Path
from math import prod, lcm, isqrt
from fractions import Fraction as F

if not __debug__: raise RuntimeError("Run without -O")
H=224
S=1 << H


def sources(row):
    d,n,b = row['B'],row['N'],row['bits']
    x=row['nodes']; Q=1 << b
    assert n==1000 and len(x)==d+2 and x==sorted(set(x)) and x[0]==0 and x[-1]==Q
    # Compute signed masses by exact Lagrange weights.
    z=[prod(a-v for v in x if v!=a) for a in x]
    scale=lcm(*z)
    weights=[scale//v for v in z]
    M=sum(w for w in weights if w>0)
    assert sum(weights)==0<M
    # Round each mass and target downward in units 1/S.
    data=[(a,int(w<0),(abs(w)*S)//M) for a,w in zip(x,weights)]
    y=[0,0]
    for a,sign,w in data:
        y[sign]+= w*((pow(a,n)*S)>>(n*b))
    # Sum-of-products error for either probability ≤ (#atoms+1)/S.
    half=F(y[0]-y[1]-(len(x)+1)*S,2*S*S)
    return d,b,data,half


def bound(row,budgets):
    d,b,data,e=sources(row)
    Q=1 << b
    assert min(budgets)>d and max(budgets)<1000
    counts={B:[[0]*(B+1),[0]*(B+1)] for B in budgets}
    for x,side,w in data:
        # Each entry is a lower bound on a conditional binomial mass.
        # One downward rounding per step, absolute error ≤ t/S.
        v=[S]
        for t in range(1,max(budgets)+1):
            v=[((Q-x)*y+x*z)>>b for y,z in zip(v+[0],[0]+v)]
            if t in counts:
                h=counts[t][side]
                for k,j in enumerate(v):
                    h[k]+=w*j
    for B in budgets:
        # Each mixture count probability lies in [a,a+err]/S².
        err=(B+len(data))*S
        chi=0
        for a,c in zip(*counts[B]):
            assert min(a,c)>0
            u=abs(a-c)+err
            # Each outward rounding puts the answer in units 1/S.
            chi+= - ((-u*u)//(S*min(a,c)))
        yield B,e,F(chi,S)


# Each (d,B,M,e,chi,target) certifies that depths at most B and task counts
# at most M cannot attain expected absolute error target for pass@1000.
CLAIMS = [
    (52, 53, 5*10**27, '0.01026',  '4.83e-31', '0.01'),
    (51, 58, 5*10**22, '0.01155',  '1.42e-24', '0.01'),
    (51, 64, 2*10**19, '0.01155',  '2.87e-21', '0.01'),
    (51, 96,    10**11,'0.01155',  '4.07e-13', '0.01'),
    (50,128, 8*10**7,  '0.01299',  '2.58e-9',  '0.01'),
    (50,160, 9*10**5,  '0.01299',  '1.98e-7',  '0.01'),
    (49,192, 3*10**4,  '0.01458',  '5.77e-6',  '0.01'),
    (57, 58, 6*10**31, '0.005508', '5.22e-34', '0.005'),
]


def check(path):
    rows={r['B']:r for r in map(json.loads,path.read_text().splitlines()) if r['N']==1000}
    verified={}
    for d in sorted({v[0] for v in CLAIMS}):
        budgets=[v[1] for v in CLAIMS if v[0]==d]
        for B,e,chi in bound(rows[d],budgets):
            verified[d,B]=(e,chi)
    for d,B,M,minimum,maximum,target in CLAIMS:
        e,chi=verified[d,B]
        e0,c0,t=map(F,[minimum,maximum,target])
        assert e>e0>t>0 and 0<chi<c0
        # e0-(e0*sqrt(M)+1)*sqrt(c0)/2 > t. Integer comparisons only.
        root=1+isqrt(M-1)
        assert 4*(e0-t)**2>(e0*root+1)**2*c0
        print(f'B={B}, d={d}, half-gap>{minimum}, chi<{maximum}, risk>{target} through m={M}')
    print('PASS',len(CLAIMS),'finite-sample bounds in both models')


if __name__=='__main__':
    check(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('certificates.jsonl'))
