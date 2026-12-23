"""A separate lower bound for each comparison in Section B.14.

Use python3 -B grid_second.py [path/to/grid.json]. No grid.py import.
One lower mass array is enough. The other member of each pair is defined
as this array times its exact rational likelihood ratio. All products use
ordinary convolution by two nested loops. The signed posterior is evaluated
by rounding the two individual conditional means in opposite directions.
"""
import json,sys
from pathlib import Path
from math import isqrt
from bisect import bisect_left
from fractions import Fraction as F

if not __debug__:raise RuntimeError('Use without -O')
S=1<<96
N=1000
LIMITS={
 (128,16): ('0.362398','0.93343','0.3382'),
 (128,64): ('0.230043','0.81751','0.1880'),
 (10000,64): ('0.144388','0.84710','0.1223'),
 (128,256): ('0.082550','0.62015','0.0511'),
 (500000000,128): ('0.013375','0.77872','0.01'),
 (10000000,160): ('0.013316','0.75124','0.01'),
 (600000,192): ('0.015061','0.69088','0.01')}


def moments(pop,b,d):
    q=[0]*(b+1)
    j=q.copy()
    s=0
    w=0
    for p,r in pop:
        assert 0<=p<=d and r>0
        v=r*(d-p)**b
        t=p**N
        s+=r*t
        w+=r
        for i in range(b+1):
            q[i]+=v
            j[i]+=t*v
            if i==b:break
            if p==d:
                if i==b-1:v=r*d**b
            else:
                v,rem=divmod(v*(b-i)*p,(i+1)*(d-p))
                assert rem==0
    assert min(q)>0 and sum(q)==w*d**b and sum(j)==s*d**b
    return s,w,q,[S*y//(x*d**N) for x,y in zip(q,j)]


def verify(row):
    m,b,d,l,h=[row[key] for key in ('m','B','D','L','H')]
    x,y,z=map(F,LIMITS[m,b])
    assert m>0 and 0<b<N and d>0 and l>0 and h>=isqrt(m)
    U,A,a,t=moments(row['plus'],b,d)
    V,C,c,u=moments(row['minus'],b,d)
    e=F(U*C-V*A,2*A*C*d**N)
    T=A*C*d**b
    original=[(p*C,q*A,T) for p,q in zip(a,c)]
    g=F(sum(min(p*(r-s-1),q*(r-s-1)) for (p,q,_),r,s in zip(original,t,u)),2*T*S)
    assert min(e,g)>x

    def ratios(k):
        den=isqrt(h*h//k)
        return [F(den+1,den)**i for i in range(-l,l+1)]

    def split(points,R):
        out={}
        for a,c,d0 in points:
            assert a>=0 and c>=0 and d0>0
            if c==0:continue
            j=bisect_left(R,F(a,c))
            if j==0 or j==len(R):continue
            left,right=R[j-1],R[j]
            p,q=left.numerator,left.denominator
            r,s=right.numerator,right.denominator
            det=q*r-p*s
            assert det>0 and p*c<=a*q and a*s<=r*c
            top=(q*(c*r-a*s),s*(a*q-c*p))
            assert sum(top)==c*det
            assert p*(c*r-a*s)+r*(a*q-c*p)==a*det
            for idx,val in zip((j-l-1,j-l),top):
                part=S*val//(det*d0)
                if part:out[idx]=out.get(idx,0)+part
        assert sum(out.values())<=S
        return out

    def conv(A,B):
        t=[0]*(4*l+1)
        pairs=list(B.items())
        for i,x in A.items():
            k=i+2*l
            for j,y in pairs:t[k+j]+=x*y
        return {i:t[i+2*l]//S for i in range(-l,l+1) if t[i+2*l]>=S}

    def run(k):
        R=ratios(k)
        if k==1:return split(original,R),R
        half,U=run(k//2)
        mix=conv(half,half)
        if k%2:mix=conv(mix,split(original,U))
        points=[]
        for j,mass in mix.items():
            r=U[l+j]
            points.append((mass*r.numerator,mass*r.denominator,S*r.denominator))
        return split(points,R),R

    masses,R=run(m)
    alpha=F(sum((min(1,R[j+l])*mass)//1 for j,mass in masses.items()),S)
    assert alpha>y and x*y>z
    print('PASS',m,b,'lower units 1e-8',*[int(10**8*v) for v in (e,g,alpha,min(e,g)*alpha)])
    return m,b


if __name__=='__main__':
    f=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('grid.json')
    assert set(map(verify,json.loads(f.read_text())))==set(LIMITS)
    print('PASS independent check of seven bounds')
