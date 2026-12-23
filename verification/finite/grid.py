"""Exact pass@1000 risk lower bounds for two experiments, Python standard library.

Use python3 -B grid.py [path/to/grid.json]. The optimizer is not needed.
"""
import json, sys
from fractions import Fraction as F
from math import comb, isqrt
from pathlib import Path

if not __debug__: raise RuntimeError("Run without -O")
N=1000
S=1<<80
# One packed digit per coefficient. 256 bits far exceeds log2(S^2+1).
DIGIT=32
# Each statement is (tasks, attempts, common half-gap, overlap, risk).
CLAIMS=[
    (128,16,       '0.362398','0.93343','0.3382'),
    (128,64,       '0.230043','0.81751','0.1880'),
    (10000,64,     '0.144388','0.84710','0.1223'),
    (128,256,      '0.082550','0.62015','0.0511'),
    (500000000,128,'0.013375','0.77872','0.01'),
    (10000000,160, '0.013316','0.75124','0.01'),
    (600000,192,   '0.015061','0.69088','0.01'),
]


def counts(atoms,D,B):
    q=[0]*(B+1); u=q.copy()
    W=sum(w for _,w in atoms)
    assert W>0 and all(0<=x<=D and w>0 for x,w in atoms)
    for x,w in atoms:
        v=x**N
        for k in range(B+1):
            a=w*comb(B,k)*x**k*(D-x)**(B-k)
            q[k]+=a
            u[k]+=a*v
    assert sum(q)==W*D**B and min(q)>0
    return W,q,u


def multiply(A,C,L):
    # Each input is indexed from -L to L. Crop to [-L,L] after multiplying.
    def packed(z):
        assert len(z)==2*L+1 and min(z)>=0 and sum(z)<=S
        return int.from_bytes(b''.join(x.to_bytes(DIGIT,'little') for x in z),'little')
    raw=(packed(A)*packed(C)).to_bytes(DIGIT*(4*L+1),'little')
    return [int.from_bytes(raw[j:j+DIGIT],'little')//S
            for j in range(DIGIT*L,DIGIT*(3*L+1),DIGIT)]


def grid(A,C,D,H,L):
    # Split (A_i,C_i)/D into likelihood-ratio bins h^j, -L <= j <= L.
    # h=(H+1)/H. Keep lower masses on the common scale S.
    assert H>=1 and min(A+C)>=0 and sum(A)<=D and sum(C)<=D
    p=[0]*(2*L+1)
    n=p.copy()
    X=[(H+1)**j for j in range(L+1)]
    Y=[H**j for j in range(L+1)]
    for a,c in zip(A,C):
        U,V,sgn=p,n,1
        if a<c:a,c,U,V,sgn=c,a,n,p,-1
        if a*Y[L]>=c*X[L]: continue
        j,r=0,L
        while j+1<r:
            z=(j+r)//2
            if X[z]*c<=Y[z]*a:j=z
            else:r=z
        x,y=X[j],Y[j]
        # Right mass for the negative law equals b/(x*D).
        b=H*(a*y-c*x)
        assert 0<=b<c*x
        U[L+sgn*j]+=S*(c*x-b)//(y*D)
        V[L+sgn*j]+=S*(c*x-b)//(x*D)
        U[L+sgn*r]+=S*b*(H+1)//(H*y*D)
        V[L+sgn*r]+=S*b//(x*D)
    return p,n


def overlap(A,C,D,H,L,m):
    # A block of k=1,2,...,m trials is compressed on a grid with denominator
    # floor(H/sqrt(k)). Only O(log m) block sizes occur.
    def block(k):
        if k==1:return grid(A,C,D,H,L)
        a,c=block(k//2)
        a=multiply(a,a,L)
        c=multiply(c,c,L)
        if k%2:
            x,y=grid(A,C,D,isqrt(H*H//(k//2)),L)
            a=multiply(a,x,L)
            c=multiply(c,y,L)
        return grid(a,c,S,isqrt(H*H//k),L)
    return F(sum(map(min,*block(m))),S)


def check(row):
    m,B,D,H,L=row['m'],row['B'],row['D'],row['H'],row['L']
    assert m>0 and 0<B<N and D>0 and H>0 and L>=64
    W,a,u=counts(row['plus'],D,B)
    Z,b,v=counts(row['minus'],D,B)
    T=W*Z*D**B
    e=F(sum(u)*Z-sum(v)*W,2*T*D**N)
    g=0
    for A,C,U,V in zip(a,b,u,v):
        X=A*Z; Y=C*W
        d=U*C-V*A
        g+=(S*min(d*X,d*Y))//(2*T*D**N*A*C)
    alpha=overlap([x*Z for x in a],[y*W for y in b],T,H,L,m)
    g=F(g,S)
    def down(x):
        assert 0<x<1
        return '0.'+str((10**8*x)//1).zfill(8)
    limit=min(e,g)*alpha
    print(f'm={m}, B={B}, e>={down(e)}, g>={down(g)}, overlap>={down(alpha)}, risk>={down(limit)}')
    x,y,t=next(map(F,claim[2:]) for claim in CLAIMS if claim[:2]==(m,B))
    assert min(e,g)>x>0 and alpha>y>0 and x*y>t==F(row['target'])>0
    return m,B,row['target']


if __name__=='__main__':
    path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('grid.json')
    out=[check(row) for row in json.loads(path.read_text())]
    assert out==[(m,B,t) for m,B,_,__,t in CLAIMS]
    print('PASS',len(out),'strict risk bounds in both models')
