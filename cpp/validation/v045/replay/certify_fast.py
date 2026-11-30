"""Isolate positive stationary variance ratios with exact integer polynomial arithmetic."""
from fractions import Fraction
from itertools import combinations
from math import lcm
from hidden_reml import H,Y

def mul(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]+=x*y
    return c

def divlin(a,c):
    d=[0]*(len(a)-1)
    d[-1]=a[-1]
    for j in range(len(d)-2,-1,-1):d[j]=a[j+1]-c*d[j+1]
    assert d[0]*c==a[0]
    return d

def derivative(a):
    return [i*a[i] for i in range(1,len(a))]

def sign_changes(a):
    return sum(x*y<0 for x,y in zip(a,a[1:]))

def main():
    h0=list(map(lambda v:Fraction(str(v)),H));y0=list(map(lambda v:Fraction(str(v)),Y))
    sh=lcm(*(v.denominator for v in h0));sy=lcm(*(v.denominator for v in y0))
    h=[int(v*sh) for v in h0]; y=[int(v*sy) for v in y0]
    n=len(h); df=n-1
    prod=[1]
    for hi in h:prod=mul(prod,[hi,1])
    # A positive scale change of t, y, or the profile objective preserves stationary roots.
    S=derivative(prod);F=[0]*(n-1)
    for i,j in combinations(range(n),2):
        q=divlin(divlin(prod,h[i]),h[j])
        for k in range(len(F)): F[k]+=(y[i]-y[j])**2*q[k]
    a,b=mul(derivative(F),S),mul(F,derivative(S))
    numer=[df*x-(df-1)*y for x,y in zip(a,b)]
    while numer[-1]==0:numer.pop()
    nonzero=[v for v in numer if v]
    variations=sign_changes(nonzero)
    def evaluate(t):
        t=Fraction(t)*sh
        v=0
        for c in reversed(numer):v=v*t+c
        return 1 if v>0 else -1 if v<0 else 0
    print('degree',len(numer)-1,'Descartes sign changes for positive roots',variations)
    bounds=[('1.4309575e-7','1.4309576e-7'),('.000162733843','.000162733845'),('.0437154116','.0437154118')]
    for lo,hi in bounds:
        print(lo,hi,evaluate(lo),evaluate(hi))
        assert evaluate(lo)*evaluate(hi)<0
    assert variations==len(bounds), 'additional intervals needed'

if __name__=='__main__': main()
