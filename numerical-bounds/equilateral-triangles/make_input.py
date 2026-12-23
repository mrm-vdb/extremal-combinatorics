"""Convert the stored C100 certificate to dyadic spectral data. Python stdlib only."""
from fractions import Fraction as F
from collections import defaultdict
from functools import lru_cache
from math import isqrt, factorial
import json

if not __debug__:
    raise RuntimeError("Enable assertions.")
src=json.load(open("source_patch.json"))
rows=json.load(open("rows_final.json"))
B=1<<46
S=10**11
W=defaultdict(int)
raw=[]
def floor(x): return x.numerator//x.denominator
def root(x,scale=1<<80):
    return F(isqrt(floor(x*scale**2)),scale)

# Machin identity, each omitted tail bounded by its first term.
def atan(n):
    return sum(F((-1)**j,n**(2*j+1)*(2*j+1)) for j in range(45))
pi0=16*atan(5)-4*atan(239)
assert F(20,5**91)<F(1,10**58)
assert floor((pi0-F(1,10**58))*B)==floor((pi0+F(1,10**58))*B)==221069929750888
assert floor(2*B/(pi0-F(1,10**58)))==floor(2*B/(pi0+F(1,10**58)))==44798133900177

@lru_cache(None)
def cosangle(n,j):
    if j==0:return F(1)
    x=2*min(j,n-j)*floor(pi0*10**38)/F(n*10**38)
    assert 0<x<4 and F(4**72,factorial(72))<F(1,10**50)
    return sum((-1)**i*x**(2*i)/factorial(2*i) for i in range(36))

def put(z,w):
    # z is a squared radius with error at most 2^-64.
    assert z>F(1,10**7) and z<12
    j=floor(root(z)*B+F(1,2))
    assert F((j-1)**2,B**2)<=z-F(1,1<<64)
    assert F((j+1)**2,B**2)>=z+F(1,1<<64)
    W[j]+=w
    raw.append((j,w))

q33=root(F(33))
assert len(src['bessel_radii'])==len(src['bessel_weights'])
for (k,m,n),w in zip(src['bessel_radii'],src['bessel_weights']):
    assert abs(n)<65536
    if k=='q33': z=(m+n*q33)/1296
    elif k=='rat':z=F(m,n)**2
    else:
        assert k=='sqrt_rat'
        z=F(m,n)
    put(z,w)
assert sum(W.values())==-3836040669
tot=src['exact_totals']
assert tot['B']==51104240995 and tot['K']==97381483682
assert tot['K']+sum(W.values())==93545443013

def add(k,n,a,b,d,v):
    assert isinstance(v,int)
    r=F(a,d)
    if k=='ap':
        assert n%2==1 and n>=3
        for i in range(1,n):put((i*r)**2,-v*(-1)**i*(n-i))
        return
    assert k=='reg' and n>=3
    s=F(b,d)
    assert 0<r<s<1
    put(r*r,n*v)
    put(s*s,-n*v)
    for j in range(n):
        co=cosangle(n,j)
        if j>0:
            put(2*r*r*(1-co),-(n-j)*v)
            put(2*s*s*(1-co),-(n-j)*v)
        put(r*r+s*s-2*r*s*co,n*v)

assert len(rows['original_aux'])==len(src['aux_ineqs'])==19
for row,val in zip(src['aux_ineqs'],rows['original_aux']):
    assert val>=0
    v=val-row['lam']
    if row['kind']=='tri7_hm':
        assert row['b_vec']==[1,-1,-1,-1,1,1,1]
        add('reg',3,row['r1'],row['r2'],row['den'],v)
    else:
        n=len(row['b_vec'])
        assert row["b_vec"]==[(-1)**i for i in range(n)]
        assert row['pts']==[[i,0] for i in range(n)]
        add('ap',n,1,0,row['den'],v)
for row in rows["new"]:
    assert row[-1]>0
    add(*row)
assert rows['unit']>=0
put(F(1),rows['unit'])
W={k:w for k,w in W.items() if w}
assert len(W)<600 and sum(abs(w) for w in W.values())<=3*S
assert sum(W.values())< -2*S//100
# Keep the ungrouped data as well. Two terms in the same dyadic bin
# need not be exactly equal. Their displacement costs <=4*t/B overall.
assert sum(abs(w) for k,w in raw)<4*S
# Tail for 65536..131072 on the dyadic function, beyond that on the original.
assert sum(F(abs(w))/root(F(k-1,B)) for k,w in W.items())<5*S
assert sum(F(abs(w))/root(F(k-1,B)) for k,w in raw)<7*S
# At zero, use cos Taylor with angular second moment 1/2.
assert sum(w*(k+(1 if w>0 else -1))**2 for k,w in raw)< -S*B**2
assert sum(abs(w)*(k+1)**4 for k,w in raw)<30*S*B**4
assert sum(abs(w)*F(k+1,B)*(root(F(k+1,B))+F(1,1<<80)) for k,w in W.items())<5*S
with open("spectral.txt","w") as out:
    print(len(W),file=out)
    for k,w in sorted(W.items()):print(k,w,file=out)
bound=F(11*tot['B'],11*93545443013+6*rows['unit'])
print(len(W),"radii. Candidate",bound,float(bound))
assert bound==F(562146650945,1029031073143)

