"""Reprice only the M-b05/s07 overlap. Templates remain exactly as archived."""
from core_rates import core, Q, D, SRC, entropy_floor, itertools,json
scale=10**11
from functools import lru_cache
@lru_cache(None)
def corners(marked=-1):
    t=core.Archive()
    s=core.CFG['s']
    lines=iter(t.raw['plain-s07.txt' if marked<0 else 'M-b05.txt'])
    def row(k):
        a=[Q(int(x),scale) for x in next(lines).split()]
        assert len(a)==k
        return a
    n,N,k=map(int,next(lines).split())
    assert k==(1 if marked<0 else 2) and row(2)==[core.B,s]
    X=row(n)
    H=list(map(entropy_floor,X))
    L=[]
    for i in range(N):
        L.append(row(4))
        next(lines)
        w=row(4)
        if marked<0:assert w==[0]*4
    for r in range(k):
        lo,hi,_=row(3)
        if marked<0:assert (lo,hi)==(Q('.575'),Q('.59'))
        for i in [4,n,n,n]:row(i)
        d=row(N)
        if r==max(0,marked):delta=d
    assert next(lines,None) is None
    tax=[Q(0)]*n
    if marked>=0:
        cm=next(z for z in json.loads((SRC/'data/M.cm').read_bytes()) if z['t']==67000000000)
        M,Lam,C=[core.q(cm['profiles'][0][k]) for k in ('M','L','C')]
        tax=[core.CFG['marked']*(M+Lam*core.u(x)-C*core.cm_check.psi(x,Q('.67'))) for x in X]
    vals={}
    for k,(a,b) in enumerate(itertools.combinations_with_replacement(range(n-1),2)):
        for i,j in itertools.product((a,a+1),(b,b+1)):
            x,y=X[i],X[j]
            score=sum(ell*p for ell,p in zip(L[k],[x*y,x*(1-y),y*(1-x),(1-x)*(1-y)]))+delta[k]-(tax[i]+tax[j])/2
            key=tuple(sorted((i,j)))
            if key not in vals or vals[key]>score:vals[key]=score
    return n,X,H,vals
def exact(lo,hi,spec,tilt=Q('.022'),marked=-1):
    n,X,H,vals=corners(marked)
    s=core.CFG['s']
    b=3*core.B-1+tilt
    g,A,C,r=spec
    r=Q(r,scale)
    g,A,C=[[Q(v,scale) for v in q] for q in (g,A,C)]
    assert r>=0 and min(A+C)>=0 and max(A)<=b
    assert min(u-r*(x-s) for u,x in zip(g,X))>=0
    def J(i,j):
        return g[i]*(X[j]-s)+A[i]*(H[j]-lo)+C[i]*(hi-H[j])
    score=min(v+(b*(H[i]+H[j])-J(i,j)-J(j,i))/2 for (i,j),v in vals.items())
    return score-(tilt*hi if marked<0 else 0)
