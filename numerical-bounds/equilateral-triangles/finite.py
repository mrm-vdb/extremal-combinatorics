"""Independent finite input checker. Read JSON data only. No external verifier."""
import gzip, json, itertools, hashlib
from fractions import Fraction as F
from collections import Counter
if not __debug__: raise RuntimeError("Enable assertions.")
def read(name, digest):
    data=open(name,'rb').read()
    assert hashlib.sha256(data).hexdigest()==digest
    return json.loads(gzip.decompress(data) if name.endswith('.gz') else data)

d=read('cert.json.gz','22feb692fdc24b2d9e5570b1d24b934939b0a669f8c38c72fd7198dcf031e695')
p=read('patch.json','caa3137ddd9a5d7940be9f828fdb0b29e16ab4eb1a2de1c48b49550ccaf2ecaa')
source=json.load(open('source_patch.json'))
assert {k:v for k,v in p.items() if k not in ('delta','extra_transfers')}==source
probes=d['probes']
assert len(probes)==3
terms=[[] for _ in probes]
triangles=[[] for _ in probes]
def pairs(seq):return itertools.combinations(seq,2)
def dsq(i,j,k):
    a,b,c,e=[x-y for x,y in zip(probes[i]['coords'][j],probes[i]['coords'][k])]
    return (a*a+33*b*b+3*c*c+99*e*e,2*a*b+6*c*e)
def term(i,idx,entries):
    assert len(set(idx))==len(idx) and 1<=len(idx)<=15
    assert min(idx)>=0 and max(idx)<probes[i]['n']
    order=[sorted(idx).index(j) for j in idx]
    vals={}
    for mask,w in entries:
        assert type(mask)==type(w)==int and 0<=mask<1<<len(idx)
        target=sum((1<<j) for k,j in enumerate(order) if mask&(1<<k))
        assert target not in vals
        vals[target]=w
    terms[i].append((sum(1<<j for j in idx),vals))

W=Counter()
K=0
for i,q in enumerate(probes):
    n=q['n']
    assert len(q['sing'])==len(q['coords'])==q['nC']+q['nL']+q['nR']==n<=36
    assert all(len(v)==4 and all(type(x)==int for x in v) for v in q['coords'])
    for j,w in enumerate(q['sing']):
        term(i,[j],[(1,w)])
        K+=w
    for j,k,w in q['pairs']+p['delta'][i]:
        if j==k:
            term(i,[j],[(1,w)])
            K+=w
            continue
        term(i,[j,k],[(3,w)])
        W[dsq(i,j,k)]+=w
    for triple in itertools.combinations(range(n),3):
        if all(dsq(i,j,k)==(1296,0) for j,k in pairs(triple)):
            triangles[i].append(sum(1<<j for j in triple))

for z in d['transfers']+p['extra_transfers']:
    assert z['w_u']*len(z['u_list'])==z['w_v']*len(z['v_list'])
    images=set()
    for col,i,weight in [('u',z['pa'],z['w_u']),('v',z['pb'],-z['w_v'])]:
        for idx in z[col+'_list']:
            term(i,idx,[(mask,weight*w) for mask,w in z['entries']])
            images.add(tuple(dsq(i,j,k) for j,k in pairs(idx)))
    assert len(images)==1

assert K==102982223634 and sum(W.values())==-9436780621
# Exact spectral check with keys 1296 times squared radius in Q(sqrt(33)).
for a in p['aux_ineqs']:
    b=a['b_vec']
    Q=F(1296,a['den']**2)
    if a['kind']=='tri7_hm':
        pts=[(0,0)]+[(r*x,r*y) for r in (a['r1'],a['r2']) for x,y in [(1,0),(0,1),(-1,-1)]]
    else:
        pts=a['pts']
        assert all(y==0 for x,y in pts)
    assert all(x in [-1,1] for x in b) and sum(b)==1 and len(b)==len(pts)
    K-=a['lam']*b.count(-1)
    for j,k in pairs(range(len(b))):
        x,y=[u-v for u,v in zip(pts[j],pts[k])]
        W[Q*(x*x+y*y-x*y),0]-=a['lam']*b[j]*b[k]
assert K==97381483682
for (typ,m,n),w in zip(p['bessel_radii'],p['bessel_weights']):
    if typ=='q33':key=m,n
    elif typ=='rat':key=1296*F(m,n)**2,0
    else:
        assert typ=='sqrt_rat'
        key=1296*F(m,n),0
    W[key]-=w
assert not any(W.values())
print('Pair coefficients, congruences, singleton sum and spectral input match.')
targets=[17526406012,17469176851,16108658132]
assert sum(targets)==51104240995
with open('finite.txt','w') as f:
    for q,t,T,mx in zip(probes,terms,triangles,targets):
        assert sum(max(map(abs,row.values())) for mask,row in t)<1<<58
        print(q['nC'],q['nL'],q['nR'],mx,len(t),len(T),file=f)
        for mask,row in t:
            print(mask,len(row),' '.join(f'{a} {b}' for a,b in row.items()),file=f)
        print(*T,file=f)

