"""Exact local improvements in Shao-Zhou §2, §5 and the dual moment bands.
Standard Python only. Imports pinned primal comparisons and a pinned moment checker.
The proof of the analytic reduction and untouched source templates are prerequisites.
"""
from price import exact,core,D,SRC,Q,json,scale
from tail_rates import v
import sys
TARGET=Q('.0000238')
SIMPLE=Q('.0000208')
def verify_new_core(rho):
    # Reuse the published core rates away from section M.
    for name,q in v.CORE_RATES:
        if name!='M':assert q>=rho
    base=json.loads((D/'rates.json').read_text())
    assert len(base)==288 and sum(b[1].startswith('M-') for b in base)==77
    assert min(Q(b[-1]) for b in base)==dict(v.CORE_RATES)['M']
    assert all(Q(b[-1])>=rho for b in base if b[1]!='M-b05')
    group=next(z for z in json.loads((SRC/'data/M.cm').read_bytes()) if z['t']==67000000000)
    assert len(group['profiles'])==1
    B=core.B
    gam=core.CFG['gamma']
    marked=core.CFG['marked']
    assert gam==Q('.124') and marked==Q('.13626373627') and B==Q('.765')
    w=1-gam/marked
    tilt=marked*Q('.1316')
    original=core.Archive()
    s07=original.strips['plain']['s07']['rows'][0]
    assert s07['lo']==57500000000 and s07['hi']==59000000000
    m05=original.strips['M']['b05']
    assert core.q(m05['gamma'])==marked and list(map(lambda x:x['cm'],m05['rows']))==[67000000000]*2
    table=json.loads((D/'narrow16.json').read_text())
    assert len(table)==16
    worst=Q(1)
    for i,(l,r,a,b,c,plain,mask) in enumerate(table):
        x,y=Q(l),Q(r)
        assert x==Q('.575')+Q(i,3200) and y==x+Q(1,3200)
        q=exact(x,y,plain,Q(0))
        p=exact(x,y,mask,tilt,int(i>=8))
        assert q==Q(a) and p==Q(b)
        rate=(q*w+p*(1-w))/y
        assert rate==Q(c) and rate>=rho
        worst=min(rate,worst)
    print('16 price strips',worst,float(worst),flush=True)
def verify_tail(rho,first=0,last=9):
    data=json.loads(v.CERT_PATH.read_text('ascii'),parse_int=Q,parse_float=Q)
    v.elementary()
    v.gibbs()
    v.extra_corners()
    data['reserve']=rho
    params=v.build_params(data,rho)
    total=count=0
    for i,(l,r,rows) in enumerate(zip(data['edges'],data['edges'][1:],data['groups'])):
        if i<first or i>=last:continue
        model=json.loads((D/('table_%d_%d.json'%(round(rho*10**9),i))).read_text())
        assert Q(model['reserve'])==rho
        for key,z in model['changed'].items():
            assert len(z)==3
            rows[int(key)][3:6]=list(map(Q,z))
        for j in sorted(model['missed'],reverse=True):
            replacement=json.loads((D/('split_%d_%d_%d.json'%(round(rho*10**9),i,j))).read_text())
            new=[list(map(Q,row)) for row in replacement]
            assert new[0][0]==rows[j][0] and new[-1][1]==rows[j][1]
            rows[j:j+1]=new
        idx,bands,n,gap=v.verify_sector((i,l,r,rows,params))
        assert idx==i and bands==len(rows) and gap>0
        print('sector',i,bands,n,flush=True)
        total+=n
        count+=bands
        for fun in [v.features,v.gx,v.logarithm]:
            if hasattr(fun,'cache_clear'):fun.cache_clear()
    print('checked tail',first,last,count,total,flush=True)
def main():
    if not __debug__:raise ValueError('Run without -O')
    verify_new_core(TARGET)
    if len(sys.argv)>1:
        verify_tail(TARGET,int(sys.argv[1]),int(sys.argv[2]))
        return
    verify_tail(TARGET)
    K=Q('1.389')
    val=Q('.4042')*K/(K-TARGET)
    assert val==Q(2807169,6944881) and val>v.CLAIM_NEW
    print('local refinement',val,'>',Q('.4042069259'))
if __name__=='__main__':main()

