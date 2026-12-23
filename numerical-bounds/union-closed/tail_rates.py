"""Replay the moment dual only, with an increased reserve. No conclusion on the other core rates."""
from pathlib import Path
from fractions import Fraction as Q
import hashlib,json,sys
D=Path(__file__).parent.resolve()
digest=lambda name:hashlib.sha256((D/name).read_bytes()).hexdigest()
if digest('verify_c6a_v2.py')!='882ec887bebecf3f17bcd56558dec1eb2893cd83610b418c0711bbd1bbd3bc81':raise ValueError('source')
if digest('duogain124_v2.json')!='ee9c9926fafb3c51c043e92b99ed81209b659e4f6dff6fc285c48973565ec5ce':raise ValueError('data')
sys.path.insert(0,str(D))
import verify_c6a_v2 as v
def check(rho):
    data=json.loads(v.CERT_PATH.read_text('ascii'),parse_int=Q,parse_float=Q)
    v.elementary()
    v.gibbs()
    v.extra_corners()
    data['reserve']=rho
    params=v.build_params(data,rho)
    total=0
    for i,(l,r,rows) in enumerate(zip(data['edges'],data['edges'][1:],data['groups'])):
        ans=v.verify_sector((i,l,r,rows,params))
        print(i,ans[1],ans[2],flush=True)
        total+=ans[2]
    print('passed',rho,total,flush=True)
if __name__=='__main__':check(Q(sys.argv[1]))

